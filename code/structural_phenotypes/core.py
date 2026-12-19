"""Shared audit trail. Internal fields starting with '_' never become table columns."""

from __future__ import annotations

import csv
import hashlib
import json
import logging
import math
import re
from collections import defaultdict
from pathlib import Path

HIP = ("hippo_l_mm3", "hippo_r_mm3", "hippo_bilat_mm3")
ENT = ("entorhinal_l_mm3", "entorhinal_r_mm3", "entorhinal_bilat_mm3")
ANAT = (*HIP, *ENT, "etiv_mm3")
TRUE = ("mwsc", "mwsc_wm", "ukbb", "ukbb_wm")
WMH = tuple(k + "_mm3" for k in ("deepwmh", *TRUE))
ENDPOINTS = (*ANAT, *WMH)
MISSING = {"", "n/a", "none", "na", "nan", "null"}
IMAGE_ERRORS = (OSError, ValueError, RuntimeError, TypeError, IndexError, EOFError, OverflowError)


def uid(*args):
    return hashlib.sha256(json.dumps(args, default=str).encode()).hexdigest()[:20]


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def number(value):
    try:
        n = float(value)
        if math.isfinite(n):
            return n
    except (ValueError, TypeError):
        pass
    return None


def label(value, prefix="sub"):
    """Strip exactly one matching prefix, never cast, pad, or case-fold."""
    raw = str(value).strip().removeprefix(prefix + "-")
    if not re.fullmatch("[a-zA-Z0-9]+", raw) or raw.lower() in MISSING:
        raise ValueError("invalid_" + prefix)
    return prefix + "-" + raw


def subject_list(path):
    found = set()
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        raw = line.partition("#")[0].strip()
        if not raw:
            continue
        if not re.fullmatch(r"(?:sub-)?[0-9]{5}", raw):
            raise ValueError("Use a private list of five-digit IDs, one per line")
        found.add("sub-" + raw.removeprefix("sub-"))
    if not found:
        raise ValueError("Empty subject list")
    return found


def check_host(host):
    if not re.fullmatch(r"(?:[a-zA-Z0-9_][a-zA-Z0-9_.-]*@)?[a-zA-Z0-9_][a-zA-Z0-9_.-]*", host):
        raise ValueError("Use --ssh-host with your SSH alias or USER@HOST")


def entities(name):
    return dict(re.findall(r"(?:^|_)([a-zA-Z0-9]+)-([a-zA-Z0-9]+)(?=[_.]|$)", name))


def sidecar(p):
    return p.with_name(p.name.split(".nii")[0] + ".json")


def join(xs):
    return "|".join(sorted(set(str(x) for x in xs if x)))


def write_table(path, rows, required=()):
    keys = dict.fromkeys(required)
    for row in rows:
        keys.update(dict.fromkeys(k for k in row if not k.startswith("_")))
    with path.open("x", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            list(keys),
            delimiter="," if path.suffix == ".csv" else "\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


class Study:
    def __init__(self, cfg, out):
        self.cfg, self.out = cfg, out
        self.sra, self.wmh = Path(cfg["sra_root"]), Path(cfg["wmh_root"])
        self.bids = self.sra / "bids"
        self.files = {}
        self.people = defaultdict(set)
        self.visits = defaultdict(set)
        self.acq = {}
        self.by_visit = defaultdict(list)
        self.problems, self.links, self.anatomy, self.lesions = [], [], [], []
        self.blocked, self.excluded = set(), set()
        self.evidence = defaultdict(list)
        self.manifest = {}
        self.raw_checks = []
        self.map_checks = []
        self.unknown = set()
        self.age = {}
        self.aux = defaultdict(set)
        self.processing_logs = defaultdict(list)

    def issue(self, reason, target="", detail=""):
        self.problems.append(dict(reason=reason, target=str(target), detail=str(detail)))
        logging.info("%s %s %s", reason, target, detail)

    def fingerprint(self, path, digest=True):
        p = Path(path)
        key = str(p)
        if key not in self.files or (digest and "sha256" not in self.files[key]):
            item = self.files[key] = {"path": key, "resolved": str(p.resolve()), "bytes": p.stat().st_size}
            if digest:
                item["sha256"] = sha(p)
        return self.files[key]

    def read(self, p, optional=True):
        try:
            if optional and not p.exists():
                return ""
            self.fingerprint(p)
            return p.read_text(encoding="utf-8-sig", errors="replace")
        except (OSError, RuntimeError) as exc:
            self.issue("unreadable", p, exc)
            return ""

    def json(self, p):
        try:
            data = json.loads(self.read(p) or "{}")
            if not isinstance(data, dict):
                raise ValueError("object required")
            return data
        except (ValueError, TypeError) as exc:
            self.issue("invalid_json", p, exc)
            return {}

    def table(self, p, required=()):
        text = self.read(p)
        if not text:
            if str(p) in self.files:
                self.issue("empty_table", p)
            return []
        try:
            rows = csv.DictReader(text.splitlines(), delimiter="\t", strict=True)
            fields = rows.fieldnames or []
            if len(fields) != len(set(fields)) or not set(required) <= set(fields):
                raise ValueError("missing or duplicate columns")
            result = []
            for i, row in enumerate(rows, 2):
                if None in row or None in row.values():
                    self.issue("partial_row", p, i)
                    row.pop(None, None)
                    row["_partial"] = "yes"
                result.append({k: (v or "").strip() for k, v in row.items()})
            if not result:
                self.issue("header_only", p)
            return result
        except (csv.Error, ValueError) as exc:
            self.issue("invalid_table", p, exc)
            return []

    def add(self, sub, ses, kind):
        self.people[sub].add(kind)
        if ses:
            self.visits[sub, ses].add(kind)

    def link(self, estimate, role, path="", acq=None, state="evidence"):
        self.links.append(
            dict(
                estimate_id=estimate,
                role=role,
                path=str(path),
                acquisition_id=acq["acquisition_id"] if acq else "",
                source_subject=acq["subject"] if acq else "",
                source_session=acq["session"] if acq else "",
                status=state,
            )
        )

    def lookup(self, ref, sub, kind, ses=""):
        """Resolve full BIDS relative keys, including container and BIDS URI prefixes."""
        key = re.search(
            r"(?:^|/|:)(sub-[a-zA-Z0-9]+/(?:ses-[a-zA-Z0-9]+/)?anat/[^/]+\.nii(?:\.gz)?)$", str(ref)
        )
        acq = self.acq.get(key[1]) if key else None
        if acq and acq["subject"] == sub and acq["modality"] == kind and (not ses or ses == acq["session"]):
            refpath = Path(ref)
            if refpath.is_absolute():
                # /base is the documented fMRIPrep mount. Never treat an
                # arbitrary missing absolute path as the canonical BIDS input.
                if refpath != Path("/base/bids") / key[1]:
                    try:
                        if not acq["resolved"] or refpath.resolve(strict=True) != Path(acq["resolved"]):
                            self.issue("different_source_target", ref)
                            return None
                    except (OSError, RuntimeError) as exc:
                        self.issue("missing_source_target", ref, exc)
                        return None
            elif not str(ref).startswith(("bids:", "bids/", "sub-")):
                self.issue("unknown_source_root", ref)
                return None
            return acq
        return None

    def load_evidence(self):
        """Optional private records must bind the exact output, run and inputs by hash."""
        # Archived manifests can use the same schema as the private evidence file.
        for pattern in ("truenet-evaluate*/logs/*.provenance.json", "deepwmh*/logs/*.provenance.json"):
            for p in sorted((self.wmh / "derivatives").glob(pattern)):
                row = self.json(p)
                if isinstance(row.get("output"), str):
                    self.evidence[str(Path(row["output"]).resolve())].append(row)
                else:
                    self.issue("invalid_run_manifest", p)
        self.load_ledger()

    def load_ledger(self):
        if not self.cfg["evidence"]:
            return
        file = Path(self.cfg["evidence"])
        rows = json.loads(self.read(file, optional=False))
        if not isinstance(rows, list):
            raise ValueError("evidence must be a JSON array")
        for row in rows:
            if not isinstance(row, dict) or not isinstance(row.get("output"), str):
                raise ValueError("evidence records need an output path")
            self.evidence[str(Path(row["output"]).resolve())].append(row)

    def record(self, p, estimate, sub):
        rows = self.evidence.get(str(p.resolve()), [])
        if not rows:
            return {}, []
        if len(rows) != 1:
            return {}, ["competing_evidence"]
        r = rows[0]
        try:
            if (
                label(r["subject"]) != sub
                or not isinstance(r["version"], str)
                or not r["version"].strip()
                or r["status"] != "ok"
            ):
                raise ValueError("record identity, completion or version")
            files = r["sha256"]
            if not isinstance(files, dict) or not all(isinstance(x, str) for x in r["inputs"]):
                raise ValueError("invalid file list")
            refs = [str(p), r["run_record"], *r["inputs"]]
            if not r["inputs"] or not isinstance(r["inputs"], list):
                raise ValueError("missing inputs")
            for ref in refs:
                if not Path(ref).is_absolute() or self.fingerprint(ref)["sha256"] != files[ref]:
                    raise ValueError("record file mismatch")
            self.link(estimate, "archived_record", r["run_record"])
            return r, []
        except (KeyError, *IMAGE_ERRORS) as exc:
            self.issue("invalid_evidence", p, exc)
            return {}, ["invalid_evidence"]
