"""Private, roster-limited recovery of preliminary FreeSurfer volumes on Linux2."""

from __future__ import annotations

from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import io
import json
import os
from pathlib import Path
import shlex
import sys
import tempfile

from .anatomy import anatomy
from .core import ANAT, HIP, ENT, Study, check_host, join, number, sha, subject_list, write_table
from .fs_sources import container_lut, label_status, visit_evidence
from .inventory import duplicates, scan_bids, source_exclusions
from .publish import DEST, READY, load_ready
from .release import valid_key, version

COLUMNS = (
    "subject",
    "fs_status",
    "visit_confidence",
    "verified_visit",
    "suggested_visit",
    "visit_evidence",
    "t1_visits",
    "t1_count",
    "fs_count",
    "fs_version",
    "fs_build_status",
    "hippocampal_lut",
    "visual_qc",
    *ANAT,
    "deepwmh_ses01_mm3",
    "deepwmh_ses02_mm3",
    "deepwmh_snapshot",
)
BILATERAL = (HIP[2], ENT[2], "etiv_mm3")


def previous_deepwmh(st, dest, subjects):
    """Optional, separately labelled snapshot. No matching to the FS visit."""
    if not (dest / READY).exists():
        return {}, "no_snapshot"
    try:
        data, payload = load_ready(dest)
        if any(
            Path(data["settings"][k]).resolve() != Path(st.cfg[k]).resolve()
            for k in ("sra_root", "wmh_root", "exclusions_root")
        ):
            raise ValueError("Different audit roots")
        st.manifest["deepwmh_audit"] = data["output"]
        st.manifest["preview_hashes"] = data["github"]

        def records(name):
            return csv.DictReader(
                io.StringIO(payload[f"{DEST}/{name}.tsv"].decode("utf-8")), delimiter="\t"
            )

        verified = {}
        for row in records("qc"):
            if row["subject"] in subjects and row["measure"] == "deepwmh_mm3":
                key = row["subject"], row["session"]
                if key in verified:
                    raise ValueError("Competing DeepWMH checks")
                verified[key] = row["source_verified"] == "True"
        measures = {}
        for row in records("visits"):
            key = row["subject"], row["session"]
            if verified.get(key) and row["session"] in ("ses-01", "ses-02"):
                value = number(row["deepwmh_mm3"])
                if value is None or value < 0:
                    raise ValueError("Invalid verified value")
                measures[key] = value
        return measures, "prior_audit"
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
        st.issue("snapshot_unavailable", dest / READY, exc)
        return {}, "snapshot_unavailable"


def measurements(row, lut, evidence):
    """Expose checked components independently. Missing LUT alone permits flagged candidates."""
    if row["processing_status"] != "complete":
        return {}, "processing_hold"
    if "foreign_input" in evidence["visit_evidence"].split("|") or set(row["_flags"]) & {
        "recon_subject_conflict",
        "subject_collision",
        "invalid_evidence",
        "competing_evidence",
    }:
        return {}, "identity_hold"
    if row["classification"].startswith("longitudinal"):
        return {}, "longitudinal_hold"
    values = {}
    for key in (*HIP[:2], *ENT[:2], "etiv_mm3"):
        problems = set(row["_errors"][key])
        if key in HIP:
            if lut == "conflict":
                continue
            problems.discard("lut_unverified")
        if not problems and row.get(key) is not None:
            values[key] = row[key]
    for left, right, total in HIP, ENT:
        if left in values and right in values:
            values[total] = values[left] + values[right]
    if not values:
        return {}, "no_usable_stats"
    return values, "complete_candidate" if len(values) == len(ANAT) else "partial_candidate"


def project(st, requested, image, snapshot, snapshot_status):
    """One person per line. Competing reconstructions stay in the private detail file."""
    by_subject, scans, links = defaultdict(list), defaultdict(list), defaultdict(list)
    for item in st.links:
        links[item["estimate_id"]].append(item)
    for acq in st.acq.values():
        if acq["modality"] == "T1w":
            scans[acq["subject"]].append(acq)
    for row in st.anatomy:
        sub = row["subject"]
        evidence = visit_evidence(st, row, links[row["estimate_id"]], scans[sub])
        lut = label_status(row, image)
        values, status = measurements(row, lut, evidence)
        row.update(
            evidence,
            hippocampal_lut=lut,
            fs_status=status,
            flags=join(row["_flags"]),
            alerts=join(row["_alerts"]),
        )
        by_subject[sub].append(
            dict(
                **evidence,
                **values,
                fs_status=status,
                fs_version=version(row["version"]),
                fs_build_status=(
                    "unconfirmed" if "unknown_or_conflicting_build" in row["_flags"] else "recorded"
                ),
                hippocampal_lut=lut,
            )
        )
    table = []
    for sub in sorted(requested):
        records, t1s = by_subject[sub], scans[sub]
        out = dict(
            subject=sub,
            t1_count=len(t1s),
            fs_count=len(records),
            t1_visits=join(a["session"] for a in t1s if valid_key(sub, a["session"])),
            fs_status="no_reconstruction" if sub in st.people else "no_record",
            visit_confidence="unresolved",
            visual_qc="unreviewed",
            deepwmh_snapshot=snapshot_status,
        )
        if sub in st.blocked:
            out.update(fs_status="identity_hold", visit_confidence="conflict")
        elif len(records) > 1:
            out.update(fs_status="multiple_reconstructions", visit_confidence="competing")
        elif records:
            out.update(records[0])
        if sub not in st.blocked:
            for ses in ("01", "02"):
                out[f"deepwmh_ses{ses}_mm3"] = snapshot.get((sub, "ses-" + ses))
        # Whitelist columns. Paths, free text, acquisition metadata and logs stay in the audit.
        table.append({k: out.get(k) for k in COLUMNS})
    return table


def totals(table, count):
    def full(r):
        return all(r[k] is not None for k in BILATERAL)

    labels = {"checked_local", "checked_image"}
    lines = [
        "Private preliminary FreeSurfer recovery. Visual QC is pending.",
        f"Unique IDs requested   {count}",
        f"Rows after source policy   {len(table)}",
        f"One reconstruction   {sum(r['fs_count'] == 1 for r in table)}",
        f"Both bilateral volumes and eTIV, including provisional values   {sum(map(full, table))}",
        f"Checked hippocampal lookup   {sum(r['hippocampal_lut'] in labels for r in table)}",
        f"Verified visit with both bilateral volumes, eTIV and checked lookup   "
        f"{sum(full(r) and r['hippocampal_lut'] in labels and bool(r['verified_visit']) for r in table)}",
        "Visit confidence",
    ]
    levels = Counter(r["visit_confidence"] for r in table)
    lines.extend(f"  {key}   {n}" for key, n in sorted(levels.items()))
    lines += ["Lookup status"]
    lut = Counter(r["hippocampal_lut"] or "no_selection" for r in table)
    lines.extend(f"  {key}   {n}" for key, n in sorted(lut.items()))
    return "\n".join(lines) + "\n"


def aggregate(table):
    """Same disclosure threshold as the full audit. No input strings or small cells."""
    counts = {
        "Both bilateral volumes and eTIV, including provisional candidates": sum(
            all(r[k] is not None for k in BILATERAL) for r in table
        ),
        "Checked hippocampal lookup": sum(
            r["hippocampal_lut"] in {"checked_local", "checked_image"} for r in table
        ),
        "Verified visit": sum(bool(r["verified_visit"]) for r in table),
        "Suggested visit only": sum(bool(r["suggested_visit"]) for r in table),
        "Neither visit field populated": sum(
            not (r["verified_visit"] or r["suggested_visit"]) for r in table
        ),
    }
    lines = ["Preliminary FreeSurfer results. Counts below ten are suppressed. Visual QC is pending."]
    lines.extend(f"{name} = {n if n >= 10 else 'suppressed'}" for name, n in counts.items())
    return "\n".join(lines) + "\n"


def recover(args, cfg, dest, revision):
    host = args.ssh_host or "linux2"
    check_host(host)
    roster = subject_list(args.sublist)
    policy = source_exclusions(cfg["exclusions_root"])
    requested = roster - policy
    if not requested:
        raise ValueError("No requested IDs available under the current source policy")
    sra = Path(cfg["sra_root"])
    for root in (sra / "bids", sra / "derivatives/freesurfer"):
        if not os.access(root, os.R_OK | os.X_OK) or not any(root.iterdir()):
            raise ValueError(f"Empty or inaccessible source tree. Check the mount at {root}")
    with tempfile.TemporaryDirectory(prefix=".pending-fs-", dir=dest) as tmp:
        stage = Path(tmp)
        final = dest / (
            "fs-preliminary-"
            + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
            + "-"
            + stage.name[-8:]
        )
        st = Study(cfg, stage)
        st.excluded = policy
        st.fingerprint(args.sublist)
        st.load_ledger()
        print("Checking the requested anatomical scans and repeat acquisitions...", flush=True)
        scan_bids(st, requested)
        duplicates(st)
        print("Reading FreeSurfer stats and comparing the imported anatomy with T1 images...", flush=True)
        anatomy(st, subjects=requested)
        image = container_lut(st) if any(not r["lut"] for r in st.anatomy) else {"state": "unused"}
        snapshot, status = previous_deepwmh(st, dest, requested)
        table = project(st, requested, image, snapshot, status)
        summary = totals(table, len(roster))
        write_table(stage / "preliminary.tsv", table, COLUMNS)
        write_table(
            stage / "reconstructions.tsv", st.anatomy, ("subject", "estimate_id", "visit_confidence")
        )
        write_table(stage / "sources.tsv", st.links, ("estimate_id", "role", "path", "status"))
        write_table(stage / "discrepancies.tsv", st.problems, ("reason", "target", "detail"))
        (stage / "summary.txt").write_text(summary)
        (stage / "paste_back.txt").write_text(aggregate(table))
        st.manifest.update(
            revision=revision,
            python=sys.version,
            command=shlex.join([sys.executable, *sys.argv]),
            directory=os.getcwd(),
            settings=cfg,
            output=str(final),
            fingerprints=st.files,
            image_lut=image,
            deepwmh_snapshot=status,
            preliminary_sha256=sha(stage / "preliminary.tsv"),
        )
        (stage / "run_manifest.json").write_text(json.dumps(st.manifest, indent=2, sort_keys=True) + "\n")
        if source_exclusions(cfg["exclusions_root"]) != policy:
            raise ValueError("Source policy changed during recovery. Run again.")
        stage.rename(final)
    print(summary, end="")
    print("Separate DeepWMH columns from the previous audit:", status)
    print("Private preliminary table:", final / "preliminary.tsv")
    print("Aggregate for review:", final / "paste_back.txt")
    print("To copy only this table, run on your Mac:")
    remote = shlex.quote(host + ":" + str(final / "preliminary.tsv"))
    print(f'(umask 077 && scp {remote} "$HOME/Downloads/{final.name}.tsv")')
    return 0
