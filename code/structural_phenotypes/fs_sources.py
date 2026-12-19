"""Additional evidence for the private preliminary table. Never mutate audit decisions."""

from __future__ import annotations

from collections import defaultdict
import os
from pathlib import Path
import re
import shutil
import subprocess

from .anatomy import valid_labels
from .core import entities, join, sha, sidecar
from .release import valid_key

# The upstream RF1 fMRIPrep wrapper uses this on Linux2. Never pull or build an image.
DEFAULT_IMAGE = "/ZPOOL/data/tools/fmriprep-25.2.5.simg"
READ_LUT = """
set -eu
for d in "${FREESURFER_HOME:-/opt/freesurfer}" /opt/freesurfer /usr/local/freesurfer; do
    if [ -r "$d/FreeSurferColorLUT.txt" ]; then
        printf 'FS_BUILD=%s\\n' "$(cat "$d/build-stamp.txt" 2>/dev/null || true)"
        cat "$d/FreeSurferColorLUT.txt"
        exit 0
    fi
done
exit 1
"""


def container_lut(st):
    """Read a single local reference table with no project or subject mounts."""
    path = Path(os.environ.get("FMRIPREP_IMAGE", DEFAULT_IMAGE)).expanduser()
    exe = shutil.which("apptainer") or shutil.which("singularity")
    if not exe or not path.is_absolute() or not path.is_file():
        return {"state": "unavailable"}
    try:
        st.fingerprint(path, False)
        result = subprocess.run(
            [exe, "exec", "--cleanenv", "--containall", str(path), "/bin/sh", "-c", READ_LUT],
            cwd=st.out,
            capture_output=True,
            text=True,
            timeout=60,
            check=True,
        )
        stamp, _, text = result.stdout.partition("\n")
        if not stamp.startswith("FS_BUILD=") or not text.strip():
            raise ValueError("missing container build or label output")
        saved = st.out / "FreeSurferColorLUT.txt"
        saved.write_text(text)
        return dict(
            state="valid" if valid_labels(text) else "conflict",
            build=stamp.removeprefix("FS_BUILD=").strip(),
            image=str(path),
            sha256=sha(saved),
        )
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        st.issue("container_lut_unavailable", path, type(exc).__name__)
        return {"state": "unavailable"}


def label_status(row, image):
    if row["lut"]:
        return "checked_local" if row["lut_verified"] else "conflict"
    if image["state"] != "valid":
        return image["state"]
    if not image["build"] or image["build"] != row["version"]:
        return "build_unconfirmed"
    return "checked_image"


def native_sources(st, row, path):
    """Resolve *all* declared sources, never just the first usable visit."""
    sub = row["subject"]
    subject_dir = st.sra / "derivatives/fmriprep" / sub
    meta = st.json(path)
    keys = [key for key in ("Sources", "RawSources") if key in meta]
    if not keys:
        return set(), "no_sources"
    ent = entities(path.name)
    if ent.get("sub") != sub[4:] or not path.resolve().is_relative_to(subject_dir.resolve()):
        return set(), "identity_conflict"
    session = path.parent.parent.name
    found = []
    for key in keys:
        refs = meta[key]
        if isinstance(refs, str):
            refs = [refs]
        if not isinstance(refs, list) or not refs:
            return set(), "unresolved_sources"
        source_set = set()
        for ref in refs:
            if not isinstance(ref, str):
                return set(), "unresolved_sources"
            acq = st.lookup(ref, sub, "T1w")
            ok = acq and not acq["flags"] and valid_key(sub, acq["session"])
            st.link(row["estimate_id"], "native_" + key, ref, acq, "matched" if ok else "unresolved")
            if not ok:
                return set(), "unresolved_sources"
            if (session.startswith("ses-") and session != acq["session"]) or (
                "ses" in ent and ent["ses"] != acq["session"][4:]
            ):
                return set(), "identity_conflict"
            source_set.add((acq["acquisition_id"], acq["session"]))
        found.append(source_set)
    if any(group != found[0] for group in found):
        return set(), "source_conflict"
    return {ses for _, ses in found[0]}, "resolved"


def input_hints(path, sub, t1s):
    """An intermediate filename or orig transform can suggest, never prove, a visit."""
    ent = entities(path.name)
    if ent.get("sub") != sub[4:] or "ses" not in ent:
        return set()
    return {
        a["session"]
        for a in t1s
        if not a["flags"]
        and a["session"] == "ses-" + ent["ses"]
        and all(entities(Path(a["path"]).name).get(k) == ent[k] for k in ("acq", "run", "rec") if k in ent)
    }


def imports(text):
    """Only extract named T1w inputs to recon-all or conversion into an original."""
    for line in text.splitlines():
        if "recon-all" in line or line.lstrip().startswith(("-i ", "--input ")):
            yield from re.findall(
                r"""(?:^|\s)(?:-i|--input)\s+["']?([^\s"']+T1w[^\s"']*\.nii(?:\.gz)?)""", line
            )
        elif "mri_convert" in line and re.search(r"orig/\d{3}\.mgz", line):
            yield from re.findall(r"""(?:^|\s)["']?([^\s"']+T1w[^\s"']*\.nii(?:\.gz)?)""", line)


def visit_evidence(st, row, links, t1s):
    """Keep import matches per original. An input may itself be a composite."""
    sub = row["subject"]
    direct = {a["session"] for a in row["_sources"]}
    original = set()
    matches = defaultdict(list)
    context = set()
    imported = set()
    resolved_ids = {a["acquisition_id"] for a in row["_sources"]}
    unbound = {
        Path(x["path"])
        for x in links
        if x["role"] == "input_T1w" and x["acquisition_id"] not in resolved_ids
    }
    signals = set()
    native = {}
    conflict = False
    bad_context = False
    if any(entities(path.name).get("sub", sub[4:]) != sub[4:] for path in unbound):
        conflict = True
        signals.add("foreign_input")
    for item in links:
        path, role = Path(item["path"]), item["role"]
        if role == "orig" and re.fullmatch(r"\d{3}\.mgz", path.name):
            original.add(path.stem)
        elif role == "orig_comparison" and item["status"] == "equal":
            matches[path.stem].append({item["source_session"]})
            signals.add("raw_voxel_match")
        elif role == "fmriprep_context":
            if path.name.endswith("_desc-preproc_T1w.json"):
                visits, state = native[path] = native_sources(st, row, path)
                st.link(row["estimate_id"], "native_sidecar", path, state=state)
                if visits:
                    signals.add("fmriprep_sources")
                    context.update(visits)
                elif state != "no_sources":
                    bad_context = True
            elif "_from-orig_to-T1w_mode-image_xfm." in path.name:
                hint = input_hints(path, sub, t1s)
                if hint:
                    signals.add("fmriprep_transform")
                    context.update(hint)
        elif role == "context_T1w" and item["source_session"]:
            context.add(item["source_session"])
            signals.add("processing_context")
        elif role == "reconstruction_log":
            # A conformed or bias-corrected input can still retain BIDS entities.
            for name in imports(st.read(path)):
                ent = entities(Path(name).name)
                if ent.get("sub", sub[4:]) != sub[4:]:
                    signals.add("foreign_input")
                    conflict = True
                    continue
                hint = input_hints(Path(name), sub, t1s)
                if not hint and "ses" in ent and ent.get("sub") == sub[4:]:
                    # The only visit still on disk cannot stand in for a
                    # different or missing input named during reconstruction.
                    signals.add("missing_named_input")
                    conflict = True
                if hint:
                    signals.add("import_filename")
                    context.update(hint)
                    imported.update(hint)

    for item in links:
        if item["role"].startswith("native_comparison_") and item["status"] == "equal":
            signals.add("native_voxel_match")
            path = Path(item["path"])
            visits, state = native[sidecar(path)]
            if visits:
                matches[item["role"].split("_")[-1]].append(visits)
                # A session-specific derivative can itself match the audit's raw
                # input filename pattern. Require an exact path under a known
                # mount plus the voxel match and complete source metadata.
                unbound.difference_update({path, Path("/base") / path.relative_to(st.sra)})
            elif state != "no_sources":
                conflict = True
    for groups in matches.values():
        if any(group != groups[0] for group in groups):
            conflict = True
    linked = {ses for groups in matches.values() for group in groups for ses in group}
    if direct:
        signals.add("reconstruction_input")
    if bad_context:
        signals.add("unresolved_fmriprep_sources")
    if row["reuse_evidence"]:
        signals.add("possible_reuse")
    if context - (direct | linked) and (direct or linked):
        signals.add("other_context_visits")

    flags = set(row["_flags"])
    claimed = set(re.findall(r"(?:^|[._])(ses-[A-Za-z0-9]+)(?=[._]|$)", Path(row["path"]).name))
    auxiliary = {x["source_session"] for x in links if x["role"] in ("input_T2w", "input_FLAIR")}
    available = {a["session"] for a in t1s}
    valid = {a["session"] for a in t1s if not a["flags"] and valid_key(sub, a["session"])}
    proven = direct | linked
    if (claimed and proven and claimed != proven) or (auxiliary and proven and auxiliary != proven):
        conflict = True
    if (row["session"] and linked - direct) or (proven and imported - proven):
        conflict = True

    def result(level, suggested=""):
        return dict(
            visit_confidence=level,
            verified_visit=suggested if level == "verified" else "",
            suggested_visit="" if level == "verified" else suggested,
            visit_evidence=join(signals),
            context_visits=join(s for s in context if valid_key(sub, s)),
            matched_visits=join(s for s in proven if valid_key(sub, s)),
        )

    if row["classification"].startswith("longitudinal"):
        return result("longitudinal")
    if conflict or flags & {
        "subject_collision",
        "recon_subject_conflict",
        "session_claim_conflict",
        "record_session_conflict",
        "mixed_inputs",
        "competing_evidence",
        "invalid_evidence",
    }:
        return result("conflict")
    if len(proven) > 1:
        return result("mixed")
    if row["processing_status"] != "complete" or "unresolved_auxiliary" in flags or unbound:
        return result("unresolved")
    if row["session"] and not flags and row["session"] in valid:
        return result("verified", row["session"])
    if original and original == set(matches) and len(linked) == 1 and linked <= valid:
        return result("supported", next(iter(linked)))
    if "unresolved_t1" in flags:
        return result("unresolved")
    if len(original) > 1 and original != set(matches):
        signals.add("incomplete_imports")
        return result("unresolved")
    clues = context | proven
    if bad_context or not clues <= valid:
        return result("unresolved")
    if len(clues) > 1:
        return result("ambiguous")
    if len(clues) == 1 and not row["reuse_evidence"]:
        candidate = next(iter(clues))
        if (claimed | auxiliary) - clues:
            return result("conflict")
        return result("suggestive", candidate)
    if len(available) == 1 and available == valid:
        if (claimed | auxiliary) - valid:
            return result("conflict")
        signals.add("one_T1_visit")
        return result("single_available", next(iter(valid)))
    return result("ambiguous" if len(available) > 1 else "unresolved")
