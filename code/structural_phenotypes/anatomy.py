"""FreeSurfer stats parsing and conservative reconstruction-level source attribution."""

from __future__ import annotations

from collections import defaultdict
import os
from pathlib import Path
import re

import nibabel as nib
import numpy as np

from .images import load, same_grid
from .core import HIP, ENT, number, join, uid, label, IMAGE_ERRORS

LABELS = {"Left-Hippocampus": 17, "Right-Hippocampus": 53}
REF = re.compile(
    r"(?<![\w./])(?:[^\s\"'<>;,()\[\]]*/)?sub-[A-Za-z0-9]+/(?:ses-[A-Za-z0-9]+/)?anat/[^/\s\"'<>;,()\[\]]+_(?:T1w|T2w|FLAIR)\.nii(?:\.gz)?"
)


def valid_labels(text):
    lines = [s.split()[:2] for s in text.splitlines() if s.strip() and not s.lstrip().startswith("#")]
    return all(
        [r for r in lines if r[0] == str(v) or r[-1] == k] == [[str(v), k]] for k, v in LABELS.items()
    )


def lookup_table(st, folder):
    choices = [
        st.cfg.get("lut"),
        folder / "FreeSurferColorLUT.txt",
        folder.parent / "FreeSurferColorLUT.txt",
    ]
    if os.getenv("FREESURFER_HOME"):
        choices.append(Path(os.environ["FREESURFER_HOME"]) / "FreeSurferColorLUT.txt")
    for p in choices:
        if p and Path(p).is_file():
            return str(p), valid_labels(st.read(Path(p)))
    return "", False


def headers(text, name):
    return re.findall(r"^#\s*" + name + r"[ \t]+(.+?)\s*$", text, re.M)


def etiv(text):
    return [
        list(map(str.strip, x.split(",")))
        for x in headers(text, "Measure")
        if "EstimatedTotalIntraCranialVol" in x or ", eTIV," in x
    ]


def value(text, name, field, units, seg=None):
    head = headers(text, "ColHeaders")
    if len(head) != 1:
        raise ValueError("column_header")
    cols = head[0].split()
    if len(set(cols)) != len(cols) or not {"StructName", field} <= set(cols):
        raise ValueError("missing_or_duplicate_column")
    i = cols.index(field) + 1
    declared = headers(text, rf"TableCol\s+{i}\s+Units")
    linked = headers(text, rf"TableCol\s+{i}\s+ColHeader")
    if (linked and linked != [field]) or (
        declared != [units] and not (field == "Volume_mm3" and not declared)
    ):
        raise ValueError("unexpected_units_or_field")
    rows = []
    for line in text.splitlines():
        cells = line.split()
        if cells and not line.startswith("#"):
            row = dict(zip(cols, cells))
            if row.get("StructName") == name or (seg and row.get("SegId") == str(seg)):
                if len(cells) != len(cols):
                    raise ValueError("partial_stats")
                rows.append(row)
    if len(rows) != 1:
        raise ValueError("duplicate_or_missing_label")
    row = rows[0]
    if row["StructName"] != name or (seg and row.get("SegId") != str(seg)):
        raise ValueError("segid_mismatch")
    n = number(row[field])
    if n is None or n <= 0:
        raise ValueError("nonpositive_or_nonfinite")
    return n


def reread(path, name, field):
    """Independent second read, using positions in the original text, no parsed records."""
    lines = path.read_text(errors="replace").splitlines()
    if field == "eTIV":
        return float(
            next(s for s in lines if s.startswith("#") and "EstimatedTotalIntraCranialVol," in s).split(
                ","
            )[-2]
        )
    keys = next(s for s in lines if s.startswith("#") and "ColHeaders " in s).split("ColHeaders")[1].split()
    record = next(s.split() for s in lines if not s.startswith("#") and name in s.split())
    return float(record[keys.index(field)])


def stats(st, folder, row):
    files = ("aseg.stats", "lh.aparc.stats", "rh.aparc.stats")
    errors = defaultdict(list)
    repeats = []
    independent = []
    lut, valid_lut = lookup_table(st, folder)
    row.update(lut=lut, lut_verified=valid_lut)
    for i, file in enumerate(files):
        path = folder / "stats" / file
        text = st.read(path)
        st.link(row["estimate_id"], "stats", path, state="found" if text else "missing")
        side = "l" if i == 1 else "r"
        ident = []
        if not text:
            ident.append("missing_stats")
        elif headers(text, "subjectname") != [folder.name]:
            ident.append("stats_subject")
        row[file + "_present"] = bool(text)
        versions = headers(text, "cvs_version") + headers(text, "version")
        row[file + "_version"] = join(versions)
        for v in versions:
            match = re.search(r"\b(\d+\.\d+\.\d+)\b", v)
            if match and row["version"] and match[1] not in row["version"]:
                ident.append("build_mismatch")
        ev = etiv(text)
        if i:
            if "stats_subject" not in ident:
                repeats += ev
            if headers(text, "hemi") != [side + "h"]:
                ident.append("wrong_hemisphere")
            annot = headers(text, "AnnotationFile")
            row[side + "h_annotation"] = join(annot)
            if (
                len(annot) != 1
                or Path(annot[0]).name != side + "h.aparc.annot"
                or any(part.startswith("sub-") and part != folder.name for part in Path(annot[0]).parts)
            ):
                ident.append("wrong_atlas")
            specs = [
                (f"entorhinal_{side}_{out}", "entorhinal", col, unit, None)
                for out, col, unit in (
                    ("mm3", "GrayVol", "mm^3"),
                    ("thickness_mm", "ThickAvg", "mm"),
                    ("area_mm2", "SurfArea", "mm^2"),
                )
            ]
        else:
            row["etiv_header"] = join(",".join(x) for x in ev)
            key = "etiv_mm3"
            errors[key] += ident
            if (
                len(ev) == 1
                and len(ev[0]) == 5
                and ev[0][:2] == ["EstimatedTotalIntraCranialVol", "eTIV"]
                and ev[0][4] in ("mm^3", "mm3")
            ):
                x = number(ev[0][3])
                if x and x > 0:
                    row[key] = x
                    try:
                        if reread(path, "", "eTIV") != x:
                            errors[key].append("independent_mismatch")
                        else:
                            independent.append(key)
                    except (OSError, StopIteration, ValueError, IndexError):
                        errors[key].append("independent_failed")
                else:
                    errors[key].append("invalid_etiv")
            else:
                errors[key].append("etiv_header")
            specs = [(k, name, "Volume_mm3", "mm^3", seg) for k, (name, seg) in zip(HIP, LABELS.items())]
        for key, name, field, units, seg in specs:
            if field in ("Volume_mm3", "GrayVol"):
                row[key + "_raw_rows"] = join(
                    s for s in text.splitlines() if not s.startswith("#") and name in s.split()
                )
            errors[key] += ident
            if seg and not valid_lut:
                errors[key].append("lut_unverified")
            try:
                row[key] = value(text, name, field, units, seg)
                if reread(path, name, field) != row[key]:
                    errors[key].append("independent_mismatch")
                else:
                    independent.append(key)
            except (OSError, ValueError, IndexError, StopIteration) as exc:
                errors[key].append(str(exc) or "independent_failed")
    row["independent_checked"] = join(independent)
    row["other_etiv_headers"] = join(",".join(x) for x in repeats)
    for ev in repeats:
        if len(ev) != 5 or ev[4] not in ("mm^3", "mm3") or number(ev[3]) != row.get("etiv_mm3"):
            errors["etiv_mm3"].append("etiv_disagreement")
    for l, r, b in (HIP, ENT):
        if row.get(l) and row.get(r):
            row[b + "_raw"] = row[l] + row[r]
            if abs(row[l] - row[r]) / (row[l] + row[r]) > 0.25:
                row["_alerts"].append("asymmetry_" + b)
        errors[b] = errors[l] + errors[r]
        if not errors[b] and row.get(b + "_raw"):
            row[b] = row[b + "_raw"]
    row["_errors"] = errors
    for k, err in errors.items():
        if err:
            st.issue(join(err), row["estimate_id"], k)
    row["stats_flags"] = join(k + "=" + join(v) for k, v in errors.items() if v)


def context_paths(st, sub):
    fm = st.sra / "derivatives/fmriprep"
    yield fm / (sub + ".html")
    for pat in (
        "anat/*desc-preproc_T1w.json",
        "ses-*/anat/*desc-preproc_T1w.json",
        "log/*/*.toml",
        "log/*/*.json",
        "anat/*xfm.*",
        "ses-*/anat/*xfm.*",
    ):
        for p in sorted((fm / sub).glob(pat)):
            if "space-" not in p.name:
                yield p
    yield from sorted((st.sra / "logs/runs").glob("*fmriprep-" + sub + ".log"))


def compare_original(st, row, original, native=()):
    """Record raw T1 candidates for review without assigning a reconstruction.

    Canonical orientation only permutes/flips array indices. No interpolation,
    spatial fitting, intensity adjustment or approximate voxel comparisons.
    """
    try:
        ref = nib.as_closest_canonical(nib.load(original))
        if len(ref.shape) != 3:
            raise ValueError("orig_not_3d")
        voxels = np.asarray(ref.dataobj)
        if not np.isfinite(voxels).all() or voxels.min() == voxels.max():
            raise ValueError("invalid_orig_intensities")
    except Exception as exc:
        st.issue("unreadable_orig", original, exc)
        return

    def compare(path):
        try:
            raw = nib.as_closest_canonical(load(path))
            same_grid(ref, raw)
            return "equal" if np.array_equal(voxels, np.asarray(raw.dataobj)) else "different_values"
        except Exception as exc:
            if str(exc) != "grid_mismatch":
                st.issue("orig_comparison_failed", path, exc)
                return "failed"
            return "different_grid"

    for a in st.acq.values():
        if a["subject"] != row["subject"] or a["modality"] != "T1w" or a["flags"]:
            continue
        state = compare(a["path"])
        if state != "failed":
            st.link(row["estimate_id"], "orig_comparison", original, a, state)
    for path in native:
        st.fingerprint(path, False)
        st.link(row["estimate_id"], "native_comparison_" + original.stem, path, state=compare(path))


def reconstruction(st, folder, sub, *, recovery=False):
    rid = uid("fs", folder.relative_to(st.sra))
    scripts = folder / "scripts"
    row = dict(
        estimate_id=rid,
        subject=sub,
        session="",
        path=str(folder),
        family="FreeSurfer",
        _alerts=[],
        _flags=[],
        _sources=[],
        _errors={},
    )
    flags = row["_flags"]
    rec, problems = st.record(folder / "stats/aseg.stats", rid, sub)
    flags += problems
    logs = []
    for pat in (
        "recon-all.log*",
        "recon-all.cmd*",
        "recon-all-status.log",
        "recon-all.done",
        "recon-all.env",
    ):
        for p in sorted(scripts.glob(pat)):
            if p.is_file() and p.suffix != ".gz":
                logs.append(st.read(p))
                st.link(rid, "reconstruction_log", p)
    text = "\n".join(logs)
    stamp = st.read(scripts / "build-stamp.txt").strip()
    builds = set(re.findall(r"freesurfer-[\w.+-]+-\d+\.\d+\.\d+[\w.+-]*", text + " " + stamp, re.I))
    row["version"] = join(builds) or rec.get("version", "")
    if len(builds) > 1 or not row["version"] or (rec and builds and rec["version"] not in builds):
        flags.append("unknown_or_conflicting_build")
    done = (scripts / "recon-all.done").is_file() or "finished without error" in text or bool(rec)
    if (
        (scripts / "recon-all.error").exists()
        or any(scripts.glob("IsRunning*"))
        or re.search(r"exited with ERRORS|recon-all.*failed", text, re.I)
    ):
        done = False
    row["processing_status"] = "complete" if done else "incomplete_or_conflicting"
    if not done:
        flags.append("incomplete_reconstruction")
    # fMRIPrep evidence can identify discrepancies and reuse but cannot by itself
    # establish which T1s went into an already-existing reconstruction.
    context = []
    native = []
    for p in context_paths(st, sub):
        if p.is_file():
            st.link(rid, "fmriprep_context", p)
            if recovery and p.name.endswith("_desc-preproc_T1w.json"):
                native.extend(
                    p.with_suffix(ext)
                    for ext in (".nii.gz", ".nii")
                    if p.with_suffix(ext).is_file()
                    and p.with_suffix(ext)
                    .resolve()
                    .is_relative_to((st.sra / "derivatives/fmriprep" / sub).resolve())
                )
            if p.suffix in (".json", ".toml", ".log", ".html", ".txt"):
                context.append(st.read(p))
            else:
                st.fingerprint(p, False)
    context = "\n".join(context)
    # A path printed in a report or warning is insufficient. Check the input
    # arguments, imported originals and source metadata, separately from context.
    refs = set()
    for line in text.splitlines():
        if re.search(r"(?:^|\s)(?:-i|-T2|-FLAIR|--input)\s", line) or (
            "mri_convert" in line and re.search(r"orig/\d{3}\.mgz", line)
        ):
            refs.update(REF.findall(line))
    for cmd in re.findall(r"(?:^|\s)recon-all[^\n]*", text):
        ids = re.findall(r"\s-(?:s|subjid|subject)\s+([^\s]+)", cmd)
        if any(x.strip("'\"") != folder.name for x in ids):
            flags.append("recon_subject_conflict")

    for p in sorted((folder / "mri/orig").glob("*")):
        if p.is_symlink():
            refs.update(REF.findall(str(p.resolve())))
        if p.suffix in (".json", ".txt"):
            refs.update(REF.findall(st.read(p)))
        st.link(rid, "orig", p)
    for p in (scripts / "recon-all.inputs", folder / "mri/orig.json"):
        refs.update(REF.findall(st.read(p)))
    refs.update(p for p in rec.get("inputs", []) if REF.search(p))
    supporting = set(REF.findall(context)) | set(REF.findall(text))
    proof = set()
    aux = []
    for ref in sorted(refs | supporting):
        kind = ref.split(".nii")[0].split("_")[-1]
        a = st.lookup(ref, sub, kind)
        direct = ref in refs
        role = ("input_" if direct else "context_") + kind
        st.link(rid, role, ref, a, "matched" if a else "unresolved")
        if direct and kind == "T1w":
            if not a or a["flags"]:
                flags.append("unresolved_t1")
            elif a["acquisition_id"] not in proof:
                row["_sources"].append(a)
                proof.add(a["acquisition_id"])
        elif direct:
            if not a or a["flags"]:
                flags.append("unresolved_auxiliary")
            elif a:
                aux.append(a)
    orig = list((folder / "mri/orig").glob("[0-9][0-9][0-9].mgz"))
    if len(orig) > len(proof):
        flags.append("incomplete_source_set")
    for p in sorted((folder / "stats").glob("*.stats")):
        if p.name not in ("aseg.stats", "lh.aparc.stats", "rh.aparc.stats"):
            st.link(rid, "alternative_stats", p, state="not_used")
    visits = {a["session"] for a in row["_sources"]}
    row["source_ids"] = join(proof)
    claimed = re.findall(r"(?:^|_)(ses-[a-zA-Z0-9]+)(?:[._]|$)", folder.name)
    if claimed and visits and set(claimed) != visits:
        flags.append("session_claim_conflict")
    for p in (folder / "mri/transforms/talairach.xfm", folder / "mri/transforms/talairach.lta"):
        if p.is_file():
            st.link(rid, "etiv_registration", p)
            st.read(p)
    row["source_set"] = uid(*sorted(proof)) if proof else ""
    row["source_visits"] = join(visits)
    row["fmriprep_context_inputs"] = join(supporting)
    row["context_versions"] = join(re.findall(r"fMRIPrep[ -]+(?:v)?(\d+\.\d+\.\d+)", context, re.I))
    row["reuse_evidence"] = bool(
        re.search(r"(?:reus\w+|existing|skip\w*)[^\n]{0,60}(?:recon-all|FreeSurfer)", context, re.I)
    )
    if ".long." in folder.name or re.search(r"\s-long\s", text):
        kind = "longitudinal_time_point"
    elif (
        re.search(r"\s-base\s", text)
        or (scripts / "base-tps").exists()
        or re.search(r"(?:^|[._-])base(?:$|[._-])", folder.name)
    ):
        kind = "longitudinal_base"
    elif not proof or "unresolved_t1" in flags or "incomplete_source_set" in flags:
        kind = "unresolved"
    elif len(visits) > 1:
        kind = "multi_visit_composite"
    elif row["reuse_evidence"]:
        kind = "reused"
    elif len(proof) > 1:
        kind = "within_visit_composite"
    else:
        kind = "single_visit"
    row["classification"] = kind
    if kind == "unresolved" or recovery:
        for p in sorted(orig):
            compare_original(st, row, p, native)
    if rec and rec.get("session") and (len(visits) != 1 or label(rec["session"], "ses") not in visits):
        flags.append("record_session_conflict")
    if kind in ("single_visit", "within_visit_composite", "reused"):
        row["session"] = next(iter(visits))
        if any(a["session"] != row["session"] for a in aux):
            flags.append("mixed_inputs")
    else:
        flags.append(kind)
    if len({ses for s, ses, k in st.by_visit if s == sub and k == "T1w" and st.by_visit[s, ses, k]}) > 1:
        row["_alerts"].append("check_prior_reuse")
    for a in st.acq.values():
        if a["subject"] == sub and a["modality"] == "T1w" and a["acquisition_id"] not in proof:
            st.link(rid, "other_t1", a["path"], a, "candidate")
    stats(st, folder, row)
    st.add(sub, row["session"], "freesurfer")
    return row


def anatomy(st, subjects=None):
    targets = {}
    roots = sorted((st.sra / "derivatives").glob("freesurfer*"))
    for root in roots:
        if not root.is_dir():
            continue
        folders = (
            set(root.glob("sub-*"))
            | {p.parent for p in root.glob("*/stats")}
            | {p.parent for p in root.glob("sub-*/*/stats")}
        )
        for p in sorted(folders):
            if (
                p.name.startswith("fsaverage")
                or not p.is_dir()
                or not ((p / "scripts").exists() or (p / "stats").exists())
            ):
                continue
            m = re.search(r"(?:^|[._/])sub-([a-zA-Z0-9]+)", p.relative_to(root).as_posix())
            if not m and not p.name.isdigit():
                st.issue("unknown_reconstruction_id", p)
                continue
            try:
                sub = label(m[1] if m else p.name)
            except ValueError as exc:
                st.issue(exc, p)
                continue
            if subjects is not None and sub not in subjects:
                continue
            st.add(sub, "", "freesurfer")
            if sub in st.excluded:
                continue
            if subjects is not None:
                names = re.findall(r"(?:^|[._/])(sub-[a-zA-Z0-9]+)", p.resolve().as_posix())
                if set(names) - {sub}:
                    st.blocked.add(sub)
                    st.issue("reconstruction_identity_conflict", p)
                    continue
            if p.resolve() in targets:
                old = targets[p.resolve()]
                st.link(old["estimate_id"], "reused_reconstruction", p, state="alias")
                if sub != old["subject"]:
                    old["_flags"].append("subject_collision")
                st.issue("reused_reconstruction", p)
                continue
            try:
                row = reconstruction(st, p, sub, recovery=subjects is not None)
                targets[p.resolve()] = row
                st.anatomy.append(row)
            except (KeyError, *IMAGE_ERRORS) as exc:
                if subjects is not None:
                    st.blocked.add(sub)
                st.issue("unreadable_reconstruction", p, exc)
