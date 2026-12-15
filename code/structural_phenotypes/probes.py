"""Optional diagnosis on Linux2. Never alter images, measurements or eligibility."""

from __future__ import annotations

from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import re
import sys

import nibabel as nib
import numpy as np

from .core import TRUE, number, sha
from .diagnostics import rows
from .images import agrees, geometry


SCALED = "Integer endpoints with scaling roundoff"
EXPLAINED = "Originally flagged nonbinary and explained by integer scaling"
CORROBORATED = "Of the explained files, count and volume match the summary"
MATCHED = "Scaled files with foreground count and volume matching the summary"


def endpoint_count(img):
    """Recognize the precise integer representation of a saved floating 0/1 array.

    No intensity threshold or rounding. Every stored code must be a dtype endpoint.
    Reject constant images, intermediate codes and arbitrary two-level encodings.
    """
    proxy = img.dataobj
    dtype = img.get_data_dtype()
    if dtype.kind not in "ui" or dtype.itemsize > 2:
        return None
    limits = np.iinfo(dtype)
    low, high = int(limits.min), int(limits.max)
    slope = float(np.float32(1.0 / (high - low)))
    intercept = float(np.float32(-low / (high - low)))
    if (proxy.slope, proxy.inter) != (slope, intercept) or low * slope + intercept != 0:
        return None
    if not 0 < abs(high * slope + intercept - 1) <= np.finfo(np.float32).eps:
        return None
    raw = proxy.get_unscaled()
    if not ((raw == low) | (raw == high)).all():
        return None
    count = int(np.count_nonzero(raw == high))
    return count if 0 < count < raw.size else None


def mask_checks(row, fingerprints):
    """Return only fixed labels. Re-open the original hash-matched DeepWMH mask."""
    path = Path(row["path"])
    fp = fingerprints.get(str(path), {})
    digest = fp.get("sha256")
    if (
        not path.is_absolute()
        or not path.name.endswith((".nii.gz", ".nii"))
        or not digest
        or digest != row.get("sha256")
        or str(path.resolve()) != fp.get("resolved")
        or not path.is_file()
        or sha(path) != digest
    ):
        return ["Missing, changed or unbound file"]
    img = nib.load(path)
    if len(img.shape) != 3 or img.header.get_xyzt_units()[0] != "mm":
        return ["Other shape or units"]
    labels = []
    q, qc = img.get_qform(coded=True)
    s, sc = img.get_sform(coded=True)
    if qc and sc and not np.allclose(q, s, atol=1e-3, rtol=0):
        corners = np.array(list(product(*[(0, n - 1) for n in img.shape])))
        delta = nib.affines.apply_affine(q, corners) - nib.affines.apply_affine(s, corners)
        gap = np.linalg.norm(delta, axis=1).max()
        if not np.isfinite(gap):
            labels.append("Invalid spatial transform")
        elif gap <= 0.01:
            labels.append("Mask qform and sform conflict, maximum corner offset up to 0.01 mm")
        elif gap <= 1:
            labels.append("Mask qform and sform conflict, maximum corner offset over 0.01 to 1 mm")
        else:
            labels.append("Mask qform and sform conflict, maximum corner offset over 1 mm")
    count = endpoint_count(img)
    if count is None:
        data = np.asanyarray(img.dataobj)
        if ((data == 0) | (data == 1)).all():
            labels.append("Exactly binary after scaling")
        else:
            labels.append("Other values requiring private inspection")
        return labels
    labels.append(SCALED)
    if img.get_data_dtype() == np.uint8:
        labels.append("Scaled unsigned 8-bit files with codes 0 and 255")
    info = geometry(img)
    if count == number(row.get("reported_vox")) and agrees(
        row.get("reported_mm3"), count * info["voxel_mm3"], count * info["header_mm3"]
    ):
        labels.append(MATCHED)
    return labels


def table(title, counts):
    return [
        f"## {title}",
        "",
        "| Check | Count |",
        "|---|---:|",
        *[f"| {k} | {v} |" for k, v in counts.items()],
        "",
    ]


def inspect_audit(data, visits):
    """Report evidence for each failure mechanism, without promoting any result."""
    run = Path(data["output"])
    people = {s for s, _ in visits}
    deep, maps, subjects = {}, defaultdict(set), {}
    collisions = set()
    for r in rows(run, "wmh_candidates.tsv", ("subject", "session", "variant", "estimate_id")):
        path = r.get("path")
        if not path or r["subject"] not in people:
            continue
        if r["variant"] == "deepwmh" and (r["subject"], r["session"]) in visits:
            deep.setdefault(path, r)
        elif r["variant"] in TRUE:
            maps[path].add(r["estimate_id"])
            subjects[r["estimate_id"]] = r["subject"]
            if "possible_visit_collision" in r.get("flags", "").split("|"):
                collisions.add(path)

    failed = {
        r["target"]
        for r in rows(run, "discrepancies.tsv", ("target", "reason", "detail"))
        if r["reason"] == "image_check_failed" and r["detail"].strip() == "nonbinary"
    }
    masks = Counter({SCALED: 0, MATCHED: 0, EXPLAINED: 0, CORROBORATED: 0})
    for i, (path, r) in enumerate(deep.items(), 1):
        if i == 1 or i % 50 == 0:
            print(f"Inspecting DeepWMH mask {i} of {len(deep)}", file=sys.stderr, flush=True)
        try:
            labels = mask_checks(r, data["fingerprints"])
        except (
            OSError,
            ValueError,
            TypeError,
            IndexError,
            EOFError,
            RuntimeError,
            nib.filebasedimages.ImageFileError,
        ):
            labels = ["Unreadable mask or invalid header"]
        masks.update(labels)
        if path in failed and SCALED in labels:
            masks[EXPLAINED] += 1
            masks[CORROBORATED] += int(MATCHED in labels)

    matches = defaultdict(set)
    compared = set()
    for r in rows(run, "map_checks.tsv", ("estimate_id", "proposed_session", "count_match", "mm3_match")):
        k = r["estimate_id"]
        visit = (subjects.get(k), r["proposed_session"])
        if visit not in visits:
            continue
        compared.add(k)
        if r["count_match"] == r["mm3_match"] == "True" and r.get("matching_grids"):
            matches[k].add(visit)
    match_sizes = Counter(len(set().union(*(matches[k] for k in ids))) for ids in maps.values())
    truenet = {
        "Paths with a session directory": sum(
            any(re.fullmatch(r"ses-[A-Za-z0-9]+", part) for part in Path(p).parts) for p in maps
        ),
        "Paths flagged for possible visit collision": len(collisions),
        "Maps compared to a summary at a released visit": sum(
            bool(ids & compared) for ids in maps.values()
        ),
        "Maps matching one visit by count, volume and grid": match_sizes[1],
        "Maps matching multiple visits by count, volume and grid": sum(
            n for k, n in match_sizes.items() if k > 1
        ),
    }
    fs = [
        r
        for r in rows(run, "anatomy.tsv", ("subject", "estimate_id", "classification"))
        if r["subject"] in people
    ]
    roles = defaultdict(set)
    for r in rows(run, "sources.tsv", ("estimate_id", "role")):
        if r["role"] in {"input_T1w", "context_T1w"}:
            roles[r["estimate_id"]].add(r["role"])
    anatomy = {
        "Reconstructions marked complete": sum(r.get("processing_status") == "complete" for r in fs),
        "All three statistics files present": sum(
            all(r.get(k + ".stats_present") == "True" for k in ("aseg", "lh.aparc", "rh.aparc")) for r in fs
        ),
        "Both hippocampal and entorhinal sides plus eTIV parsed": sum(
            all(
                number(r.get(k)) is not None
                for k in ("hippo_l_mm3", "hippo_r_mm3", "entorhinal_l_mm3", "entorhinal_r_mm3", "etiv_mm3")
            )
            for r in fs
        ),
        "Verified hippocampal label lookup": sum(r.get("lut_verified") == "True" for r in fs),
        "No direct BIDS T1w reference detected": sum(
            "input_T1w" not in roles[r["estimate_id"]] for r in fs
        ),
        "T1w references found only in supporting material": sum(
            roles[r["estimate_id"]] == {"context_T1w"} for r in fs
        ),
        "At least one matched T1w input": sum(bool(r.get("source_ids")) for r in fs),
        "Unresolved T1w reference": sum("unresolved_t1" in r.get("flags", "").split("|") for r in fs),
        "More original volumes than matched inputs": sum(
            "incomplete_source_set" in r.get("flags", "").split("|") for r in fs
        ),
    }
    lines = [
        "",
        *table("DeepWMH encoding and geometry", masks),
        *table("TrUE-Net session evidence", truenet),
        *table("FreeSurfer input evidence", anatomy),
        "Checks overlap. Integer scaling requires exactly two stored endpoint codes and the expected NIfTI scaling. "
        "Corner offsets describe mask headers. Numerical matches alone do not establish a visit. "
        "These checks leave all measurements and verification decisions unchanged.",
        "",
    ]
    return "\n".join(lines)
