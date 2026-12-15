"""RF1-wide counts from an existing private audit. Only fixed categories leave Linux2."""

from __future__ import annotations

from collections import Counter, defaultdict
import csv
import io
import re

from .core import TRUE

IMAGE_ERRORS = frozenset(
    """not_3d not_nifti spatial_units_not_mm no_coded_affine qform_sform_conflict
    invalid_affine_or_voxel_size nonfinite grid_mismatch nonbinary invalid_probability_scale
    unbound_transform invalid_rigid_transform unexplained_processing_grid""".split()
)
CLASSIFICATIONS = frozenset(
    """single_visit within_visit_composite multi_visit_composite reused
    longitudinal_time_point longitudinal_base unresolved""".split()
)


def rows(run, name, required):
    path = run / name
    if path.resolve() != path or not path.is_file():
        raise ValueError(f"Missing or linked audit table {name}")
    with path.open(encoding="utf-8-sig", newline="") as f:
        records = csv.DictReader(f, delimiter="\t", strict=True)
        fields = records.fieldnames or []
        if len(fields) != len(set(fields)) or not set(required) <= set(fields):
            raise ValueError(f"Unexpected audit columns in {name}")
        for row in records:
            if None in row or None in row.values():
                raise ValueError(f"Incomplete audit row in {name}")
            yield row


def breakdown(lines, heading, counts):
    lines.extend(["", f"| {heading} | Count |", "|---|---:|"])
    for label, n in sorted(counts.items(), key=lambda pair: (-pair[1], pair[0])):
        lines.append(f"| `{label}` | {n} |")


def report(run, visits, revision, *, inspect_data=None):
    """Use the same people and visits as the matched release, including unassigned maps."""
    if not re.fullmatch("[0-9a-f]{40}", revision):
        raise ValueError("Cannot identify the published structural tables.")
    records = csv.DictReader(io.StringIO(visits.decode("utf-8")), delimiter="\t")
    public = {(r["subject"], r["session"]) for r in records}
    people = {sub for sub, _ in public}
    deep, maps = set(), defaultdict(set)
    for r in rows(run, "wmh_candidates.tsv", ("subject", "session", "variant")):
        sub, ses = r["subject"], r["session"]
        if sub not in people or not r.get("path"):
            continue
        if r["variant"] == "deepwmh" and (sub, ses) in public:
            deep.add(r["path"])
        elif r["variant"] in TRUE:
            maps[r["path"]].add(ses)

    failures = Counter()
    for r in rows(run, "discrepancies.tsv", ("reason", "target", "detail")):
        if r["reason"] == "image_check_failed" and r["target"] in deep:
            label = r["detail"].strip()
            failures[label if label in IMAGE_ERRORS else "other_private_error"] += 1

    fs = Counter()
    for r in rows(run, "anatomy.tsv", ("subject", "classification")):
        if r["subject"] in people:
            label = r["classification"]
            fs[label if label in CLASSIFICATIONS else "other"] += 1

    unassigned = sum(len(v) != 1 or "" in v for v in maps.values())
    lines = [
        "# RF1 structural diagnostics",
        "",
        f"Based on [structural tables at `{revision[:7]}`](https://github.com/DVS-Lab/rf1-wmh/tree/{revision}/results/structural).",
        f"The release contains {len(people)} people and {len(public)} visits.",
        "",
        "| Audit measure | Count |",
        "|---|---:|",
        f"| DeepWMH files for released visits | {len(deep)} |",
        f"| DeepWMH image check failures | {sum(failures.values())} |",
        f"| TrUE-Net maps | {len(maps)} |",
        f"| TrUE-Net maps without a unique session | {unassigned} |",
        f"| FreeSurfer reconstructions | {sum(fs.values())} |",
    ]
    if failures:
        breakdown(lines, "DeepWMH image check", failures)
    if fs:
        breakdown(lines, "FreeSurfer classification", fs)
    lines += [
        "",
        "File counts use distinct output paths. Failures count recorded checks. "
        "TrUE-Net and FreeSurfer include records for released people even when the visit is unresolved. "
        "These counts alone cannot establish whether segmentation must be repeated.",
        "",
    ]
    if inspect_data is not None:
        from .probes import inspect_audit

        lines.append(inspect_audit(inspect_data, public))
    return "\n".join(lines)
