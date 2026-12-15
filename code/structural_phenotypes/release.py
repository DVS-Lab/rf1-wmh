"""Build a new public dataset from a small, explicit subset of the private audit."""

from __future__ import annotations

import math
import re

from .core import ANAT, ENDPOINTS, WMH, sha, write_table
from .qc import FAILURES, agreements, coverage

FILES = (
    "README.md",
    "visits.tsv",
    "qc.tsv",
    "coverage.tsv",
    "agreement.tsv",
    "figures/distributions.png",
    "figures/difference_all.png",
)
KEY = ("subject", "session")
VISIT = (*KEY, "t1w_scans", "flair_scans", *ENDPOINTS, "wmh_global_mm3")
QC = (
    *KEY,
    "measure",
    "acquisition_available",
    "processed",
    "numeric",
    "source_verified",
    "first_failure",
    "technical_flags",
    "visual_qc",
    "source_group",
    "version",
    "voxels",
    "voxel_mm3",
)


# Private reasons can include arbitrary exception text. Return only these constants.
FLAGS = frozenset(
    (
        "summary_only",
        "log_only",
        "failed_or_stale",
        "unresolved_derivative_visit",
        "unresolved_flair",
        "unresolved_auxiliary",
        "unbound_prediction",
        "mixed_inputs",
        "lut_unverified",
        "missing_stats",
        "wrong_atlas",
        "wrong_hemisphere",
        "unknown_or_conflicting_build",
        "incomplete_reconstruction",
        "etiv_disagreement",
        "mask_unverified",
        "completion_unverified",
        "unverified_container",
        "unverified_threshold",
        "image_check_failed",
        "mask_qform_sform_conflict",
        "flair_qform_sform_conflict",
        "t1w_qform_sform_conflict",
        "invalid_affine_or_voxel_size",
        "grid_mismatch",
        "nonbinary",
        "map_numbers_only",
        "map_match_same_collection",
        "map_match_other_collection",
        "map_matches_multiple_visits",
        "possible_cross_visit_t1",
        "fs_orig_compared",
        "fs_orig_exact_match",
        "count_mismatch",
        "volume_mismatch",
        "fsl_disagreement",
        "fsl_failed",
        "duplicate_summary",
        "competing_maps",
        "partial_summary",
        "reused_map_across_visits",
        "no_run_input",
    )
)


def valid_key(sub, ses):
    # Never pass a free-form folder label or an acquisition date through as an ID.
    return bool(re.fullmatch(r"sub-[0-9]{5}", sub) and re.fullmatch(r"ses-[0-9]{2}", ses))


def version(text):
    """Keep just the version triple. No raw build stamps, filenames or log strings."""
    match = re.fullmatch(
        r"(?i)(?:freesurfer-[a-z0-9_.-]+-|deepwmh[_-]?|truenet[_-]?)?v?([0-9]{1,2}\.[0-9]{1,2}\.[0-9]{1,2})(?:[-+][a-z0-9_.-]+|\.sif|\.simg)?",
        text,
    )
    return match[1] if match else ""


def numeric(value, *, integral=False):
    if value is None:
        return None
    if type(value) not in (float, int) or not math.isfinite(value) or value < 0:
        raise ValueError("Invalid public numeric field")
    if integral and type(value) is not int:
        raise ValueError("Noninteger count")
    return value


def tables(st, visits, status):
    # Only observed structural BIDS visits can contribute. Never serialize an input dict.
    index = {(q["subject"], q["session"], q["measure"]): q for q in status}
    eligible, public, checks = [], [], []
    seen = set()
    for v in visits:
        sub, ses = v["subject"], v["session"]
        if (
            not valid_key(sub, ses)
            or not v["observed"]
            or v.get("policy_hold")
            or sub in st.excluded
            or sub in st.blocked
        ):
            continue
        counts = [len(st.by_visit.get((sub, ses, kind), ())) for kind in ("T1w", "FLAIR")]
        if not any(counts):
            continue
        if (sub, ses) in seen:
            raise ValueError("Duplicate public visit")
        seen.add((sub, ses))
        eligible.append(v)
        out = dict(
            subject=sub, session=ses, t1w_scans=counts[0], flair_scans=counts[1], wmh_global_mm3=None
        )
        groups = {}
        for k in ENDPOINTS:
            q = index[sub, ses, k]
            record = v["_chosen"].get(k)
            reason = q["first_failure"]
            if reason not in FAILURES or bool(record) != q["source_verified"]:
                raise ValueError("Unexpected technical QC state")
            out[k] = numeric(v[k]) if record else None
            flags = q["technical_reason"].split("|") + q.get("recovery_evidence", "").split("|")
            row = dict(
                subject=sub,
                session=ses,
                measure=k,
                visual_qc="unreviewed",
                first_failure=reason,
                technical_flags="|".join(sorted(FLAGS.intersection(flags))),
                acquisition_available=bool(q["acquisition_available"]),
                processed=bool(q["processed"]),
                numeric=bool(q["numeric"]),
                source_verified=bool(record),
            )
            if record:
                if out[k] is None or record["subject"] != sub or record["session"] != ses:
                    raise ValueError("Candidate identity mismatch")
                # Local ordinals convey source equality only inside this visit.
                source = (
                    ("T1w", record["estimate_id"]) if k in ANAT else ("FLAIR", record["acquisition_id"])
                )
                row["source_group"] = groups.setdefault(source, len(groups) + 1)
                row["version"] = version(record["version"])
                if k in WMH:
                    row["voxels"] = numeric(record["recomputed_vox"], integral=True)
                    row["voxel_mm3"] = numeric(record["voxel_mm3"])
            checks.append(row)
        public.append(out)
    return eligible, public, checks


def readme(public, counts, revision):
    lines = [
        "# RF1 structural MRI candidates",
        "",
        f"{len({v['subject'] for v in public})} people and {len(public)} observed structural visits.",
        "Technical verification only. Human visual review and PI selection of the global WMH method are pending.",
        "",
        "| Measure | People with a value | Visits with a value |",
        "|---|---:|---:|",
    ]
    for r in counts:
        lines.append(f"| {r['measure']} | {r['traceable_people']} | {r['source_verified']} |")
    lines += [
        "",
        "## Same-visit completeness",
        "",
        "Both bilateral volumes, eTIV and the indicated WMH candidate must be present together.",
        "",
        "| WMH measure | People | Visits |",
        "|---|---:|---:|",
    ]
    for k in WMH:
        complete = [r for r in public if all(r[f] is not None for f in (ANAT[2], ANAT[5], "etiv_mm3", k))]
        lines.append(f"| {k} | {len({v['subject'] for v in complete})} | {len(complete)} |")
    lines += [
        "",
        "## Interpretation",
        "",
        "- visits.tsv retains observed BIDS visits with a T1w or FLAIR scan. Volumes are raw mm³. Blank means unavailable or unresolved. A verified zero is retained.",
        "- qc.tsv gives technical stages for each measure. Numeric includes audit-only extractions. Technical flags are selected diagnostic codes. Only source-verified values enter visits.tsv. Source groups are meaningful only within one visit. Version triples omit build details.",
        "- Technical flags include recovery leads. A map match means equal voxel count, compatible volume and matching grid against a summary from the same or another collection. An exact FreeSurfer original match means equal voxel values on a matching grid. Neither establishes complete input history. See the runbook for details.",
        "- coverage.tsv summarizes visit-level stages, first failures and observed values. Visual review has not been inferred.",
        "- agreement.tsv and the difference plot compare identical FLAIR acquisitions. Differences are B minus A. Mask contrasts also require the same version. Repeated visits are dependent.",
        "- Scan counts describe available acquisitions. These tables do not establish study overlap or clinical validity.",
        "",
        f"Workflow revision `{revision}`. See the [runbook](../../code/structural_phenotypes/README.md).",
        "",
    ]
    return "\n".join(lines)


def prepare(st, visits, status):
    revision = st.manifest.get("workflow_revision") or ""
    if st.manifest.get("workflow_edits"):
        raise ValueError("Uncommitted workflow edits. Review git status and rerun.")
    if (
        "source_policy" in st.unknown
        or "bids" in st.unknown
        or st.manifest.get("source_policy") != "directories checked"
    ):
        raise ValueError("Source exclusions or BIDS unavailable. Only private outputs were prepared.")
    if not re.fullmatch("[0-9a-f]{40}", revision):
        raise ValueError("Cannot establish workflow revision for publication.")
    eligible, public, checks = tables(st, visits, status)
    if not public:
        raise ValueError("No observed RF1 structural visits qualify for publication.")
    # Recompute from the public population. Private aggregates include additional records.
    values = {(v["subject"], v["session"]): v for v in public}
    stages = [
        dict(
            q,
            value=values[q["subject"], q["session"]][q["measure"]],
            pending=q["source_verified"],
            reviewed=False,
            passed=False,
        )
        for q in checks
    ]
    counts = coverage(stages, overall_only=True)
    agreement, plots = agreements(st, eligible, overall_only=True)
    dest = st.out / "github"
    dest.mkdir()
    write_table(dest / "visits.tsv", public, VISIT)
    write_table(dest / "qc.tsv", checks, QC)
    write_table(dest / "coverage.tsv", counts)
    write_table(dest / "agreement.tsv", agreement)
    (dest / "README.md").write_text(readme(public, counts, revision), encoding="utf-8")
    from .report import figures

    figures(dest / "figures", plots, stages)
    st.manifest["github"] = {name: sha(dest / name) for name in FILES}
