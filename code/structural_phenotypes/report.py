"""Private technical report and a small allowlisted, disclosure-limited summary."""

import logging

from matplotlib import pyplot as plt
import numpy as np

from .core import ENDPOINTS, ANAT, WMH, write_table
from .inventory import export_inventory
from .qc import coverage, project, patterns, agreements
from .review import review, save


def figures(dest, plots, status):
    dest.mkdir()
    fig, axes = plt.subplots(3, 4, figsize=(14, 8), layout="constrained")
    for ax, k in zip(axes.flat, ENDPOINTS):
        vals = [r["value"] for r in status if r["measure"] == k and r["source_verified"]]
        ax.set_title(k.removesuffix("_mm3") + f"  (n={len(vals)})", fontsize=11)
        if len(set(vals)) > 1:
            ax.hist(vals, bins=min(22, max(3, int(np.sqrt(len(vals))))), color="#216776")
            ax.ticklabel_format(axis="x", style="plain", useOffset=False)
            ax.locator_params(axis="x", nbins=4)
            ax.locator_params(axis="y", integer=True)
        else:
            caption = f"{vals[0]:,.2f} mm³" if vals else "No verified values"
            ax.text(0.5, 0.5, caption, ha="center", color="#216776", transform=ax.transAxes)
            ax.set_xticks([])
            ax.set_yticks([])
        ax.tick_params(labelsize=8)
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Traceable visit candidates   /   Raw volume (mm³) and number of visits", fontsize=15)
    save(fig, dest / "distributions.png")
    if not plots:
        fig, ax = plt.subplots(figsize=(8, 2), layout="constrained")
        ax.axis("off")
        ax.text(0.5, 0.5, "No verified WMH pairs on the same FLAIR acquisition", ha="center")
        save(fig, dest / "difference_all.png")
    for scope in sorted({p[0] for p in plots}):
        data = [p for p in plots if p[0] == scope]
        ncols = min(2, len(data))
        fig, axes = plt.subplots(
            (len(data) + 1) // 2,
            ncols,
            squeeze=False,
            figsize=(6 * ncols, 3.5 * ((len(data) + 1) // 2)),
            layout="constrained",
        )
        fig.suptitle("Paired FLAIR acquisitions   /   " + scope)
        for ax, (_, a, b, means, diff) in zip(axes.flat, data):
            ax.axhline(0, color="#9eacb8", linewidth=0.9)
            ax.axhline(np.median(diff), color="#c95921", ls="--", label="Median difference")
            ax.scatter(means, diff, color="#115868", alpha=0.65, s=17)
            ax.set_xlabel("Pair mean (mm³)")
            ax.set_ylabel("Signed difference (mm³)")
            ax.set_title(b[:-4] + " minus " + a[:-4] + f"   ·   n={len(diff)}")
            ax.legend(fontsize=8)
            ax.spines[["top", "right"]].set_visible(False)
        for ax in list(axes.flat)[len(data) :]:
            ax.axis("off")
        save(fig, dest / ("difference_" + scope + ".png"))


def dictionary(tables):
    definitions = {
        "subject": "String with sub- prefix. Never coerce to number.",
        "session": "String with ses- prefix. Empty when no visit is established.",
        "observed": "Session directory present in BIDS.",
        "expected": "Historical manifest or sessions entry. No inferred second visit.",
        "estimate_id": "Stable source key. See sources.tsv for many-to-many lineage.",
        "acquisition_id": "SHA-256 prefix of the relative BIDS file key.",
        "processed": "Native processing evidence for this measure. A summary alone is not proof.",
        "acquisition_available": "Visit has relevant modality, or candidate links to the input in record QC.",
        "numeric": "A numerical extraction exists, including audit-only reported values.",
        "pending": "Technically traceable and awaiting review.",
        "independent_vox": "Second read using complement count at the documented cutoff.",
        "source_verified": "Technical candidate with linked sources and numerical checks. No human pass implied.",
        "first_failure": "First failed stage in order from access through review. See all flags in qc.tsv.",
        "wmh_global_mm3": "Always empty pending PI selection, QC and frozen method/version.",
        "candidate_mm3": "Only the traceable recomputation. No substitution or imputation.",
        "recomputed_mm3": "Foreground count times absolute determinant of spatial affine.",
        "reported_mm3": "Original summary cell, possibly invalid or missing.",
        "reported_vox": "Original count, exact equality required on the same grid.",
        "recomputed_vox": "DeepWMH foreground label or TrUE-Net scaled probability strictly above 0.5.",
        "mask_encoding": "Exact binary values or verified unsigned 8-bit endpoints scaled by float32(1/255).",
        "same_collection": "Map and comparison summary reside in the same result collection.",
        "recovery_evidence": "Technical leads for follow-up. Never used to assign a visit or promote a measurement.",
        "independent_mm3": "Second read count times header voxel-size product.",
        "version": "Observed build or run identifier, never a wrapper default.",
        "classification": "Single visit, composite, reused, longitudinal or unresolved reconstruction.",
        "age_years": "Image-specific AgeAtScanYears or fingerprinted session-01 scanner age only.",
        "visual_qc": "Unreviewed until a human rates pass, review or fail.",
        "eligibility": "Technical hold, competing or pending. Extraction never assigns eligibility for release.",
        "rho": "Spearman correlation using average ranks. Blank for constant or insufficient pairs.",
        "alerts": "Review triggers only, including outer fences and asymmetry. Never trim tails.",
        "hippo_l_mm3": "Left-Hippocampus Volume_mm3 in aseg.stats, ID 17.",
        "hippo_r_mm3": "Right-Hippocampus Volume_mm3 in aseg.stats, ID 53.",
        "entorhinal_l_mm3": "Left standard aparc entorhinal GrayVol.",
        "entorhinal_r_mm3": "Right standard aparc entorhinal GrayVol.",
        "etiv_mm3": "EstimatedTotalIntraCranialVol, eTIV from aseg.stats. Separate head size estimate.",
    }
    for k in ANAT[2], ANAT[5]:
        definitions[k] = "Left plus right from one reconstruction and atlas, both required."
    for k in WMH:
        definitions[k] = "Separate native volume for " + k[:-4] + ". Empty unless technically verified."
    for file, (rows, keys) in tables.items():
        cols = set(keys) | {k for r in rows for k in r if not k.startswith("_")}
        for col in sorted(cols):
            unit = next((u for u in ("mm3", "mm2", "mm", "vox", "years") if col.endswith("_" + u)), "")
            if file == "agreement.tsv" and col.endswith(("median", "q1", "q3", "iqr", "difference")):
                unit = "mm3"
            if file == "coverage.tsv" and col in ("median", "q1", "q3", "iqr"):
                unit = "mm3"
            desc = definitions.get(col)
            if not desc:
                if col.startswith("first_"):
                    desc = "Exclusive count at " + col[6:].replace("_", " ")
                elif col.startswith("same_visit_"):
                    desc = "Both bilateral volumes, eTIV and this WMH variant at this visit."
                elif col.endswith("_id"):
                    desc = "Link to estimate_id in the audit tables."
                elif col.endswith("_reason"):
                    desc = "Reason codes for missing or held value."
                else:
                    desc = col.replace("_", " ") + " in " + file
            yield dict(
                file=file,
                field=col,
                units=unit,
                definition=desc,
                missing="empty = unknown, inapplicable or withheld",
            )


def independent_checks(st):
    """Every readable source gets a second read, summarized by pipeline and version."""
    groups = {}
    for r in [*st.anatomy, *st.lesions]:
        if not r.get("path"):
            continue
        k = r.get("variant", "FreeSurfer"), r.get("version") or "unknown"
        group = groups.setdefault(
            k,
            dict(pipeline=k[0], version=k[1], records=0, second_read=0, exceptions=0, repeat_or_flagged=0),
        )
        group["records"] += 1
        if "variant" in r:
            checked = r.get("independent_vox") is not None and r["independent_vox"] == r["recomputed_vox"]
        else:
            fields = [f for f in ANAT if "_bilat_" not in f and r.get(f) is not None]
            checked = bool(fields) and all(f in r["independent_checked"].split("|") for f in fields)
        group["second_read"] += int(checked)
        group["exceptions"] += int(not checked)
        group["repeat_or_flagged"] += int(
            bool(
                r["alerts"]
                or r["flags"]
                or any(a.get("repeat_count", 1) > 1 or a.get("strata_changed") for a in r["_sources"])
            )
        )
    return list(groups.values())


def totals(st, visits):
    data = []
    for k in ENDPOINTS:
        pool = [v for v in visits if v.get(k) is not None]
        data.append((k, len({v["subject"] for v in pool}), len(pool)))
    for k in WMH:
        pool = [v for v in visits if v.get("same_visit_" + k)]
        data.append(("complete_" + k, len({v["subject"] for v in pool}), len(pool)))
    return data


def summaries(st, visits, status, agreements, workload, exit_code):
    totals_table = totals(st, visits)
    people = len(st.people)
    observed = sum(r["observed"] for r in visits)
    missing = ", ".join(sorted(st.unknown)) or "none detected"
    md = [
        "# RF1 structural measurements",
        "",
        "Traceable technical candidates before visual QC. Complete means both bilateral volumes, eTIV and the specified WMH measure at the same visit.",
        "",
        "| Measure | Unique people | Visits |",
        "|---|---:|---:|",
    ]
    md.extend(f"| {k} | {n} | {m} |" for k, n, m in totals_table)
    md += [
        "",
        f"Union inventory includes {people} people, {observed} observed person-visits, {len(visits)} unique visit keys, "
        f"{len(st.acq)} structural acquisitions and {len(st.anatomy)} distinct reconstruction directories. "
        f"Of these, {len({r['source_set'] for r in st.anatomy if r['source_set']})} have distinct established T1 source sets. "
        "Shared inputs and repeated visits are dependent. Directory counts do not imply independent measurements.",
        "",
        f"Unconfirmed access or policy checks include {missing}. Counts refer only to accessible files. "
        "When a component is missing its underlying denominator and coverage are unknown. "
        f"{sum(bool(v.get('policy_hold')) for v in visits)} visit keys are withheld by source policy.",
        "",
        "## Work completed",
        "",
        "Inventory, read-only technical checks and private QC preparation. No human ratings or eligibility decisions were inferred. "
        "See independent_checks.tsv for second reads and exceptions by pipeline and build. "
        f"The installed FSL threshold check returned {st.manifest['fsl_boundary']}. "
        "Coverage and exclusive first failures are in coverage.tsv. See missingness.tsv for shared failures and "
        "figures/distributions.png for traceable values. Alternative sources remain separate.",
        "",
        "### Paired FLAIR measurements in mm³",
        "",
        "Differences are B minus A. Each pair uses the identical source acquisition. No ratios at zero.",
        "",
        "| A | B | Eligible A / B | Pairs | Median difference | Median absolute difference | Rank correlation |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]

    def fmt(v):
        return f"{v:.3f}" if v is not None else "—"

    for r in agreements:
        if r["scope"] == "all":
            md.append(
                f"| {r['a']} | {r['b']} | {r['eligible_a']} / {r['eligible_b']} | {r['paired']} | "
                f"{fmt(r.get('b_minus_a_median'))} | {fmt(r.get('median_absolute_difference'))} | {fmt(r['rho'])} |"
            )
    md += [
        "",
        "See agreement.tsv for paired medians, IQRs, zeros, session and supported age strata, and difference versus mean ranks. "
        "Inspect the difference plots for burden-dependent effects. Undefined correlations are blank. "
        "Repeated visits, shared errors and age range can inflate apparent agreement. "
        "Age strata use only supported scan ages. The older stratum uses the configured descriptive threshold or the "
        "upper third of available FLAIR ages, without age exclusions. "
        "Historical table matches in historical_checks.tsv describe unverified summaries only. "
        "Alternative session checks in map_checks.tsv cannot establish map identity.",
        "",
        "## Recovery and decisions",
        "",
        f"- {len(st.problems)} audit entries. Check unresolved links, stale outputs, conflicting builds, mixed inputs, "
        "unavailable LUTs and maps in discrepancies.tsv. Recover original commands, logs, inputs, transforms and version records before use.",
        f"- {workload['sampled_flair']} sampled scans, {workload['targeted']} targeted records, {workload['panels']} panels requested, "
        f"{workload['manual']} needing manual viewing and {workload['score_rows']} score rows. See review/CHECKLIST.md.",
        "- Check DeepWMH first, then blinded TrUE-Net variants, including masking losses. Confirm native volume, provenance, visual plausibility, protocols and coverage. "
        "Resolve discordance with blinded experts or a small independent manual reference exercise. No winner selected.",
        "- The PI must freeze one method and version before handoff, leaving gaps missing. Establish identity and timing separately under authorization. "
        "Review all proposed scans. Overlap, accuracy, disease stage, atrophy rates and associations with everyday function remain unknown.",
        "",
        f"Run exit code {exit_code}.",
    ]
    (st.out / "report.md").write_text("\n".join(md) + "\n")

    # Deliberate allowlist. No log ingestion, per-visit cells, dynamic labels, or file paths.
    def safe(n):
        return str(n) if n >= 10 else "suppressed"

    lines = [
        "RF1 structural audit | technical candidates only",
        "Small counts including zero are suppressed. No visual passes assigned.",
        "Distinct people in accessible inventory = " + safe(people),
        "Observed visits = " + safe(observed),
        "Unique people with traceable measurements",
    ]
    lines.extend(
        f"{k} = {safe(n)}"
        for k, n, _ in totals_table
        if k in (*ANAT[2::3], "etiv_mm3", *WMH) or k.startswith("complete_")
    )
    lines.extend(
        [
            "Complete requires both bilateral measures, eTIV and the named WMH candidate at one visit.",
            "Access checks incomplete." if st.unknown else "Recognized source layouts accessible.",
            "Review gaps and provenance privately." if exit_code else "Technical extraction complete.",
            "Global method unselected. Overlap and validity unknown.",
        ]
    )
    (st.out / "paste_back.txt").write_text("\n".join(lines) + "\n")


def report(st, *, prepare_github=False):
    acquisitions = export_inventory(st)
    visits, status, audit = project(st)
    counts = coverage(status)
    agreement, plots = agreements(st, visits)
    figures(st.out / "figures", plots, status)
    workload = review(st, visits, status)
    st.manifest.update(workload=workload, unknown=sorted(st.unknown))
    tables = {
        "acquisitions.tsv": (
            acquisitions,
            ["subject", "session", "status", "acquisition_id", "modality", "path"],
        ),
        "sources.tsv": (st.links, ["estimate_id", "role", "path", "acquisition_id", "status"]),
        "anatomy.tsv": (
            st.anatomy,
            ["estimate_id", "subject", "session", "classification", "version", *ANAT],
        ),
        "wmh_candidates.tsv": (
            st.lesions,
            [
                "estimate_id",
                "subject",
                "session",
                "variant",
                "acquisition_id",
                "version",
                "reported_vox",
                "reported_mm3",
                "recomputed_vox",
                "recomputed_mm3",
                "candidate_mm3",
            ],
        ),
        "visit_candidates.csv": (
            visits,
            ["subject", "session", "observed", "expected", *ENDPOINTS, "wmh_global_mm3"],
        ),
        "qc.tsv": (audit, ["estimate_id", "subject", "session", "measure", "source_verified", "visual_qc"]),
        "visit_qc.tsv": (status, ["subject", "session", "measure", "first_failure"]),
        "independent_checks.tsv": (
            independent_checks(st),
            ["pipeline", "version", "records", "second_read", "exceptions"],
        ),
        "coverage.tsv": (counts, ["scope", "stratum", "measure", "people", "visits"]),
        "agreement.tsv": (agreement, ["scope", "a", "b", "paired"]),
        "missingness.tsv": (patterns(visits, status), ["group", "stratum", "missing", "visits"]),
        "map_checks.tsv": (
            st.map_checks,
            ["estimate_id", "proposed_session", "identity", "count_match", "mm3_match"],
        ),
        "historical_checks.tsv": (st.raw_checks, ["session", "sha256", "variant", "comparison"]),
        "discrepancies.tsv": (st.problems, ["target", "reason", "detail"]),
    }
    for file, (rows, headers) in tables.items():
        write_table(st.out / file, rows, headers)
    write_table(st.out / "dictionary.tsv", list(dictionary(tables)))
    partial = bool(
        st.unknown
        or not visits
        or not status
        or workload["manual"]
        or any(not r["source_verified"] for r in status)
        or any(r["flags"] for r in st.lesions + st.anatomy)
    )
    if prepare_github:
        from .release import prepare

        try:
            prepare(st, visits, status)
        except (OSError, ValueError) as exc:
            # Retain the complete private audit even if release is unavailable.
            logging.exception("Public preview unavailable")
            st.manifest["preview_error"] = str(exc)
            partial = True
    code = 3 if partial else 0
    summaries(st, visits, status, agreement, workload, code)
    return code
