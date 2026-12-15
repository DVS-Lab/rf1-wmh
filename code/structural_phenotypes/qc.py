"""Visit projections and explicit measure-level accounting, without cross-visit fills."""

from __future__ import annotations
from collections import Counter, defaultdict

import numpy as np
from .core import ANAT, ENDPOINTS, HIP, WMH, join, number
from .metrics import describe, spearman

PAIRS = [(WMH[0], k) for k in WMH[1:]] + [
    (WMH[1], WMH[2]),
    (WMH[3], WMH[4]),
    (WMH[1], WMH[3]),
    (WMH[2], WMH[4]),
]
STAGES = (
    "acquisition_available",
    "processed",
    "numeric",
    "source_verified",
    "reviewed",
    "passed",
    "pending",
)
FAILURES = (
    "unknown_access",
    "missing_acquisition",
    "no_processed_output",
    "no_numeric",
    "unresolved",
    "competing",
    "pending_review",
    "passed",
)


def meta(sources):
    ages = set(a.get("age_years") for a in sources)
    age = next(iter(ages)) if len(ages) == 1 else None
    return dict(
        protocol=join(a.get("protocol") for a in sources) or "unknown",
        scanner=join(a.get("scanner") for a in sources) or "unknown",
        resolution=join(a.get("zooms_mm") for a in sources) or "unknown",
        age_years=age,
        age_band=f"{int(age//10)*10}s" if age is not None else "unknown",
    )


def qc_fields():
    return dict(
        visual_qc="unreviewed",
        reason="",
        reviewer="",
        review_date="",
        eligibility="pending",
        reviewed=False,
        passed=False,
        pending=True,
    )


def index(st):
    by = defaultdict(list)
    audit = []
    for r in [*st.anatomy, *st.lesions]:
        person = r["subject"]
        if person in st.blocked:
            r["_flags"].append("id_collision")
            if "candidate_mm3" in r:
                r["candidate_mm3"] = None
        r.update(meta(r["_sources"]))
        r["flags"] = join(r["_flags"])
        r["alerts"] = join(r["_alerts"])
        if r["flags"]:
            st.issue(r["flags"], r["estimate_id"])
        lesion = "variant" in r
        for k in [r["variant"] + "_mm3"] if lesion else ANAT:
            errors = r["_flags"] + list(r.get("_errors", {}).get(k, []))
            val = r.get("recomputed_mm3") if lesion else r.get(k)
            numeric = val is not None or (lesion and number(r.get("reported_mm3")) is not None)
            valid = not errors and val is not None and bool(r["session"]) and bool(r["_sources"])
            if lesion:
                processed = bool(r.get("path")) and "failed_or_stale" not in errors
            else:
                fields = (
                    ("aseg.stats_present",)
                    if not k.startswith("entorhinal")
                    else (
                        ("lh.aparc.stats_present", "rh.aparc.stats_present")
                        if "_bilat_" in k
                        else (k.split("_")[1] + "h.aparc.stats_present",)
                    )
                )
                processed = all(r.get(name) for name in fields) and r["processing_status"] == "complete"
            item = dict(
                subject=person,
                session=r["session"],
                estimate_id=r["estimate_id"],
                measure=k,
                acquisition_available=bool(r["_sources"]),
                processed=processed,
                processing_status=r["processing_status"],
                numeric=numeric,
                source_verified=valid,
                technical_reason=join(errors),
                alerts=r["alerts"],
                value=val,
                version=r["version"],
                _record=r,
                **qc_fields(),
            )
            if not valid:
                item.update(eligibility="technical_hold", pending=False)
            audit.append(item)
            if r["session"] and k in ENDPOINTS:
                by[person, r["session"], k].append(item)
    return by, audit


def recovery_notes(st):
    """Diagnostic leads only. Never add a source or change a measurement here."""
    notes = defaultdict(set)
    for a in st.acq.values():
        if "qform_sform_conflict" in a["flags"].split("|"):
            is_t1 = a["modality"] == "T1w"
            for measure in ANAT if is_t1 else WMH:
                notes[a["subject"], a["session"], measure].add(
                    "t1w_qform_sform_conflict" if is_t1 else "flair_qform_sform_conflict"
                )

    # One map may have several comparisons. Resolve neither identity nor
    # provenance by its count, even if the grid also agrees at only one visit.
    maps = {r["estimate_id"]: r for r in st.lesions if r.get("path") and not r["session"]}
    matched = defaultdict(set)
    for check in st.map_checks:
        r = maps.get(check["estimate_id"])
        if not r or not r.get("resolved") or not (check["count_match"] and check["mm3_match"]):
            continue
        key = (r["subject"], check["proposed_session"], r["variant"] + "_mm3")
        if not check["matching_grids"]:
            notes[key].add("map_numbers_only")
            continue
        notes[key].add(
            "map_match_same_collection" if check["same_collection"] else "map_match_other_collection"
        )
        matched[r["resolved"]].add(key)
    for keys in matched.values():
        if len({k[1] for k in keys}) > 1:
            for key in keys:
                notes[key].add("map_matches_multiple_visits")

    # A match describes one imported volume. Other inputs or reconstructions
    # could exist, so this remains separate from the actual input ledger.
    fs = {r["estimate_id"]: r for r in st.anatomy}
    for link in st.links:
        if link["role"] != "orig_comparison" or link["estimate_id"] not in fs:
            continue
        row = fs[link["estimate_id"]]
        for k in ANAT:
            key = row["subject"], link["source_session"], k
            notes[key].add("fs_orig_compared")
            if link["status"] == "equal":
                notes[key].add("fs_orig_exact_match")
            if k in HIP and not row["lut_verified"]:
                notes[key].add("lut_unverified")
    return notes


def project(st):
    by, audit = index(st)
    notes = recovery_notes(st)
    visits = []
    statuses = []
    unresolved = defaultdict(set)
    for q in audit:
        if not q["session"]:
            unresolved[q["subject"], q["measure"]].add("unresolved_derivative_visit")
    for (sub, ses), evidence in sorted(st.visits.items()):
        v = dict(
            subject=sub,
            session=ses,
            observed="bids_session" in evidence,
            expected=any("manifest" in k for k in evidence),
            evidence=join(evidence),
            wmh_global_mm3=None,
            wmh_global_reason="PI_selection_pending",
            _chosen={},
            _reasons={},
        )
        if sub in st.excluded:
            v["policy_hold"] = True
            visits.append(v)
            continue
        for k in ENDPOINTS:
            modality = "T1w" if k in ANAT else "FLAIR"
            sources = st.by_visit.get((sub, ses, modality), [])
            rows = by[sub, ses, k]
            good = [q for q in rows if q["source_verified"]]
            chosen = good[0]["_record"] if len(good) == 1 else None
            if len(good) > 1:
                for q in good:
                    q.update(eligibility="competing", pending=False)
                st.issue("competing_estimates", sub + "_" + ses, join(q["estimate_id"] for q in good))
            if chosen:
                v["_chosen"][k] = chosen
                v[k] = chosen.get("candidate_mm3") if k in WMH else chosen[k]
                v[k + "_id"] = chosen["estimate_id"]
                v[k + "_version"] = chosen["version"]
                v[k + "_sources"] = chosen.get("source_ids") or chosen.get("acquisition_id")
            else:
                v[k] = None
            processed = any(q["processed"] for q in rows)
            numeric = any(q["numeric"] for q in rows)
            component = "freesurfer" if k in ANAT else "deepwmh" if k == WMH[0] else "truenet"
            if not sources:
                failure = "unknown_access" if "bids" in st.unknown else "missing_acquisition"
            elif not processed and component in st.unknown:
                failure = "unknown_access"
            elif not processed:
                failure = "no_processed_output"
            elif not numeric:
                failure = "no_numeric"
            elif not good:
                failure = "unresolved"
            elif len(good) > 1:
                failure = "competing"
            else:
                failure = "pending_review"
            details = (
                join([failure, *unresolved[sub, k], *[q["technical_reason"] for q in rows]])
                if not chosen
                else ""
            )
            v[k + "_reason"] = details
            v["_reasons"][k] = failure
            candidates = [chosen] if chosen else [q["_record"] for q in rows]
            evidence_flags = notes[sub, ses, k]
            if k in WMH[1:] and sub in st.aux.get(ses, set()):
                evidence_flags.add("possible_cross_visit_t1")
            status = dict(
                subject=sub,
                session=ses,
                measure=k,
                observed=v["observed"],
                acquisition_available=bool(sources),
                processed=processed,
                numeric=numeric,
                source_verified=bool(chosen),
                first_failure=failure,
                estimate_ids=join(q["estimate_id"] for q in rows),
                version=join(r["version"] for r in candidates) or "unknown",
                value=v[k],
                technical_reason=details,
                recovery_evidence=join(evidence_flags),
                **qc_fields(),
                **meta(chosen["_sources"] if chosen else sources),
            )
            status.update(pending=bool(chosen), eligibility="pending" if chosen else "technical_hold")
            statuses.append(status)
        anatomy_ids = {v[k + "_id"] for k in ANAT if v.get(k + "_id")}
        if len(anatomy_ids) > 1:
            st.issue("multiple_reconstruction_sources", sub + "_" + ses, join(anatomy_ids))
            v["anatomy_source_warning"] = "multiple_reconstructions"
        for var in WMH:
            v["same_visit_" + var] = all(v[k] is not None for k in (ANAT[2], ANAT[5], ANAT[6], var))
        visits.append(v)
    return visits, statuses, audit


def coverage(status, *, overall_only=False):
    groups = defaultdict(list)
    for s in status:
        groups["all", "all", s["measure"]].append(s)
        if overall_only:
            continue
        for k in ("session", "protocol", "scanner", "resolution", "version", "age_band", "observed"):
            groups[k, str(s[k]), s["measure"]].append(s)
        groups[
            "session_protocol_version",
            join([s["session"], s["protocol"], s["version"], s["resolution"]]),
            s["measure"],
        ].append(s)
    output = []
    for (scope, stratum, k), rows in sorted(groups.items()):
        values = [r["value"] for r in rows if r["source_verified"]]
        first = Counter(r["first_failure"] for r in rows)
        assert sum(first[f] for f in FAILURES) == len(rows)
        result = dict(
            scope=scope,
            stratum=stratum,
            measure=k,
            people=len({r["subject"] for r in rows}),
            visits=len(rows),
            traceable_people=len({r["subject"] for r in rows if r["source_verified"]}),
            **{stage: sum(r[stage] for r in rows) for stage in STAGES},
            **{"first_" + f: first[f] for f in FAILURES},
            **describe(values),
        )
        output.append(result)
        if scope == "session_protocol_version" and len(values) >= 4:
            for r in rows:
                if r["source_verified"] and (
                    r["value"] < result["q1"] - 3 * result["iqr"]
                    or r["value"] > result["q3"] + 3 * result["iqr"]
                ):
                    r["outlier_flag"] = "outer_fence_review"
    return output


def patterns(visits, status):
    out = []
    for group in ("session", "protocol", "version", "age_band"):
        counts = Counter()
        keys = defaultdict(list)
        for r in status:
            keys[r["subject"], r["session"], r[group]].append(r)
        for (_, __, stratum), rs in keys.items():
            counts[stratum, join(r["measure"] for r in rs if not r["source_verified"]) or "none"] += 1
        for (stratum, missing), n in sorted(counts.items()):
            out.append(dict(group=group, stratum=stratum, missing=missing, visits=n))
    return out


def agreements(st, visits, *, overall_only=False):
    """Form only exact matched acquisitions. No ratios or inferential tests."""
    ages = [
        a["age_years"] for a in st.acq.values() if a["modality"] == "FLAIR" and a["age_years"] is not None
    ]
    older = st.cfg["older_from"]
    if older is None and ages:
        older = float(np.quantile(ages, 2 / 3))
    if not overall_only:
        st.manifest["older_descriptive_from"] = older
    results = []
    plots = []
    sessions = sorted({v["session"] for v in visits})
    for a, b in PAIRS:
        pairs = []
        for v in visits:
            x, y = v["_chosen"].get(a), v["_chosen"].get(b)
            if x and y:
                if x["acquisition_id"] != y["acquisition_id"]:
                    if not overall_only:
                        st.issue("different_flair", x["estimate_id"], y["estimate_id"])
                    continue
                if a.split("_")[0] == b.split("_")[0] and x["version"] != y["version"]:
                    if not overall_only:
                        st.issue("mask_version_mismatch", x["estimate_id"], y["estimate_id"])
                    continue
                pairs.append(v)
        scopes = [("all", visits)] + [(s, [v for v in visits if v["session"] == s]) for s in sessions]
        if overall_only:
            scopes = [("all", visits)]
        elif older is not None:
            scopes += [
                (
                    "older_" + s,
                    [
                        v
                        for v in rows
                        if any(
                            r and r["age_years"] is not None and r["age_years"] >= older
                            for r in (v["_chosen"].get(a), v["_chosen"].get(b))
                        )
                    ],
                )
                for s, rows in scopes
            ]
        for scope, group in scopes:
            keys = {(r["subject"], r["session"]) for r in group}
            matched = [v for v in pairs if (v["subject"], v["session"]) in keys]
            x = [v[a] for v in matched]
            y = [v[b] for v in matched]
            diff = [j - i for i, j in zip(x, y)]
            means = [(i + j) / 2 for i, j in zip(x, y)]
            rec = dict(
                scope=scope,
                a=a,
                b=b,
                eligible_a=sum(a in v["_chosen"] for v in group),
                eligible_b=sum(b in v["_chosen"] for v in group),
                paired=len(matched),
                paired_people=len({v["subject"] for v in matched}),
                rho=spearman(x, y),
                rho_difference_mean=spearman(diff, means),
                **describe(x, "a_"),
                **describe(y, "b_"),
                **describe(diff, "b_minus_a_"),
            )
            if matched:
                rec["median_absolute_difference"] = float(np.median(np.abs(diff)))
                plots.append((scope, a, b, means, diff))
                if scope == "all" and not overall_only:
                    for i in np.flatnonzero(np.abs(diff) == max(np.abs(diff))):
                        if diff[i]:
                            matched[i].setdefault("_alerts", set()).add("largest_discrepancy")
            results.append(rec)
    return results, plots
