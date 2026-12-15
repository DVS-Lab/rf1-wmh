"""Descriptive statistics only. Undefined summaries stay empty."""

from collections import defaultdict
from statistics import median

import numpy as np
from .core import TRUE, number, join, label


def ranks(values):
    places = defaultdict(list)
    for i, x in enumerate(sorted(values), 1):
        places[x].append(i)
    return [sum(places[x]) / len(places[x]) for x in values]


def spearman(x, y):
    if len(set(x)) < 2 or len(set(y)) < 2:
        return None
    return float(np.corrcoef(ranks(x), ranks(y))[0, 1])


def describe(values, prefix=""):
    if not values:
        return {prefix + "n": 0}
    q1, mid, q3 = np.percentile(values, [25, 50, 75])
    return {
        prefix + k: v
        for k, v in dict(
            n=len(values), median=mid, q1=q1, q3=q3, iqr=q3 - q1, zeros=values.count(0)
        ).items()
    }


def historical(st, path, ses, rows):
    """Reproduce published table checks before any QC, using complete distinct rows."""
    grouped = defaultdict(list)
    for row in rows:
        try:
            grouped[label(row["subject"])].append([number(row.get(k + "_mm3")) for k in TRUE])
        except ValueError:
            continue
    complete = [v[0] for v in grouped.values() if len(v) == 1 and None not in v[0]]
    base = dict(
        path=str(path),
        session=ses,
        sha256=st.files.get(str(path), {}).get("sha256"),
        distinct=len(grouped),
        rows=len(rows),
        complete=len(complete),
    )
    ref = {"ses-01": (303, 301), "ses-02": (20, 19)}.get(ses)
    for i, variant in enumerate(("unmasked", "wm")):
        rec = dict(base, variant=variant)
        if complete:
            x = [r[i] for r in complete]
            y = [r[i + 2] for r in complete]
            rec.update(
                mwsc_median=median(x),
                ukbb_median=median(y),
                rho=spearman(x, y),
                ukbb_greater=sum(a < b for a, b in zip(x, y)),
                ratio_of_medians=median(y) / median(x) if median(x) else None,
            )
        diff = []
        if ref and path.parent.name == "truenet-evaluate":
            expected = dict(distinct=ref[0], complete=ref[1], rows=ref[0])
            if ses == "ses-01":
                expected.update(
                    mwsc_median=[203.83, 199.40][i],
                    ukbb_median=[1883.24, 1424.62][i],
                    rho=[0.866, 0.915][i],
                    ukbb_greater=300,
                )
            for k, v in expected.items():
                if rec.get(k) is None or round(rec[k], 3 if k == "rho" else 2) != v:
                    diff.append(k)
            rec["comparison"] = join(diff) or "matches_rounded_reference"
            if diff:
                st.issue("historical_difference", path, join(diff))
        st.raw_checks.append(rec)
