"""Private, reproducible sampling, paired images and blank human review forms."""

from __future__ import annotations

from collections import defaultdict, Counter
from pathlib import Path
from random import Random
import shlex
import string

import nibabel as nib
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.collections import LineCollection

from .core import ANAT, WMH, uid, join, write_table
from .images import load, same_grid


def sample(st, visits, status):
    rng = Random(st.cfg["seed"])
    groups = defaultdict(list)
    target = defaultdict(set)
    for v in visits:
        seen = set()
        for k in WMH:
            r = v["_chosen"].get(k)
            if r and r["acquisition_id"] not in seen:
                groups[k, r["version"]].append((v[k], r))
                seen.add(r["acquisition_id"])
        for reason in v.get("_alerts", []):
            for r in v["_chosen"].values():
                target[r["estimate_id"]].add(reason)
    for s in status:
        if s.get("outlier_flag"):
            for key in s["estimate_ids"].split("|"):
                if key:
                    target[key].add("outer_fence")
    for r in st.anatomy + st.lesions:
        flags = set(r["_flags"]) | set(r["_alerts"])
        critical = {
            f
            for f in flags
            if f.startswith("asymmetry_")
            or f
            in (
                "empty_mask",
                "mixed_inputs",
                "possible_visit_collision",
                "reused_map_across_visits",
                "count_mismatch",
                "volume_mismatch",
                "possible_cross_visit_t1",
                "competing_evidence",
                "image_check_failed",
                "incomplete_source_set",
                "subject_collision",
                "unresolved_t1",
                "competing_maps",
            )
        }
        if r.get("stats_flags") or r.get("classification") in ("unresolved", "multi_visit_composite"):
            critical.add("anatomy_check")
        if critical:
            target[r["estimate_id"]].update(critical)
    pools = defaultdict(list)
    for group, items in sorted(groups.items()):
        rng.shuffle(items)
        for i, (_, r) in enumerate(sorted(items, key=lambda x: x[0])):
            pools[("low", "middle", "high")[min(2, 3 * i // len(items))]].append(r)
    counts = Counter()
    chosen = {}
    cutoff = st.manifest["older_descriptive_from"]
    while any(pools.values()) and len(chosen) < st.cfg["sample_size"]:
        for band in ("low", "middle", "high"):
            if not pools[band] or len(chosen) >= st.cfg["sample_size"]:
                continue
            # Minimize protocol imbalance, then weight older scans 3:1 within each pool.
            minimum = min(counts[r["protocol"]] for r in pools[band])
            options = [r for r in pools[band] if counts[r["protocol"]] == minimum]
            weights = [
                3 if cutoff is not None and r["age_years"] is not None and r["age_years"] >= cutoff else 1
                for r in options
            ]
            pick = rng.choices(options, weights=weights, k=1)[0]
            pools[band].remove(pick)
            counts[pick["protocol"]] += 1
            chosen[pick["acquisition_id"]] = band
    return chosen, target


def save(fig, path):
    try:
        fig.savefig(path, dpi=115, facecolor=fig.get_facecolor(), bbox_inches="tight")
    finally:
        plt.close(fig)


def panel(ax, sl, aspect, caption, limits):
    ax.imshow(
        sl.T,
        cmap="gray",
        origin="lower",
        vmin=limits[0],
        vmax=limits[1],
        interpolation="nearest",
        aspect=aspect,
    )
    ax.set_title(caption, fontsize=10, color="white", pad=3)
    ax.set_axis_off()
    for x, txt in ((0.04, "L"), (0.96, "R")):
        ax.text(
            x,
            0.06,
            txt,
            transform=ax.transAxes,
            ha="center",
            color="white",
            fontsize=8,
            bbox=dict(facecolor="black", edgecolor="none", pad=1),
        )


def contour(ax, mask, color):
    if mask.any() and not mask.all():
        ax.contour(mask.T, levels=[0.5], colors=[color], linewidths=0.85)


def contrast(a):
    vals = a[::2, ::2, ::2]
    return np.percentile(vals, [1, 99.8])


def lesion_overlay(row, path, code):
    if not row.get("overlay_source"):
        raise ValueError("No confirmed corresponding grid. Inspect separately.")
    original = load(row["overlay_source"])
    lesion = load(row["path"])
    same_grid(original, lesion)
    img = nib.as_closest_canonical(original)
    a = np.asanyarray(img.dataobj)
    b = np.asanyarray(nib.as_closest_canonical(lesion).dataobj) > 0.5
    if not np.isfinite(a).all():
        raise ValueError("Invalid intensity")
    totals = b.sum((0, 1))
    nz = np.flatnonzero(totals)
    free = np.flatnonzero(totals == 0)
    indices = list(np.rint(np.linspace(0.2, 0.8, 4) * (len(totals) - 1)).astype(int))
    indices.append(int(nz[totals[nz].argmax()]) if len(nz) else len(totals) // 2)
    indices.append(int(free[np.argmin(abs(free - len(totals) * 0.5))]) if len(free) else len(totals) // 3)
    limits = contrast(a)
    z = img.header.get_zooms()
    fig, axes = plt.subplots(3, 4, figsize=(12, 9), facecolor="#111820", layout="constrained")
    fig.suptitle(f"{code}    /    Axial FLAIR    •    Original and contour", color="white", fontsize=14)
    for i, k in enumerate(indices):
        u, v = axes[i // 2, 2 * (i % 2) : 2 * (i % 2) + 2]
        panel(u, a[:, :, k], z[1] / z[0], f"Original   z {k}", limits)
        panel(v, a[:, :, k], z[1] / z[0], "Contour" if totals[k] else "No label", limits)
        contour(v, b[:, :, k], "#00ffce")
    save(fig, path)


def surface_segments(surface, transform, y):
    """Intersect white/pial triangles with the coronal voxel-center plane."""
    vertices, faces = surface
    xyz = nib.affines.apply_affine(transform, vertices)
    side = xyz[:, 1] >= y
    crossing = side[faces]
    tri = xyz[faces[crossing.any(1) & ~crossing.all(1)]]
    nxt = np.roll(tri, 1, axis=1)
    i, j = np.where((tri[:, :, 1] >= y) != (nxt[:, :, 1] >= y))
    a, b = tri[i, j], nxt[i, j]
    points = a + (b - a) * ((y - a[:, 1]) / (b[:, 1] - a[:, 1]))[:, None]
    return points[:, [0, 2]].reshape(-1, 2, 2)


def anatomy_overlay(row, path, code):
    folder = Path(row["path"])
    t1 = nib.load(folder / "mri/T1.mgz")
    aseg = nib.load(folder / "mri/aseg.mgz")
    parcel = nib.load(folder / "mri/aparc+aseg.mgz")
    same_grid(t1, aseg)
    same_grid(t1, parcel)
    ras = nib.as_closest_canonical(t1)
    a = np.asanyarray(ras.dataobj)
    h = np.asanyarray(nib.as_closest_canonical(aseg).dataobj)
    e = np.asanyarray(nib.as_closest_canonical(parcel).dataobj)
    if not all(np.isfinite(x).all() for x in (a, h, e)) or not row["lut_verified"]:
        raise ValueError("Check labels, lookup table and geometry before overlay.")
    lut = Path(row["lut"]).read_text(errors="replace")
    if not all(f"{n} ctx-{s}h-entorhinal" in " ".join(lut.split()) for n, s in ((1006, "l"), (2006, "r"))):
        raise ValueError("Cortical LUT not confirmed")
    hip = (h == 17) | (h == 53)
    ent = (e == 1006) | (e == 2006)
    slices = np.flatnonzero(hip.any((0, 2)))
    extra = np.flatnonzero(ent.any((0, 2)))
    if not len(slices) or not len(extra):
        raise ValueError("Missing hippocampal or entorhinal labels")
    ys = [int(np.quantile(slices, q)) for q in (0.85, 0.5, 0.15)] + [int(np.median(extra))]
    transform = np.linalg.inv(ras.affine) @ t1.affine @ np.linalg.inv(t1.header.get_vox2ras_tkr())
    surfaces = [
        (nib.freesurfer.read_geometry(folder / "surf" / (hemi + "." + name)), color)
        for name, color in [("white", "#fff39c"), ("pial", "#ee81ff")]
        for hemi in ("lh", "rh")
    ]
    fig, axes = plt.subplots(2, 4, figsize=(14, 7.5), layout="constrained", facecolor="#111820")
    fig.suptitle(
        f"{code}    /    Coronal T1    •    Hippocampus in cyan, entorhinal in orange, white in yellow, pial in pink",
        fontsize=13,
        color="white",
    )
    limits = contrast(a)
    z = ras.header.get_zooms()
    for i, y in enumerate(ys):
        ax = axes[1, i]
        panel(axes[0, i], a[:, y, :], z[2] / z[0], f"Original   y {y}", limits)
        panel(ax, a[:, y, :], z[2] / z[0], ["Anterior", "Middle", "Posterior", "Entorhinal"][i], limits)
        contour(ax, hip[:, y, :], "#00ffeb")
        contour(ax, ent[:, y, :], "#ff942c")
        ax.set_autoscale_on(False)
        for surface, color in surfaces:
            ax.add_collection(
                LineCollection(surface_segments(surface, transform, y), colors=color, linewidths=0.35)
            )
    save(fig, path)


def command(row):
    if "variant" in row:
        args = ["fsleyes"]
        if row.get("overlay_source"):
            args.append(row["overlay_source"])
        if row.get("path"):
            args.extend([row["path"], "-cm", "red-yellow", "-a", "55", "-dr", "0.500001", "1"])
        return shlex.join(args) if row.get("path") else "Recover native map and source first."
    root = Path(row["path"])
    base = next(
        (
            root / "mri" / name
            for name in ("T1.mgz", "orig.mgz", "norm.mgz")
            if (root / "mri" / name).is_file()
        ),
        None,
    )
    if not base:
        return (
            shlex.join(["freeview", "-v", *[a["path"] for a in row["_sources"]]])
            if row["_sources"]
            else "Recover T1 volume before review."
        )
    args = ["freeview", "-v", str(base)]
    for image in ("aseg.mgz", "aparc+aseg.mgz"):
        if (root / "mri" / image).is_file():
            args.append(str(root / "mri" / image) + ":colormap=lut:opacity=0.35")
    for hemi in ("lh", "rh"):
        for surf, color in (("white", "yellow"), ("pial", "red")):
            p = root / "surf" / (hemi + "." + surf)
            if p.is_file():
                if "-f" not in args:
                    args.append("-f")
                args.append(str(p) + ":edgecolor=" + color)
    return shlex.join(args)


def review(st, visits, status):
    dest = st.out / "review"
    dest.mkdir()
    chosen, target = sample(st, visits, status)
    queue, keyfile, scores = [], [], []
    rng = Random(st.cfg["seed"])
    groups = defaultdict(list)
    for r in st.lesions:
        group = r["acquisition_id"] or r["estimate_id"]
        if group in chosen or r["estimate_id"] in target:
            groups[group].append(r)
    for r in st.anatomy:
        if r["estimate_id"] in target or any(
            v["subject"] == r["subject"]
            and v["session"] == r["session"]
            and any(x.get("acquisition_id") in groups for x in v["_chosen"].values())
            for v in visits
        ):
            groups[r["estimate_id"]].append(r)
    # An anatomy-only host should still have a reproducible review sample.
    if not chosen:
        pool = [r for r in st.anatomy if not r["_flags"] and r["estimate_id"] not in groups]
        rng.shuffle(pool)
        for r in pool[: st.cfg["sample_size"]]:
            groups[r["estimate_id"]].append(r)
    for group, records in sorted(groups.items()):
        rng.shuffle(records)
        for index, r in enumerate(records):
            token = (
                uid(st.cfg["seed"], group)[:10]
                + "-"
                + (string.ascii_uppercase[index] if index < 26 else str(index))
            )
            png = dest / (token + ".png")
            rid = r["estimate_id"]
            lesion = "variant" in r
            result = "rendered"
            try:
                if lesion:
                    lesion_overlay(r, png, token)
                else:
                    anatomy_overlay(r, png, token)
            except Exception as exc:
                plt.close("all")
                result = "manual"
                st.issue("manual_review_required", rid, exc)
            reasons = join(target.get(rid, []))
            queue.append(
                dict(
                    code=token,
                    overlay=png.name if result == "rendered" else "",
                    type="FLAIR" if lesion else "T1",
                    action=result,
                )
            )
            keyfile.append(
                dict(
                    code=token,
                    estimate_id=rid,
                    subject=r["subject"],
                    session=r["session"],
                    method=r.get("variant", "FreeSurfer"),
                    band=chosen.get(group, ""),
                    selection="sample" if group in chosen else "targeted" if reasons else "companion",
                    targeted_reasons=reasons,
                    command=command(r),
                )
            )
            for measure in ["lesion_volume"] if lesion else ANAT:
                scores.append(
                    dict(
                        code=token,
                        measure=measure,
                        rating="",
                        reason="",
                        reviewer="",
                        review_date="",
                        second_reviewer="",
                        second_rating="",
                        resolution="",
                    )
                )
    write_table(dest / "queue.tsv", queue, ["code", "overlay", "type", "action"])
    write_table(dest / "private_key.tsv", keyfile, ["code", "estimate_id", "command"])
    write_table(
        dest / "scores.tsv", scores, ["code", "measure", "rating", "reason", "reviewer", "review_date"]
    )
    (dest / "CHECKLIST.md").write_text(
        """# Human review required

Keep the private key with a coordinator. Review coded panels first. Use the key's
local viewer commands for full volumes, missing panels and registration checks.
A command that shows only one file requires source recovery before joint review.
Do not superimpose mismatched grids. A montage cannot establish complete coverage.

- Inspect original FLAIR across slices, including lesion-free slices, deep white matter,
  ventricular margins, motion, CSF, extracerebral spill, misses and mask-related losses.
  Check all empty masks, mismatches, mixed T1 inputs and session collisions against logs.
- Inspect original T1, skull stripping, registration, hippocampal head/body/tail,
  white and pial boundaries and entorhinal labels. Compare high burden across modalities.
  Check eTIV separately against the header and Talairach registration. Confirm versions,
  LUT, auxiliary scans, reuse and every transform. Check independent reads in the audit.
- Enter accept, uncertain or fail with reason, reviewer and date per measure. Map these
  to pass, review and fail. Leave unreviewed rows blank. Send every uncertain rating
  to a second reviewer and document resolution. Never transfer a side's pass to a sum.
- The enriched sample cannot estimate a cohort error rate. Review all proposed handoff
  scans after authorized linkage. Do not treat this exercise as manual reference validation.
"""
    )
    return dict(
        sampled_flair=len(chosen),
        panels=len(queue),
        manual=sum(r["action"] == "manual" for r in queue),
        targeted=sum(bool(r["targeted_reasons"]) for r in keyfile),
        score_rows=len(scores),
    )
