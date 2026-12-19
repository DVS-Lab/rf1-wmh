"""Union of observed and expected records, independent of segmentation summaries."""

from __future__ import annotations

import gzip
import hashlib
import re
from pathlib import Path
from collections import defaultdict

from .core import label, entities, uid, number, join, sidecar, IMAGE_ERRORS
from .images import load, geometry


def source_exclusions(root):
    """Same authority and naming convention as upstream code/participants.py."""
    return {
        label(p.name[10:])
        for p in Path(root).iterdir()
        if re.fullmatch(r"Smith-SRA-[0-9]{5}", p.name) and p.is_dir()
    }


def governance(st):
    root = Path(st.cfg["exclusions_root"])
    try:
        st.excluded.update(source_exclusions(root))
        st.manifest["source_policy"] = "directories checked"
    except OSError as exc:
        st.issue("source_policy_unverified", root, exc)
        st.manifest["source_policy"] = "unknown; confirm before use"
        st.unknown.add("source_policy")


def participants(st):
    bids = st.bids
    people = bids / "participants.tsv"
    meta = st.json(bids / "participants.json")
    prov = meta.get("RF1BaselineDemographics", {})
    for path in (people, st.wmh / "derivatives/participants.tsv"):
        seen = {}
        rows = st.table(path, ["participant_id"])
        for r in rows:
            try:
                sub = label(r["participant_id"])
            except ValueError as exc:
                st.issue(exc, path)
                continue
            if sub in seen:
                collision = seen[sub] != r["participant_id"]
                st.issue("id_collision" if collision else "duplicate_participant", sub, path)
                if collision:
                    st.blocked.add(sub)
                st.age.pop((sub, "ses-01"), None)
                continue
            seen[sub] = r["participant_id"]
            st.add(sub, "", "participants" if path == people else "historical_participants")
            if (
                path == people
                and isinstance(prov, dict)
                and prov.get("reference_session") == "01"
                and prov.get("participants_sha256") == st.files[str(path)]["sha256"]
                and isinstance(meta.get("age"), dict)
                and meta["age"].get("Units") == "years"
                and isinstance(prov.get("sources"), dict)
                and sub in prov["sources"]
                and number(r.get("age")) is not None
            ):
                st.age[sub, "ses-01"] = number(r["age"])


def read_scan(st, path, sub, ses, modality):
    key = path.relative_to(st.bids).as_posix()
    e = entities(path.name)
    row = dict(
        acquisition_id=uid("bids", key),
        subject=sub,
        session=ses,
        modality=modality,
        path=str(path),
        raw_id=e.get("sub"),
        entities=join(f"{k}-{v}" for k, v in e.items()),
        acquisition=e.get("acq", ""),
        run=e.get("run", ""),
        reconstruction=e.get("rec", ""),
        status="observed",
        resolved="",
        flags="",
    )
    st.acq[key] = row
    st.by_visit[sub, ses, modality].append(row)
    st.add(sub, ses, "image")
    flags = []
    if (
        e.get("sub") != sub[4:]
        or e.get("ses", "") != ses[4:]
        or not ses
        or len(re.findall(r"(?:^|_)sub-", path.name)) != 1
        or path.name.count("_ses-") != 1
    ):
        flags.append("acquisition_identity")
    md = st.json(sidecar(path))
    if md.get("Subject") and md["Subject"] not in (sub, sub[4:]):
        flags.append("sidecar_subject_conflict")
    if md.get("Session") and md["Session"] not in (ses, ses[4:]):
        flags.append("sidecar_session_conflict")
    # Never mix anatomical IQMs across MRIQC versions. The original RF1
    # MRIQC tree used BOLD only. Keep all metrics private and review-only.
    quality = st.sra / "derivatives/mriqc-26.1.1" / sidecar(path).relative_to(st.bids)
    iqms = st.json(quality)
    row["mriqc_status"] = "missing"
    if iqms:
        row["mriqc_status"] = "check_version_modality_or_freshness"
        if (
            iqms.get("mriqc_version") == "26.1.1"
            and iqms.get("modality") == modality
            and path.is_file()
            and quality.stat().st_mtime_ns >= path.stat().st_mtime_ns
        ):
            row.update(mriqc_version="26.1.1", mriqc_status="unreviewed")
            row.update(
                {
                    k: iqms.get(k)
                    for k in (
                        "cnr",
                        "efc",
                        "fber",
                        "snr_total",
                        "cjv",
                        "qi_1",
                        "qi_2",
                        "inu_range",
                        "wm2max",
                        "fwhm_avg",
                    )
                }
            )
    row.update(
        protocol=str(md.get("ProtocolName") or md.get("SeriesDescription") or e.get("acq", "")),
        scanner=join(
            md.get(k)
            for k in (
                "Manufacturer",
                "ManufacturersModelName",
                "DeviceSerialNumber",
                "MagneticFieldStrength",
            )
        ),
        software=md.get("SoftwareVersions", ""),
        slice_spacing_mm=md.get("SpacingBetweenSlices"),
        slice_thickness_mm=md.get("SliceThickness"),
        quality=md.get("ImageQuality", ""),
        age_years=st.age.get((sub, ses)),
        age_source="baseline_scanner" if (sub, ses) in st.age else "",
    )
    if number(md.get("AgeAtScanYears")) is not None:
        row.update(age_years=number(md["AgeAtScanYears"]), age_source="image_AgeAtScanYears")
    if row["age_years"] is not None and not 0 <= row["age_years"] <= 120:
        row.update(age_years=None, age_source="invalid")
    if sub in st.excluded:
        flags.append("source_excluded")
    else:
        try:
            info = st.fingerprint(path, False)
            row.update(resolved=info["resolved"], bytes=info["bytes"])
            target = entities(Path(info["resolved"]).name)
            if target.get("sub", sub[4:]) != sub[4:] or target.get("ses", ses[4:]) != ses[4:]:
                flags.append("symlink_identity_conflict")
            img, values = load(path, True)
            row.update(geometry(img))
            if values.min() == values.max():
                flags.append("constant_acquisition")
            del values
        except IMAGE_ERRORS as exc:
            st.issue("invalid_acquisition", path, exc)
            flags.append("invalid_acquisition")
            if str(exc) == "qform_sform_conflict":
                flags.append("qform_sform_conflict")
    row["flags"] = join(flags)
    if flags:
        st.issue(row["flags"], path)


def scan_bids(st, subjects=None):
    roots = st.bids.glob("sub-*") if subjects is None else (st.bids / sub for sub in subjects)
    for root in sorted(roots):
        if not root.is_dir():
            continue
        try:
            sub = label(root.name)
        except ValueError as exc:
            st.issue(exc, root)
            continue
        st.add(sub, "", "bids")
        for row in st.table(root / f"{sub}_sessions.tsv", ["session_id"]):
            try:
                st.add(sub, label(row["session_id"], "ses"), "sessions_manifest")
            except ValueError as exc:
                st.issue(exc, root)
        for folder in [root, *sorted(root.glob("ses-*"))]:
            if not folder.is_dir():
                continue
            try:
                ses = label(folder.name, "ses") if folder != root else ""
            except ValueError as exc:
                st.issue(exc, folder)
                continue
            if ses:
                st.add(sub, ses, "bids_session")
            scans = folder / (sub + ("_" + ses if ses else "") + "_scans.tsv")
            for entry in st.table(scans, ["filename"]):
                f = entry["filename"]
                if re.search(r"_(T1w|FLAIR)\.nii(?:\.gz)?$", f):
                    st.add(sub, ses, "scans_manifest")
                    if not f.startswith("anat/") or ".." in Path(f).parts or not (folder / f).is_file():
                        st.issue("scan_manifest_missing", scans, f)
                    elif (
                        entities(Path(f).name).get("sub") != sub[4:]
                        or entities(Path(f).name).get("ses", "") != ses[4:]
                    ):
                        st.issue("scan_manifest_identity", scans, f)
            for p in sorted((folder / "anat").glob("*.nii*")):
                m = re.search(r"_(T1w|FLAIR)\.nii(?:\.gz)?$", p.name)
                if m:
                    read_scan(st, p, sub, ses, m[1])


def manifests(st):
    for file in sorted((st.wmh / "code").glob("paths_FLAIR*.txt")):
        seen = set()
        sess = re.search(r"_ses-(\d+)_", file.name)
        for line in st.read(file).splitlines():
            ref = line.strip()
            if not ref or ref.startswith("#"):
                continue
            e = entities(Path(ref).name)
            try:
                sub, ses = label(e.get("sub", "")), label(e.get("ses", ""), "ses")
            except ValueError as exc:
                st.issue(exc, file, ref)
                continue
            st.add(sub, ses, "flair_manifest")
            if ref in seen:
                st.issue("duplicate_manifest_row", file, ref)
            seen.add(ref)
            acq = st.lookup(ref, sub, "FLAIR", ses)
            if not acq or (sess and ses != "ses-" + sess[1].zfill(2)):
                st.issue("manifest_mismatch_or_missing", file, ref)
            st.link(uid(file.name, ref), "historical_flair", ref, acq, "matched" if acq else "unresolved")
    for r in st.table(st.sra / "code/supplemental_sources.tsv", ["subject", "session"]):
        if r.get("status", "active") != "active":
            continue
        try:
            st.add(label(r["subject"]), label(r["session"], "ses"), "supplemental_manifest")
        except ValueError as exc:
            st.issue(exc, "supplemental_sources")
    for folder in sorted((st.wmh / "derivatives").glob("truenet-preprocess*/sub-*/ses-*")):
        try:
            sub, ses = label(folder.parent.name), label(folder.name, "ses")
        except ValueError as exc:
            st.issue(exc, folder)
            continue
        st.add(sub, ses, "preprocessed")
        for p in sorted(folder.glob("*.nii*")):
            st.link(uid(sub, ses, "preprocess"), "preprocessing", p, state="unverified")
    fm = st.sra / "derivatives/fmriprep"
    for p in sorted(fm.glob("sub-*")):
        if p.is_dir() and re.fullmatch("sub-[a-zA-Z0-9]+", p.name):
            st.add(p.name, "", "fmriprep")
            for folder in sorted(p.glob("ses-*")):
                if folder.is_dir() and re.fullmatch("ses-[a-zA-Z0-9]+", folder.name):
                    st.add(p.name, folder.name, "fmriprep_session")
    # Alternative estimators are inventoried, never substituted for eTIV.
    for p in sorted((st.wmh / "derivatives/fmriprep").glob("*_tissue_volumes.csv")):
        e = entities(p.name)
        if e.get("sub"):
            st.add(label(e["sub"]), "", "tissue_alternative")
            st.link(uid(p.name), "alternative_tissue", p, state="not_used")
            st.read(p)


def duplicates(st):
    targets = defaultdict(list)
    contents = defaultdict(list)
    per_person = defaultdict(list)
    for a in st.acq.values():
        per_person[a["subject"], a["modality"]].append(a)
        if a["resolved"]:
            targets[a["resolved"]].append(a)
    for group in st.by_visit.values():
        for a in group:
            peers = per_person[a["subject"], a["modality"]]
            if len(group) > 1:
                st.issue("multiple_acquisitions", a["acquisition_id"])
            a["repeat_count"] = len(group)
            a["strata_changed"] = (
                len({(x["protocol"], x["scanner"], str(x["software"]), x.get("zooms_mm")) for x in peers})
                > 1
            )
            if a["resolved"] and (len(peers) > 1 or len(targets[a["resolved"]]) > 1):
                h = hashlib.sha256()
                try:
                    with (gzip.open if a["path"].endswith(".gz") else open)(a["path"], "rb") as f:
                        for chunk in iter(lambda: f.read(1 << 20), b""):
                            h.update(chunk)
                    a["content_sha256"] = h.hexdigest()
                    contents[h.hexdigest()].append(a)
                except IMAGE_ERRORS as exc:
                    a["flags"] = join([a["flags"], "content_unreadable"])
                    st.issue("hash_failure", a["path"], exc)
    for group in contents.values():
        if len(group) > 1:
            for a in group:
                a["flags"] = join([a["flags"], "duplicate_content"])
                st.issue("duplicate_content", a["path"], a["content_sha256"])


def inventory(st):
    governance(st)
    participants(st)
    scan_bids(st)
    manifests(st)
    duplicates(st)
    st.load_evidence()


def export_inventory(st):
    rows = list(st.acq.values())
    for sub, kinds in sorted(st.people.items()):
        if "participants" not in kinds or "bids" not in kinds:
            st.issue("orphan_person", sub, join(kinds))
        rows.append(dict(subject=sub, session="", status="person", evidence=join(kinds)))
    for (sub, ses), kinds in sorted(st.visits.items()):
        if "bids_session" not in kinds:
            st.issue("orphan_visit", sub + "_" + ses, join(kinds))
        rows.append(
            dict(
                subject=sub,
                session=ses,
                status="visit",
                evidence=join(kinds),
                observed="bids_session" in kinds,
                expected=any("manifest" in k for k in kinds),
            )
        )
    return rows
