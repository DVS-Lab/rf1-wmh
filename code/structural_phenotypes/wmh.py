"""Keep reported summaries, maps, independent checks and provenance separate."""

from __future__ import annotations

from collections import defaultdict
import logging
from pathlib import Path
import re
import shlex

from .core import TRUE, MISSING, IMAGE_ERRORS, join, label, number, uid, entities
from .images import agrees, check_grid, check_masked, load, quantify, probe_fsl, same_grid
from .metrics import historical

FINAL = "002_Segmentations/003_postproc_fov"
FAILURE = re.compile(
    r"Traceback \(most recent|command failed|exited with ERRORS|segmentation fault|out of memory|\[FAIL(?:ED)?\]|\[ERROR\]|^error:",
    re.I | re.M,
)


def summaries(st, root, deep):
    by_key = defaultdict(list)
    for path in sorted(root.glob("*summary*.tsv")):
        ses_match = re.search(r"_(ses-[A-Za-z0-9]+)\.tsv$", path.name)
        session = ses_match[1] if ses_match else ""
        rows = st.table(path, ["subject"])
        if not deep and session:
            historical(st, path, session, rows)
        for i, r in enumerate(rows, 2):
            try:
                sub = label(r["subject"])
                ses = label(r["session"], "ses") if r.get("session") else session
            except ValueError as exc:
                st.issue(exc, path, i)
                continue
            flags = []
            if ses != session and session:
                flags.append("summary_session_conflict")
            if r.get("_partial"):
                flags.append("partial_row")
            st.add(sub, ses, "deep_summary" if deep else "truenet_summary")
            if sub in st.excluded:
                continue
            variants = ["deepwmh"] if deep else list(TRUE)
            if not deep and "wmh" in r and "mwsc_mm3" not in r:
                variants = ["legacy_unknown"]
            for variant in variants:
                prefix = "" if deep else variant + "_"
                vox, mm3 = r.get(prefix + "vox", ""), r.get(prefix + "mm3", "")
                rec = dict(
                    summary=str(path),
                    line=i,
                    raw_subject=r["subject"],
                    reported_vox=vox,
                    reported_mm3=mm3,
                    reported_status=r.get("status", ""),
                    reported_flair=r.get("flair", ""),
                    reported_output=r.get("output_seg", ""),
                    reported_log=r.get("log", ""),
                    note=r.get("note", ""),
                    legacy_value=r.get("wmh", ""),
                    _summary_flags=list(flags),
                )
                if not ses:
                    rec["_summary_flags"].append("unknown_session")
                if deep and not all(r.get(key) for key in ("status", "flair", "output_seg", "session")):
                    rec["_summary_flags"].append("summary_schema")
                if (vox.lower() in MISSING) != (mm3.lower() in MISSING):
                    rec["_summary_flags"].append("partial_summary")
                if not deep and (prefix + "vox" not in r or prefix + "mm3" not in r):
                    rec["_summary_flags"].append("unknown_schema")
                by_key[sub, ses, variant].append(rec)
    for (sub, ses, k), entries in by_key.items():
        if len(entries) > 1:
            why = "id_collision" if len({r["raw_subject"] for r in entries}) > 1 else "duplicate_summary"
            for r in entries:
                r["_summary_flags"].append(why)
            st.issue(why, root, sub + "_" + ses + "_" + k)
    return by_key


def deep_evidence(st, path, sub, ses, row, rec):
    case = sub + "_" + ses
    base = path.parent.parent.parent
    root = base.parent.parent
    flags = row["_flags"]
    if path.name not in (case + ".nii.gz", case + ".nii"):
        flags.append("output_identity")
    for k, p in (("reported_output", path), ("reported_log", root / "logs" / (case + ".log"))):
        if row.get(k) and Path(row[k]).resolve() != p.resolve():
            flags.append(k + "_conflict")
    log = root / "logs" / (case + ".log")
    text = st.read(log)
    st.link(row["estimate_id"], "deepwmh_log", log, state="found" if text else "missing")
    status = row.get("reported_status", "")
    row["processing_status"] = status or "no_summary"
    if FAILURE.search(text) or (status and status not in ("ok", "exists")):
        flags.append("failed_or_stale")
    if status == "exists":
        row["_alerts"].append("reused_output")
    if not row.get("reported_mm3", "").lower() in MISSING:
        row["summary_numeric"] = True
    else:
        row["_alerts"].append("absent_summary_or_fslstats")
    cmd = re.findall(r"^Command:\s*([^\n]*DeepWMH_predict .+)$", text, re.M)
    ref = ""
    if len(cmd) == 1:
        args = shlex.split(cmd[0])

        def opt(k):
            if args.count(k) != 1:
                raise ValueError("deep_command_option")
            return args[args.index(k) + 1]

        ref = opt("-i")
        if opt("-n") != case or Path(opt("-o")).resolve() != base.resolve():
            flags.append("deep_command_identity")
        containers = [Path(w).name for w in args if w.endswith((".sif", ".simg"))]
        row.update(
            version=join(containers),
            model=opt("-m"),
            bias_correction="skipped" if "--skip-bfc" in args else "enabled",
        )
        if len(containers) != 1 or not re.search(r"\d+\.\d+", row["version"]):
            flags.append("unverified_container")
    elif len(cmd) > 1:
        flags.append("competing_runs")
    if rec:
        ref = ref or rec.get("flair", "")
        if not rec.get("bias_correction") or not rec.get("model") or ref not in rec["inputs"]:
            flags.append("deep_evidence_incomplete")
        for k in ("version", "model", "bias_correction"):
            if row.get(k) and rec.get(k) != row[k]:
                flags.append("deep_run_conflict")
            row[k] = rec.get(k, "")
    if not ref:
        flags.append("no_run_input")
    if rec and FAILURE.search(st.read(Path(rec["run_record"]))):
        flags.append("failed_or_stale")
    terminal = re.search(
        r"(?:DeepWMH(?:_predict)?|prediction|segmentation) (?:finished|completed) successfully|^\[OK\]\s+"
        + re.escape(case)
        + r"\s*$",
        text,
        re.I | re.M,
    )
    if not rec and not (cmd and (status == "ok" or terminal)):
        flags.append("completion_unverified")
    else:
        row["processing_status"] = "complete" if "failed_or_stale" not in flags else "failed"
    if row.get("reported_flair") and (
        not st.lookup(row["reported_flair"], sub, "FLAIR", ses)
        or st.lookup(row["reported_flair"], sub, "FLAIR", ses) != st.lookup(ref, sub, "FLAIR", ses)
    ):
        flags.append("reported_flair_conflict")
    return ref or row.get("reported_flair", "")


def truenet_evidence(st, path, sub, ses, row, rec, variant):
    flags = row["_flags"]
    row["processing_status"] = "unconfirmed"
    row["rule"] = "p > 0.5"
    if not rec:
        flags.append("unbound_prediction")
        return ""
    row.update(version=rec["version"], processing_status="complete")
    if rec.get("model") != row["model"] or rec.get("variant") != variant:
        flags.append("wrong_model_or_variant")
    log = st.read(Path(rec["run_record"]))
    if not log or FAILURE.search(log):
        flags.append("failed_or_stale")
    if rec.get("threshold") != ">0.5" or (
        not st.manifest["rule_supported"].get(ses) and not re.search(r"fslstats .*?-l\s+0\.5\s+-v\b", log)
    ):
        flags.append("unverified_threshold")
    if st.manifest["fsl_boundary"] not in ("pass", "unavailable"):
        flags.append("fsl_boundary")
    flair, t1 = rec.get("flair", ""), rec.get("t1", "")
    if not flair or not t1 or not {flair, t1} <= set(rec["inputs"]):
        flags.append("incomplete_prediction_lineage")
    aux = st.lookup(t1, sub, "T1w")
    st.link(row["estimate_id"], "auxiliary_t1", t1, aux, "matched" if aux else "unresolved")
    row["t1_session"] = aux["session"] if aux else ""
    if not aux or aux["flags"]:
        flags.append("unresolved_auxiliary")
    elif aux["session"] != ses:
        flags.append("mixed_inputs")
    if row["mask"] == "wm":
        for key in ("wm_mask", "unmasked"):
            if rec.get(key) not in rec["inputs"]:
                flags.append("unbound_" + key)
            else:
                st.link(row["estimate_id"], key, rec[key])
        if rec.get("operation") != "-mas":
            flags.append("mask_operation_unverified")
    return flair


def new_row(root, key, path, entry):
    sub, ses, variant = key
    rid = uid(
        root.name,
        sub,
        ses,
        variant,
        path.relative_to(root) if path else "",
        Path(entry.get("summary", "")).name,
        entry.get("line"),
    )
    return dict(
        estimate_id=rid,
        subject=sub,
        session=ses,
        variant=variant,
        version="",
        method="DeepWMH" if variant == "deepwmh" else "TrUE-Net",
        model=variant.split("_")[0],
        mask="wm" if variant.endswith("_wm") else "none",
        path=str(path or ""),
        collection=root.name,
        acquisition_id="",
        candidate_mm3=None,
        _flags=list(entry.get("_summary_flags", [])),
        _alerts=[],
        _sources=[],
        **entry,
    )


def compare_unbound(st, root, row, img, arr, tables):
    """Probe alternative explanations, never create source links from agreement."""
    sub, variant = row["subject"], row["variant"]
    for (person, ses, k), records in tables.items():
        if person != sub or not ses or k != variant:
            continue
        n = row["recomputed_vox"]
        for entry in records:
            probe = dict(
                estimate_id=row["estimate_id"],
                summary=entry["summary"],
                line=entry["line"],
                proposed_session=ses,
                same_collection=Path(entry["summary"]).parent == root,
                identity="unresolved",
                count_match=number(entry["reported_vox"]) == n,
                mm3_match=agrees(entry["reported_mm3"], row["recomputed_mm3"], n * row["header_mm3"]),
            )
            possible = st.by_visit.get((sub, ses, "FLAIR"), [])
            matches = []
            for a in possible:
                try:
                    same_grid(img, load(a["path"]))
                    matches.append(a["acquisition_id"])
                except ValueError:
                    continue
            probe.update(available_grids=len(possible), matching_grids=join(matches))
            if row["mask"] == "wm":
                p = Path(row["path"])
                base = p.with_name(p.name.replace("_WMmasked", ""))
                wm = root.parent / "truenet-preprocess" / sub / ses / (sub + "_WMmask.nii.gz")
                try:
                    check_masked(img, arr, base, wm)
                    probe["mask_check"] = "operation_matches"
                except ValueError as exc:
                    probe["mask_check"] = str(exc)
            st.map_checks.append(probe)


def inspect(st, root, key, path, entry, extra, tables=None):
    sub, ses, variant = key
    deep = variant == "deepwmh"
    row = new_row(root, key, path, entry)
    st.lesions.append(row)
    rid = row["estimate_id"]
    flags = row["_flags"]
    for reason in extra:
        if reason == "review_visit_collision":
            row["_alerts"].append("possible_visit_collision")
        else:
            flags.append(reason)
    if not deep:
        if sub in st.aux.get(ses, set()):
            row["_alerts"].append("possible_cross_visit_t1")
            for a in st.by_visit.get((sub, "ses-01", "T1w"), []):
                st.link(rid, "wrapper_fallback_t1", a["path"], a, "possible_only")
        for log, original, aux, failed in st.processing_logs.get((sub, ses), []):
            st.link(rid, "preprocessing_log", log, state="failed" if failed else "context")
            t1 = st.lookup(aux, sub, "T1w")
            st.link(rid, "logged_t1", aux, t1, "context")
            st.link(rid, "logged_flair", original, st.lookup(original, sub, "FLAIR", ses), "context")
            if t1 and t1["session"] != ses:
                row["_alerts"].append("possible_cross_visit_t1")
    if entry:
        st.link(rid, "summary", entry["summary"], state="line_" + str(entry["line"]))
    possible = st.by_visit.get((sub, ses, "FLAIR"), [])
    if len(possible) > 1:
        row["_alerts"].append("multiple_flair")
    for a in possible:
        st.link(rid, "possible_flair", a["path"], a, "candidate")
    if not path:
        row["processing_status"] = "summary_only" if entry else "log_only"
        flags.append(row["processing_status"])
        if entry.get("reported_status") in ("failed", "missing"):
            flags.append("failed_or_stale")
        if deep:
            log = root / "logs" / (sub + "_" + ses + ".log")
            if FAILURE.search(st.read(log)):
                flags.append("failed_or_stale")
            st.link(rid, "deepwmh_log", log)
            ref = entry.get("reported_flair", "")
            st.link(rid, "reported_flair", ref, st.lookup(ref, sub, "FLAIR", ses), "unconfirmed")
        return
    st.link(rid, "native_output", path)
    row["processing_status"] = "unverified"
    try:
        info = st.fingerprint(path, True)
        row.update(resolved=info["resolved"], sha256=info["sha256"])
        target = entities(Path(info["resolved"]).name)
        if target.get("sub", sub[4:]) != sub[4:] or (ses and target.get("ses", ses[4:]) != ses[4:]):
            flags.append("symlink_identity_conflict")
        rec, errors = st.record(path, rid, sub)
        flags += errors
        if rec and label(rec.get("session", ""), "ses") != ses:
            flags.append("claim_session")
        if deep:
            ref = deep_evidence(st, path, sub, ses, row, rec)
        else:
            ref = truenet_evidence(st, path, sub, ses, row, rec, variant)
    except (KeyError, *IMAGE_ERRORS) as exc:
        st.issue("run_evidence_error", path, exc)
        flags.append("run_evidence_error")
        ref, rec = "", {}
    a = st.lookup(ref, sub, "FLAIR", ses) if ses else None
    st.link(rid, "source_flair", ref, a, "matched" if a else "unresolved")
    if not a or a["flags"]:
        flags.append("unresolved_flair")
    if a:
        row["acquisition_id"] = a["acquisition_id"]
        row["_sources"] = [a]
    try:
        img, arr, errors = quantify(path, deep, row)
        flags += errors
        if not deep and not a and tables:
            compare_unbound(st, root, row, img, arr, tables)
        if a:
            row["overlay_source"] = str(check_grid(st, rid, img, a["path"], rec))
        if row["mask"] == "wm":
            if (
                rec.get("wm_mask")
                and rec.get("unmasked")
                and all(rec[k] in rec["inputs"] for k in ("wm_mask", "unmasked"))
            ):
                check_masked(img, arr, rec["unmasked"], rec["wm_mask"])
            else:
                flags.append("mask_unverified")
        if row["recomputed_vox"] == 0:
            row["_alerts"].append("empty_mask")
        elif row["recomputed_vox"] == arr.size:
            flags.append("all_foreground")
    except Exception as exc:
        # Continue other acquisitions on corrupt images and malformed optional records.
        flags.append("image_check_failed")
        if str(exc) == "qform_sform_conflict" and deep and "recomputed_vox" not in row:
            flags.append("mask_qform_sform_conflict")
        elif str(exc) in {"grid_mismatch", "nonbinary", "invalid_affine_or_voxel_size"}:
            flags.append(str(exc))
        st.issue("image_check_failed", path, exc)


def maps(st, root, deep, tables):
    found = defaultdict(list)
    pat = f"sub-*/ses-*/{FINAL}/*.nii*" if deep else "sub-*/**/Predicted_probmap_truenet_sub-*.nii*"
    for path in sorted(root.glob(pat)):
        if not path.name.endswith((".nii.gz", ".nii")):
            continue
        parts = path.relative_to(root).parts
        if any("mni" in s.lower() or "standard" in s.lower() for s in parts):
            continue
        flags = []
        try:
            sub = label(parts[0])
            if sub in st.excluded:
                continue
            if deep:
                ses = label(parts[1], "ses")
                variant = "deepwmh"
            else:
                match = re.fullmatch(
                    r"Predicted_probmap_truenet_(sub-[a-zA-Z0-9]+)(_WMmasked)?\.nii(?:\.gz)?", path.name
                )
                if not match or parts[-2] not in ("ukbb", "mwsc"):
                    st.issue("unsupported_prediction", path)
                    continue
                if match[1] != sub:
                    flags.append("map_identity")
                variant = parts[-2] + ("_wm" if match[2] else "")
                claims = st.evidence.get(str(path.resolve()), [])
                ses = label(claims[0]["session"], "ses") if len(claims) == 1 else ""
                folders = [x for x in parts if x.startswith("ses-")]
                if folders and ses and folders != [ses]:
                    flags.append("map_session_conflict")
                if not ses:
                    flags.append("unknown_session")
                sessions = {s for a, s, k in tables if a == sub and s and k == variant}
                if len(sessions) > 1 and not folders:
                    st.issue("possible_visit_collision", path, join(sessions))
                    if not ses:
                        flags.append("possible_visit_collision")
                    else:
                        flags.append("review_visit_collision")
                if len(claims) > 1:
                    flags.append("competing_evidence")
            st.add(sub, ses, "native_map")
            found[sub, ses, variant].append((path, flags))
        except (KeyError, *IMAGE_ERRORS) as exc:
            st.issue("map_identity", path, exc)
    return found


def audit_logs(st, root, deep):
    keys = set()
    for p in sorted((root / "logs").glob("**/*.log")):
        e = entities(p.name)
        text = st.read(p)
        if not deep:
            preprocess_evidence(st, p, text)
        if deep and e.get("sub") and e.get("ses"):
            try:
                sub, ses = label(e["sub"]), label(e["ses"], "ses")
            except ValueError as exc:
                st.issue(exc, p)
                continue
            st.add(sub, ses, "processing_log")
            if sub not in st.excluded:
                keys.add((sub, ses, "deepwmh"))
        if FAILURE.search(text):
            st.issue("failure_in_log", p)
    return keys


def preprocess_evidence(st, path, text):
    for line in text.splitlines():
        if "prepare_truenet_data" not in line:
            continue
        try:
            options = dict(
                x[2:].split("=", 1) for x in shlex.split(line) if x.startswith("--") and "=" in x
            )
            flair = options["FLAIR"]
            t1 = options["T1"]
            e = entities(Path(flair).name)
            sub, ses = label(e["sub"]), label(e["ses"], "ses")
            st.add(sub, ses, "preprocessing_log")
            st.processing_logs[sub, ses].append((path, flair, t1, bool(FAILURE.search(text))))
        except (KeyError, ValueError):
            st.issue("unresolved_preprocess_command", path)


def wmh(st):
    for folder in [st.wmh / "logs", *sorted((st.wmh / "derivatives").glob("truenet-preprocess*"))]:
        for p in sorted(folder.glob("**/*.log")):
            if folder.name != "logs" or any(
                x in p.name.lower() for x in ("preprocess", "truenet", "deepwmh")
            ):
                text = st.read(p)
                preprocess_evidence(st, p, text)
                if FAILURE.search(text):
                    st.issue("failure_in_log", p)
    st.manifest["fsl_boundary"] = probe_fsl(st.out)
    for pattern, deep in (("deepwmh*", True), ("truenet-evaluate*", False)):
        collections = {
            root: summaries(st, root, deep)
            for root in sorted((st.wmh / "derivatives").glob(pattern))
            if root.is_dir()
        }
        # Older collections can still contain an earlier visit's maps. Compare
        # across collections only for unbound predictions, never to assign a visit.
        comparisons = defaultdict(list)
        if not deep:
            for tables in collections.values():
                for key, entries in tables.items():
                    if key[1] and key[2] in TRUE:
                        comparisons[key].extend(entries)
        for root, tables in collections.items():
            native = maps(st, root, deep, tables)
            log_keys = audit_logs(st, root, deep)
            for (sub, ses, variant), entries in tables.items():
                if variant.endswith("_wm"):
                    base = tables.get((sub, ses, variant[:-3]), [])
                    if len(base) == len(entries) == 1:
                        a = number(base[0]["reported_vox"])
                        b = number(entries[0]["reported_vox"])
                        if a is not None and b is not None and b > a:
                            st.issue(
                                "reported_masked_exceeds_unmasked", root, sub + "_" + ses + "_" + variant
                            )
                            entries[0]["_summary_flags"].append("reported_masked_exceeds_unmasked")
            for i, key in enumerate(sorted(tables.keys() | native.keys() | log_keys)):
                if i and i % 100 == 0:
                    print(f"Checked {i} {pattern} records", flush=True)
                    logging.info("Checked %d %s keys", i, pattern)
                entries = tables.get(key, [])
                candidates = native.get(key, [])
                # Never multiply duplicated summaries by alternative maps.
                if len(entries) == len(candidates) == 1:
                    path, flags = candidates[0]
                    inspect(st, root, key, path, entries[0], flags, comparisons)
                else:
                    for entry in entries:
                        inspect(st, root, key, None, entry, [])
                    for path, flags in candidates:
                        if len(entries) > 1:
                            flags.append("duplicate_summary")
                        if len(candidates) > 1:
                            flags.append("competing_maps")
                        inspect(st, root, key, path, {}, flags, comparisons)
                    if not entries and not candidates:
                        inspect(st, root, key, None, {}, [])
    hashes = defaultdict(list)
    for r in st.lesions:
        if r.get("sha256"):
            hashes[r["sha256"]].append(r)
    for r in st.lesions:
        if r["mask"] == "wm" and r.get("path") and r.get("version"):
            recs = st.evidence.get(r.get("resolved"), [])
            if len(recs) == 1:
                base = recs[0].get("unmasked")
                ref = [u for u in st.lesions if u["path"] == base]
                if (
                    len(ref) != 1
                    or ref[0]["version"] != r["version"]
                    or (ref[0]["subject"], ref[0]["session"], ref[0]["model"], ref[0]["acquisition_id"])
                    != (r["subject"], r["session"], r["model"], r["acquisition_id"])
                ):
                    r["_flags"].append("unmasked_source_conflict")
    for rows in hashes.values():
        for r in rows:
            if len({(x["subject"], x["session"]) for x in rows}) > 1:
                r["_flags"].append("reused_map_across_visits")
            if len(rows) > 1:
                r["_alerts"].append("duplicate_map_content")
            if not r["_flags"]:
                r["candidate_mm3"] = r["recomputed_mm3"]
