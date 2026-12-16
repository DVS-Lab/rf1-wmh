"""Explicit visit-only WMH backfill on Linux2. Never modify a historical run."""

from __future__ import annotations

from collections import Counter
import csv
import fcntl
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import tempfile

from .core import Study, TRUE, sha, write_table
from .inventory import read_scan, source_exclusions
from .images import check_masked, fsl, load, quantify, same_grid
from .wmh import FINAL, FAILURE

TOOLS = ("prepare_truenet_data", "truenet", "fslmaths", "fslstats")


def read_manifest(st, subjects, session):
    """An unprocessed visit must occur in the existing, eligible public release."""
    if len(set(subjects)) != len(subjects) or not all(re.fullmatch(r"[0-9]{5}", s) for s in subjects):
        raise ValueError("Supply unique five-digit subject IDs")
    if session not in ("ses-01", "ses-02"):
        raise ValueError("Invalid session")
    subs = {"sub-" + x for x in subjects}
    st.excluded.update(source_exclusions(st.cfg["exclusions_root"]))
    if subs & st.excluded:
        raise ValueError("A requested participant is now excluded")
    wanted = {"deepwmh_mm3", *(name + "_mm3" for name in TRUE)}
    rows = {sub: {} for sub in subs}
    with (st.wmh / "results/structural/qc.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            sub, measure = row["subject"], row["measure"]
            if sub not in rows or row["session"] != session or measure not in wanted:
                continue
            if measure in rows[sub] or any(
                row[k] not in {"True", "False"}
                for k in ("processed", "numeric", "source_verified", "acquisition_available")
            ):
                raise ValueError("Duplicate or malformed release rows")
            rows[sub][measure] = row
    if any(set(r) != wanted for r in rows.values()):
        raise ValueError("Unknown or missing visit in results/structural/qc.tsv. Audit first.")
    return rows


def no_result(r):
    return (
        r["acquisition_available"] == "True"
        and r["first_failure"] == "no_processed_output"
        and all(r[k] == "False" for k in ("numeric", "processed", "source_verified"))
        and not any(t in r["technical_flags"] for t in ("failed_or_stale", "map_match_", "competing_maps"))
    )


def t1_trace(st, sub, ses):
    """Inspect Linux2 conversion records in place. No raw DICOMs or names are printed."""
    root = st.bids / sub / ses
    other = sum(
        p.is_file() and any(t in p.name.lower() for t in ("t1", "mprage")) for p in root.glob("**/*.nii*")
    )
    info = st.bids / ".heudiconv" / sub[4:] / ses / "info" / f"dicominfo_{ses}.tsv"
    series = "unavailable"
    if info.is_file():
        with info.open(encoding="utf-8-sig", errors="replace") as f:
            table = csv.DictReader(f, delimiter="\t")
            keys = {"protocol_name", "series_description", "series_id"} & set(table.fieldnames or [])
            if keys:
                series = str(
                    sum(
                        bool(
                            re.search(
                                "t1w|mprage|mp_rage|mp2rage|t1[-_ ]?anat",
                                " ".join(str(r[k]) for k in keys),
                                re.I,
                            )
                        )
                        for r in table
                    )
                )
    earlier = len(list((st.bids / sub / "ses-01/anat").glob("*_T1w.nii*")))
    print(
        f"{sub} {ses}: no standard T1w. Baseline T1w={earlier}, possible other visit files={other}, "
        f"T1-like series in this visit's HeuDiConv table={series}. Check source intake."
    )


def images(st, sub, ses, kind):
    directory = st.bids / sub / ses / "anat"
    candidates = sorted(
        p for p in directory.glob("*_" + kind + ".nii*") if p.name.endswith((".nii", ".nii.gz"))
    )
    if kind == "T1w" and not candidates:
        t1_trace(st, sub, ses)
    valid = []
    for p in candidates:
        if (
            p.resolve().parent != directory.resolve()
            or not p.resolve().is_relative_to(st.bids.resolve())
            or not re.fullmatch(r"[-A-Za-z0-9_]+\.nii(\.gz)?", p.name)
        ):
            raise ValueError(f"Unexpected {kind} path")
        read_scan(st, p, sub, ses, kind)
        row = st.acq[p.relative_to(st.bids).as_posix()]
        if row["flags"]:
            print(f"Hold {p.name}: {row['flags']}")
        else:
            valid.append(p)
            if kind == "T1w":
                print(f"  Candidate {p.name} (MRIQC {row['mriqc_status']})")
    return candidates, valid


def run_deep(st, sub, ses, flair):
    """Run the lab wrapper in a fresh collection so its TSV truncation is harmless."""
    parent = st.wmh / "derivatives"
    root = Path(tempfile.mkdtemp(dir=parent, prefix=f"deepwmh-fill-{sub}-{ses}-"))
    manifest = root / "input.txt"
    manifest.write_text(str(flair) + "\n")
    env = dict(
        os.environ,
        DEEPWMH_OUTROOT=str(root),
        BIDS_DIR=str(st.bids),
        MAX_JOBS="1",
        OVERWRITE="0",
        STOP_ON_FAILURE="1",
    )
    with (root / "batch.log").open("x") as out:
        subprocess.run(
            ["bash", str(st.wmh / "code/deepwmh_all.sh"), ses[4:], str(manifest)],
            env=env,
            check=True,
            stdout=out,
            stderr=subprocess.STDOUT,
        )
    mask = root / sub / ses / FINAL / f"{sub}_{ses}.nii.gz"
    with (root / f"deepwmh-summary_{ses}.tsv").open() as f:
        (row,) = csv.DictReader(f, delimiter="\t")
    if row["status"] != "ok" or row["output_seg"] != str(mask) or row["flair"] != str(flair):
        raise ValueError("New DeepWMH summary is incomplete or does not match inputs")
    img, _, issues = quantify(mask, True, dict(reported_vox=row["vox"], reported_mm3=row["mm3"]))
    same_grid(img, load(flair))
    if issues:
        raise ValueError("DeepWMH needs review: " + ", ".join(issues))


def true_environment():
    missing = [cmd for cmd in TOOLS if not shutil.which(cmd)]
    if missing:
        raise ValueError("Activate the TrUE-Net/FSL environment. Missing " + ", ".join(missing))
    env = dict(os.environ, FSLOUTPUTTYPE="NIFTI_GZ")
    exe = Path(shutil.which("truenet")).resolve()
    prefix = exe.parent.parent
    if not env.get("TRUENET_PRETRAINED_MODEL_PATH"):
        models = Path(env.get("CONDA_PREFIX") or prefix) / "data/truenet/models"
        if models.is_dir():
            env["TRUENET_PRETRAINED_MODEL_PATH"] = str(models) + "/"
    versions = set()
    for meta in (prefix / "conda-meta").glob("*truenet-*.json"):
        data = json.loads(meta.read_text())
        if data.get("name") in {"truenet", "fsl-truenet"} and data.get("version"):
            versions.add(data["version"])
    for meta in prefix.glob("lib/python*/site-packages/*truenet-*.dist-info/METADATA"):
        versions.update(re.findall(r"^Version: ([^\s]+)", meta.read_text(), re.M))
    if not versions:
        probe = subprocess.run(
            ["truenet", "--version"], capture_output=True, text=True, env=env, timeout=45
        )
        if not probe.returncode:
            versions.update(re.findall(r"(?<!\d)\d+\.\d+\.\d+(?!\d)", probe.stdout + probe.stderr))
    if len(versions) != 1:
        raise ValueError(
            "Cannot establish a unique installed TrUE-Net version. Check the active environment."
        )
    return env, versions.pop()


def outputs(job, sub, name):
    suffix = "_WMmasked" if name.endswith("_wm") else ""
    return job / name.split("_")[0] / f"Predicted_probmap_truenet_{sub}{suffix}.nii.gz"


def checked(job, flair, t1):
    receipt = json.loads((job / "complete.json").read_text())
    if (receipt["flair"], receipt["t1"]) != (str(flair), str(t1)):
        raise ValueError("Saved candidate belongs to different inputs")
    for path, digest in receipt["sha256"].items():
        if sha(path) != digest:
            raise ValueError("Saved input or candidate changed. Review privately before reuse.")
    return receipt


def run_true(work, sub, flair, t1):
    """Cache each T1 independently. Never decide between T1s by filename or WMH volume."""
    dest = work / t1.name
    if dest.exists():
        checked(dest, flair, t1)
        return dest
    env, version = true_environment()
    stage = Path(tempfile.mkdtemp(dir=work, prefix="attempt-"))
    # All logged filenames stay valid after completion. Only the receipt points to this attempt.
    prep = stage / "preprocess"
    prep.mkdir()
    wm = prep / f"{sub}_WMmask.nii.gz"
    inputs = [flair, t1]
    hashes = {str(p): sha(p) for p in inputs}
    log = stage / "prediction.log"
    stats = {}
    with log.open("x") as out:

        def command(*cmd):
            print("Command:", shlex.join(map(str, cmd)), file=out, flush=True)
            subprocess.run(cmd, env=env, cwd=stage, stdout=out, stderr=subprocess.STDOUT, check=True)

        print("TrUE-Net", version, file=out)
        for tool in TOOLS:
            print(tool, shutil.which(tool), sha(shutil.which(tool)), file=out)
        command("prepare_truenet_data", f"--FLAIR={flair}", f"--T1={t1}", f"--outname={prep / sub}")
        inputs += [prep / f"{sub}_{k}.nii.gz" for k in ("T1", "FLAIR", "WMmask")]
        for path in inputs[2:]:
            same_grid(load(flair), load(path))
        for model in ("mwsc", "ukbb"):
            folder = stage / model
            folder.mkdir()
            command("truenet", "evaluate", "-i", prep, "-m", model, "-o", folder)
            raw, masked = [outputs(stage, sub, k) for k in (model, model + "_wm")]
            command("fslmaths", raw, "-mas", wm, masked)
            for k, p in [(model, raw), (model + "_wm", masked)]:
                print(shlex.join(["fslstats", str(p), "-l", "0.5", "-v"]), file=out)
                n, mm3 = fsl(p)
                stats[k + "_vox"], stats[k + "_mm3"] = n, f"{mm3:.6f}"
                img, a, issues = quantify(p, False, dict(reported_vox=n, reported_mm3=f"{mm3:.6f}"))
                same_grid(load(flair), img)
                if issues:
                    raise ValueError("TrUE-Net volume checks: " + ", ".join(issues))
                if p == masked:
                    check_masked(img, a, raw, wm)
    if FAILURE.search(log.read_text(errors="replace")):
        raise ValueError(f"Reported failure in {log}")
    files = [*inputs, log, *(outputs(stage, sub, k) for k in TRUE)]
    final = {str(p): sha(p) for p in files}
    if any(final[path] != digest for path, digest in hashes.items()):
        raise ValueError("Inputs changed during TrUE-Net processing")
    rec = dict(
        stage=str(stage),
        inputs=list(map(str, inputs)),
        version=version,
        flair=str(flair),
        t1=str(t1),
        wm_mask=str(wm),
        run_record=str(log),
        stats=stats,
        sha256=final,
    )
    (stage / "complete.json").write_text(json.dumps(rec, indent=2))
    dest.symlink_to(stage.name, target_is_directory=True)
    return dest


def select(parent, sub, ses, selected, flair, t1):
    rec = checked(selected, flair, t1)
    stage = Path(rec["stage"])
    root = parent / f"truenet-evaluate-fill-{sub}-{ses}"
    temp = Path(tempfile.mkdtemp(dir=selected.parent, prefix="select-"))
    (temp / "logs").mkdir()
    for k in TRUE:
        source = outputs(stage, sub, k)
        target = outputs(temp / sub / ses, sub, k)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, target)
        if sha(target) != rec["sha256"][str(source)]:
            raise ValueError("Map changed when preparing the audit")
        dest = outputs(root / sub / ses, sub, k)
        inputs = [*rec["inputs"], str(source)]
        record = dict(
            subject=sub,
            session=ses,
            status="ok",
            version=rec["version"],
            model=k.split("_")[0],
            variant=k,
            threshold=">0.5",
            output=str(dest),
            run_record=rec["run_record"],
            t1=str(t1),
            flair=str(flair),
            inputs=inputs,
        )
        hashes = {p: rec["sha256"][p] for p in [*inputs, rec["run_record"]]}
        hashes[str(dest)] = rec["sha256"][str(source)]
        if k.endswith("_wm"):
            base = k[:-3]
            unmasked = str(outputs(root / sub / ses, sub, base))
            inputs.append(unmasked)
            hashes[unmasked] = rec["sha256"][str(outputs(stage, sub, base))]
            record.update(operation="-mas", unmasked=unmasked, wm_mask=rec["wm_mask"])
        record["sha256"] = hashes
        (temp / "logs" / (k + ".provenance.json")).write_text(json.dumps(record, indent=2))
    write_table(temp / f"truenet-summary_{ses}.tsv", [{"subject": sub, **rec["stats"]}])
    if root.exists() or root.is_symlink():
        raise ValueError("Existing TrUE-Net selection, refusing replacement")
    temp.rename(root)


def visit(st, sub, ses, rows, choice, execute, totals):
    parent = st.wmh / "derivatives"
    f_all, f_ok = images(st, sub, ses, "FLAIR")
    t_all, t_ok = images(st, sub, ses, "T1w")
    if choice and choice not in {p.name for p in t_ok}:
        raise ValueError("Chosen T1 must match an eligible scan at this visit")
    if len(f_all) != 1 or len(f_ok) != 1:
        print(f"Hold {sub} {ses}: expected one valid FLAIR")
        totals["holds"] += 1
        return
    flair = f_ok[0]
    deep = no_result(rows["deepwmh_mm3"]) and not any(parent.glob(f"deepwmh*/{sub}/{ses}/{FINAL}/*.nii*"))
    true = all(no_result(rows[k + "_mm3"]) for k in TRUE) and not any(
        parent.glob(f"truenet-evaluate*/{sub}/{ses}/**/Predicted_probmap*.nii*")
    )
    print(
        f"{sub} {ses}: DeepWMH {'new' if deep else 'skip'}, "
        f"TrUE-Net {'missing' if true else 'skip'}, {len(t_ok)} usable T1 of {len(t_all)}",
        flush=True,
    )
    if deep:
        totals["deep_planned"] += 1
        if execute:
            try:
                run_deep(st, sub, ses, flair)
                totals["deep_done"] += 1
            except (OSError, ValueError, subprocess.SubprocessError) as exc:
                totals["failed"] += 1
                print(f"{sub} {ses} DeepWMH failed: {exc}", flush=True)
    if not true:
        return
    if not t_ok:
        totals["holds"] += 1
        print(f"Hold {sub} {ses}: no usable same-session T1")
        return
    work = parent / ".wmh-fill" / sub / ses
    if execute:
        work.mkdir(parents=True, exist_ok=True)
        if work.resolve() != work:
            raise ValueError("Linked TrUE-Net work folder")
    for t1 in t_ok:
        if choice and t1.name != choice:
            continue
        totals["true_candidates"] += 1
        if execute:
            try:
                saved = run_true(work, sub, flair, t1)
                if choice or len(t_all) == 1:
                    select(parent, sub, ses, saved, flair, t1)
                    totals["true_selected"] += 1
                else:
                    totals["true_pending"] += 1
                    print(f"Pending review: {saved}", flush=True)
            except (OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
                totals["failed"] += 1
                print(f"{t1.name} TrUE-Net failed: {exc}", flush=True)
    if len(t_all) > 1 and not choice:
        totals["holds"] += 1
        print(f"{sub} {ses} needs a reviewed T1 selection. Use --choose-t1 {sub[4:]}=BIDS_FILENAME.")


def run_gaps(args, cfg, dest):
    st = Study(cfg, dest)
    ses = "ses-" + args.session
    rows = read_manifest(st, args.subjects, ses)
    choices = {}
    for spec in args.choose_t1:
        sub, sep, name = spec.partition("=")
        if not sep or not name or sub not in args.subjects or sub in choices:
            raise ValueError("Provide at most one ID=BIDS_FILENAME per requested subject")
        choices[sub] = name
    parent = st.wmh / "derivatives"
    if not st.bids.is_dir() or not parent.is_dir() or parent.resolve() != parent:
        raise ValueError("Check BIDS and WMH mounts")
    totals = Counter()
    print("Executing missing jobs" if args.execute else "Preview only. Add --execute to run.")
    if args.execute:
        state = parent / ".wmh-fill"
        state.mkdir(exist_ok=True, mode=0o700)
        if state.is_symlink():
            raise ValueError("Linked work folder")
        lock = os.open(state / ".lock", os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW, 0o600)
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    try:
        for sub in sorted(rows):
            if sub in source_exclusions(cfg["exclusions_root"]):
                raise ValueError("Exclusion status changed")
            try:
                visit(st, sub, ses, rows[sub], choices.get(sub[4:]), args.execute, totals)
            except (OSError, ValueError, KeyError) as exc:
                totals["failed"] += 1
                print(f"{sub} {ses} stopped: {exc}", flush=True)
    finally:
        if args.execute:
            os.close(lock)
    print("Job summary", dict(totals), flush=True)
    if totals["failed"]:
        return 2
    return 3 if args.execute and totals["holds"] else 0
