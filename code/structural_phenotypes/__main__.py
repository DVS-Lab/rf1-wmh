"""Run with python -B code/structural_phenotypes ACTION --output-root ..."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
from importlib import metadata
import json
import logging
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from structural_phenotypes.core import Study

HISTORY = "79a8686bea931355f6543fe50d5b74fd46c890a6"
DEFAULTS = json.loads((HERE / "example.json").read_text())


def git(root, *args):
    try:
        proc = subprocess.run(
            ["git", "--no-optional-locks", "-C", str(root), *args],
            timeout=40,
            text=True,
            capture_output=True,
        )
        return proc.stdout.strip() if not proc.returncode else None
    except (OSError, subprocess.SubprocessError):
        return None


def parse():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument(
        "action",
        choices=[
            "preflight",
            "run",
            "publish",
            "diagnose",
            "gaps",
            "recover-fs",
            "blind",
            "blind-pack",
            "blind-score",
        ],
    )
    parser.add_argument(
        "--publish", action="store_true", help="Publish only the aggregate diagnostic report"
    )
    parser.add_argument(
        "--prepare-github", action="store_true", help="Build a private release preview during a run"
    )
    parser.add_argument(
        "--inspect-masks",
        action="store_true",
        help="Diagnose DeepWMH encoding and inspect recorded session evidence",
    )
    parser.add_argument("--config", type=Path)
    parser.add_argument(
        "--output-root", required=True, type=Path, help="Private directory outside both repositories"
    )
    for key in ("sra_root", "wmh_root", "lut", "evidence", "exclusions_root"):
        parser.add_argument("--" + key.replace("_", "-"))
    parser.add_argument("--session", choices=["01", "02"])
    parser.add_argument("--subjects", nargs="+", help="Explicit five-digit IDs for gaps only")
    parser.add_argument(
        "--execute", action="store_true", help="Run missing WMH jobs instead of previewing them"
    )
    parser.add_argument("--choose-t1", action="append", default=[], metavar="ID=BIDS_FILENAME")
    parser.add_argument(
        "--sublist", type=Path, help="Private list of five-digit IDs for blind or recover-fs"
    )
    parser.add_argument(
        "--include-provisional",
        action="store_true",
        help="Allow unique historical matches for visual review only",
    )
    parser.add_argument(
        "--count", type=int, help="Maximum baseline cases in the review packet (default 20)"
    )
    parser.add_argument("--packet", help="Existing blinded packet name or identifier for blind-pack")
    parser.add_argument("--ssh-host", help="Login name or alias to put in the printed Mac commands")
    parser.add_argument(
        "--ratings",
        type=Path,
        help="Complete ratings JSON from the offline viewer, or - for standard input",
    )
    args = parser.parse_args()
    if args.action == "blind":
        if not args.sublist or (args.count is not None and args.count < 1):
            parser.error("blind requires --sublist FILE and a positive count")
    elif args.include_provisional or args.count is not None:
        parser.error("--include-provisional and --count require blind")
    if args.action == "recover-fs" and not args.sublist:
        parser.error("recover-fs requires --sublist FILE")
    if args.sublist and args.action not in ("blind", "recover-fs"):
        parser.error("--sublist requires blind or recover-fs")
    if args.action != "blind-pack" and args.packet is not None:
        parser.error("--packet requires blind-pack")
    if args.action not in ("blind-pack", "recover-fs") and args.ssh_host is not None:
        parser.error("--ssh-host requires blind-pack or recover-fs")
    if bool(args.ratings) != (args.action == "blind-score"):
        parser.error("--ratings FILE is required only with blind-score")
    if args.action == "gaps":
        if not args.session or not args.subjects:
            parser.error("gaps requires --session and --subjects")
    elif args.session or args.subjects or args.execute or args.choose_t1:
        parser.error("WMH job options are for gaps only")
    if args.inspect_masks and args.action != "diagnose":
        parser.error("--inspect-masks requires diagnose")
    if args.publish and args.action != "diagnose":
        parser.error("--publish requires diagnose")
    if args.prepare_github and args.action != "run":
        parser.error("--prepare-github requires run")
    settings = json.loads(args.config.read_text()) if args.config else {}
    if not isinstance(settings, dict) or settings.keys() - DEFAULTS.keys():
        raise ValueError("Unknown configuration key")
    cfg = {**DEFAULTS, **settings}
    for k in ("sra_root", "wmh_root", "lut", "evidence", "exclusions_root"):
        v = getattr(args, k) or cfg[k]
        if v is None and k in ("lut", "evidence"):
            continue
        if not isinstance(v, str) or not v.strip():
            raise ValueError("Invalid " + k)
        cfg[k] = str(Path(v).expanduser().absolute())
    if (
        type(cfg["seed"]) is not int
        or type(cfg["sample_size"]) is not int
        or not 0 <= cfg["sample_size"] <= 20
        or (
            cfg["older_from"] is not None
            and (not isinstance(cfg["older_from"], (float, int)) or not 0 <= cfg["older_from"] <= 120)
        )
    ):
        raise ValueError("Invalid seed, sample_size or older_from")
    for k in ("lut", "evidence"):
        if cfg[k] and not Path(cfg[k]).is_file():
            raise ValueError("Missing configured " + k)
    return args, cfg


def private_output(path, cfg):
    dest = path.expanduser().resolve()
    roots = [Path(cfg[k]).resolve() for k in ("sra_root", "wmh_root", "exclusions_root")] + [
        HERE.parents[1]
    ]
    for root in list(roots):
        roots.extend((root / k).resolve() for k in ("bids", "derivatives", "logs", "code"))
    if any(r == dest or r in dest.parents for r in roots) or any(
        (p / ".git").exists() for p in [dest, *dest.parents]
    ):
        raise ValueError("Output must be outside both projects, their data trees and Git checkouts")
    dest.mkdir(mode=0o700, parents=True, exist_ok=True)
    stat = dest.stat()
    if stat.st_uid != os.geteuid() or stat.st_mode & 0o077 or not dest.is_dir():
        raise ValueError("Output root must be owned by you and private (0700)")
    with tempfile.TemporaryFile(dir=dest) as probe:
        probe.write(b"test")
        probe.flush()
    return dest


def inspect_path(p):
    try:
        with os.scandir(p) as entries:
            next(entries, None)
        mount = p.resolve()
        while not mount.is_mount() and mount.parent != mount:
            mount = mount.parent
        return dict(
            readable=os.access(p, os.R_OK | os.X_OK),
            resolved=str(p.resolve()),
            mount=str(mount),
            symlink=p.is_symlink(),
            device=p.stat().st_dev,
            free_bytes=shutil.disk_usage(p).free,
        )
    except OSError:
        return dict(readable=False)


def setup(cfg, dest):
    if sys.version_info < (3, 10):
        raise ValueError("Python 3.10 or later required")
    versions = {}
    for pkg in ("numpy", "nibabel", "matplotlib"):
        try:
            versions[pkg] = metadata.version(pkg)
        except metadata.PackageNotFoundError:
            raise ValueError("Missing dependency " + pkg + ". Install requirements.txt.") from None
    s, w = Path(cfg["sra_root"]), Path(cfg["wmh_root"])
    paths = dict(
        sra=s,
        wmh=w,
        bids=s / "bids",
        freesurfer=s / "derivatives/freesurfer",
        fmriprep=s / "derivatives/fmriprep",
        deepwmh=w / "derivatives/deepwmh",
        truenet=w / "derivatives/truenet-evaluate",
        preprocessing=w / "derivatives/truenet-preprocess",
        source_policy=Path(cfg["exclusions_root"]),
        output=dest,
    )
    checks = {k: inspect_path(p) for k, p in paths.items()}
    optional = {k: shutil.which(k) for k in ("git", "fslstats", "freeview", "fsleyes")}
    lut = cfg["lut"] or str(Path(os.getenv("FREESURFER_HOME", "/nonexistent")) / "FreeSurferColorLUT.txt")
    env = dict(
        python=sys.version,
        dependencies=versions,
        optional=optional,
        settings=cfg,
        paths=checks,
        lut_available=any(Path(p).is_file() for p in (lut, paths["freesurfer"] / "FreeSurferColorLUT.txt")),
        schema_version=1,
    )
    if os.environ.get("FSLDIR"):
        p = Path(os.environ["FSLDIR"]) / "etc/fslversion"
        if p.is_file():
            env["fsl_version"] = p.read_text().strip()
    recognized = (
        any((s / "bids").glob("sub-*"))
        or any((s / "derivatives/freesurfer").glob("*/stats"))
        or (s / "bids/participants.tsv").is_file()
        or any((s / "derivatives").glob("freesurfer*/*/stats"))
        or any((s / "derivatives/fmriprep").glob("sub-*/anat"))
        or any((w / "derivatives").glob("deepwmh*/sub-*"))
        or any((w / "derivatives").glob("truenet-evaluate*/sub-*"))
        or any((w / "derivatives").glob("deepwmh*/*summary*.tsv"))
    )
    env["native_layout_recognized"] = bool(recognized)
    if not recognized:
        raise ValueError(
            "No accessible source inventory or native processing layout. Check mounts. Tracked summaries alone are insufficient."
        )
    return env


def rule(script, ses):
    return bool(
        re.search(r"^ses=" + ses + r"\b", script, re.M)
        and re.search(r"fslstats .+? -l 0\.5 -v", script)
        and re.search(r"fslmaths .+? -mas ", script)
    )


def evidence(st):
    manifest = st.manifest
    from structural_phenotypes.publish import WORKFLOW

    manifest["workflow_revision"] = git(HERE.parents[1], "log", "-1", "--format=%H", "--", *WORKFLOW)
    manifest["workflow_edits"] = git(HERE.parents[1], "status", "--porcelain", "--", *WORKFLOW)
    manifest["repositories"] = {}
    for name, p in (("code", HERE.parents[1]), ("wmh", st.wmh), ("sra", st.sra)):
        manifest["repositories"][name] = {
            "commit": git(p, "rev-parse", "HEAD"),
            "edits": git(p, "status", "--porcelain", "--untracked-files=normal"),
        }
    for path in [
        *HERE.glob("*.py"),
        HERE.parent / "run_structural.sh",
        HERE / "requirements.txt",
        HERE / "example.json",
        st.sra / "README.md",
        st.wmh / "README.md",
        st.wmh / "code/README.md",
        st.sra / "code/fmriprep.sh",
        st.sra / "code/index_wave2_fmriprep.py",
        st.sra / "code/participants.py",
        st.sra / "code/archive_t1w_duplicates.py",
        st.wmh / "code/deepwmh_all.sh",
        st.wmh / "code/correlate_wmh_summaries.py",
    ]:
        st.read(path)
    fmriprep = st.sra / "derivatives/fmriprep"
    manifest["fmriprep_generated_by"] = st.json(fmriprep / "dataset_description.json").get("GeneratedBy")
    manifest["t1_filter"] = st.json(st.sra / "code/fmriprep_config.json").get("t1w")
    manifest["reconstruction_context"] = {
        "subject_wrapper": "--participant_label" in st.read(st.sra / "code/fmriprep.sh"),
        "shared_freesurfer": "--fs-subjects-dir" in st.read(st.sra / "code/fmriprep.sh"),
        "wave2_baseline_index": "baseline" in st.read(st.sra / "code/index_wave2_fmriprep.py"),
    }
    current = st.read(st.wmh / "code/truenet_all.sh")
    history = git(st.wmh, "show", HISTORY + ":code/truenet_all.sh") or ""
    manifest["historical_script_commit"] = HISTORY if history else None
    manifest["rule_supported"] = {
        "ses-01": rule(history, "01") or rule(current, "01"),
        "ses-02": rule(current, "02"),
    }
    preprocess = st.read(st.wmh / "code/preprocess.sh")
    manifest["cross_visit_t1_possible"] = "ses-01" in preprocess and "ses=02" in preprocess
    ids = re.findall(r"\$sub\s+-eq\s+(\d+)", preprocess)
    for sub in ids:
        st.aux["ses-02"].add("sub-" + sub)


def finish(st, code, final):
    data = st.manifest
    data.update(
        exit_code=code,
        fingerprints=st.files,
        output=str(final),
        cwd=os.getcwd(),
        command=shlex.join([sys.executable, "-B", str(HERE), *sys.argv[1:]]),
    )
    data["outputs"] = ["run_manifest.json", "README.md"] + sorted(
        str(p.relative_to(st.out)) for p in st.out.rglob("*") if p.is_file()
    )
    (st.out / "run_manifest.json").write_text(
        json.dumps(data, indent=2, sort_keys=True, default=str) + "\n"
    )
    (st.out / "README.md").write_text(
        f"""# Private RF1 structural audit v1

Exit {code}. Output directory `{final}`. See report.md and review/CHECKLIST.md.
Review paste_back.txt for aggregate feedback. If a github/ preview is ready,
only its seven generated files are intended for the public results commit.
All other material, including the log, commands and reviewer key, is restricted.

Python {sys.version.split()[0]} with {data['dependencies']}.
Input revisions and edits are in run_manifest.json under repositories.
Code revision `{data['repositories']['code']['commit']}`.
SRA revision `{data['repositories']['sra']['commit']}`.
WMH revision `{data['repositories']['wmh']['commit']}`.

Repeat into a new directory after confirming the input fingerprints.

```bash
cd {shlex.quote(os.getcwd())}
{data['command']}
```
"""
    )


def main():
    os.umask(0o077)
    try:
        args, cfg = parse()
        dest = private_output(args.output_root, cfg)
        if (
            args.action
            in ("publish", "diagnose", "gaps", "recover-fs", "blind", "blind-pack", "blind-score")
            or args.prepare_github
        ):
            import fcntl
            from structural_phenotypes.publish import READY, diagnose, mark_ready, publish

            # Hold the lock through the run or push so concurrent shells cannot
            # replace the selected preview. The process releases it on exit.
            # Use a writable file for exclusive locking on network home directories.
            lock = os.open(dest / ".structural.lock", os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW, 0o600)
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                raise ValueError("Another run or publication is using this output directory.") from None
            if args.action in ("blind", "blind-pack", "blind-score", "recover-fs"):
                for key in (
                    "OMP_NUM_THREADS",
                    "OPENBLAS_NUM_THREADS",
                    "MKL_NUM_THREADS",
                    "NUMEXPR_NUM_THREADS",
                ):
                    os.environ[key] = "1"
                if args.action == "recover-fs":
                    from structural_phenotypes.recovery import recover

                    return recover(args, cfg, dest, git(HERE.parents[1], "rev-parse", "HEAD"))
                from structural_phenotypes.blind import build, pack, score

                if args.action == "blind-score":
                    return score(dest, args.ratings)
                if args.action == "blind-pack":
                    return pack(dest, args.packet, args.ssh_host or "linux2")
                return build(dest, args.sublist, args.include_provisional, args.count or 20)
            if args.action == "gaps":
                from structural_phenotypes.gaps import run_gaps

                return run_gaps(args, cfg, dest)
            if args.action == "diagnose":
                diagnose(HERE.parents[1], dest, push=args.publish, inspect_masks=args.inspect_masks)
                return 0
            if args.action == "publish":
                publish(HERE.parents[1], dest)
                return 0
            (dest / READY).unlink(missing_ok=True)
        env = setup(cfg, dest)
    except Exception as exc:
        print("Command stopped.", exc, file=sys.stderr)
        return 2
    if args.action == "preflight":
        print(json.dumps(env, indent=2))
        print("Private output is writable. Missing components will be reported as unknown.")
        return 0
    stage = Path(tempfile.mkdtemp(prefix=".pending-", dir=dest))
    final = dest / (
        "structural-v1-" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "-" + stage.name[9:]
    )
    logging.basicConfig(
        filename=stage / "diagnostic.log", level=logging.INFO, format="%(asctime)s %(message)s"
    )
    logging.captureWarnings(True)
    logging.getLogger("matplotlib").setLevel(logging.WARNING)
    try:
        for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
            os.environ[key] = "1"
        os.environ.update(MPLBACKEND="Agg", MPLCONFIGDIR=str(stage / ".mpl"))
        from structural_phenotypes.inventory import inventory
        from structural_phenotypes.anatomy import anatomy
        from structural_phenotypes.wmh import wmh
        from structural_phenotypes.report import report

        st = Study(cfg, stage)
        st.manifest = env
        if args.config:
            st.fingerprint(args.config)
        st.unknown = {k for k, v in env["paths"].items() if not v["readable"]}
        for name, action in [
            ("Checking source evidence", evidence),
            ("Inventorying structural scans", inventory),
            ("Checking reconstructions", anatomy),
            ("Verifying WMH volumes", wmh),
        ]:
            print(name, flush=True)
            logging.info(name)
            action(st)
        if not st.people:
            raise ValueError("No inventory could be established. Check permissions and source layouts.")
        print("Preparing QC and reports", flush=True)
        code = report(st, prepare_github=args.prepare_github)
        finish(st, code, final)
        logging.info("Finished with exit %d", code)
        logging.shutdown()
        stage.rename(final)
        print("Private run:", final)
        print("Private aggregate:", final / "paste_back.txt")
        if "github" in st.manifest:
            mark_ready(final)
            print("Preview for public GitHub release:", final / "github")
            print((final / "github/README.md").read_text().splitlines()[2])
            print("After review, publish with: bash code/run_structural.sh publish")
        elif args.prepare_github:
            print("No GitHub preview:", st.manifest.get("preview_error", "see private log"))
        if code == 3:
            print("Completed with incomplete coverage. See the private report.md.")
        return code
    except Exception:
        logging.exception("Fatal run error")
        print("Run failed. See private diagnostic log in", stage, file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
