"""Explicit, file-limited publication of one completed structural run."""

from __future__ import annotations

import csv
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import tempfile

from .core import sha
from .inventory import source_exclusions
from .release import FILES, QC, VISIT, valid_key

READY = "structural-ready.json"
DEST = "results/structural"
PATHS = tuple(f"{DEST}/{name}" for name in FILES)
WORKFLOW = ("code/structural_phenotypes", "code/run_structural.sh")
MESSAGE = "Publish RF1 structural visit candidates and technical QC"
ORIGIN = re.compile(
    r"(?:https://github\.com/|git@github\.com:|ssh://git@github\.com/)DVS-Lab/rf1-wmh(?:\.git)?/?", re.I
)


def mark_ready(run):
    """Publish selection is explicit. Never search older runs after a failed attempt."""
    with tempfile.NamedTemporaryFile(dir=run.parent, mode="w", delete=False) as f:
        json.dump(dict(run=run.name, manifest=sha(run / "run_manifest.json")), f)
    Path(f.name).replace(run.parent / READY)


def verify_policy(data, payload):
    settings = data["settings"]
    if data.get("source_policy") != "directories checked" or "source_policy" in data["unknown"]:
        raise ValueError("Source exclusions were unavailable. Rerun after restoring access.")
    excluded = source_exclusions(settings["exclusions_root"])
    keys = set()
    for file, fields in (("visits.tsv", VISIT), ("qc.tsv", QC)):
        rows = csv.DictReader(io.StringIO(payload[f"{DEST}/{file}"].decode("utf-8")), delimiter="\t")
        if rows.fieldnames != list(fields):
            raise ValueError("Unexpected public columns")
        for r in rows:
            sub, ses = r["subject"], r["session"]
            if not valid_key(sub, ses) or sub in excluded:
                raise ValueError("Release eligibility changed. Rerun the audit.")
            if file == "visits.tsv":
                if (sub, ses) in keys or not (Path(settings["sra_root"]) / "bids" / sub / ses).is_dir():
                    raise ValueError("Visit inventory changed. Rerun the audit.")
                keys.add((sub, ses))
            elif (sub, ses) not in keys:
                raise ValueError("Unknown QC visit")
    if not keys:
        raise ValueError("Empty release")


def load_ready(dest):
    receipt = dest / READY
    if not receipt.is_file() or receipt.is_symlink():
        raise ValueError("No completed preview. Run bash code/run_structural.sh first.")
    ready = json.loads(receipt.read_text())
    if not re.fullmatch(r"structural-v1-[0-9]{8}T[0-9]{6}Z-[a-zA-Z0-9_-]+", ready["run"]):
        raise ValueError("Invalid run selection")
    run = dest / ready["run"]
    manifest = run / "run_manifest.json"
    if run.is_symlink() or manifest.is_symlink() or sha(manifest) != ready["manifest"]:
        raise ValueError("Run manifest changed. Rerun before publishing.")
    data = json.loads(manifest.read_text())
    if data["exit_code"] not in (0, 3) or data["output"] != str(run) or set(data["github"]) != set(FILES):
        raise ValueError("Invalid public preview")
    payload = {}
    for name in FILES:
        p = run / "github" / name
        if p.resolve() != p or not p.is_file():
            raise ValueError("Missing or linked preview file")
        content = p.read_bytes()
        if hashlib.sha256(content).hexdigest() != data["github"][name]:
            raise ValueError("Preview changed after generation. Rerun the audit.")
        payload[f"{DEST}/{name}"] = content
    verify_policy(data, payload)
    return data, payload


def publish(repo, dest):
    """Only the enumerated blobs may differ from the last fetched main."""
    data, payload = load_ready(dest)
    print("Selected preview:", Path(data["output"]) / "github", flush=True)
    base = data["repositories"]["code"]["commit"]
    if not base or not re.fullmatch("[a-f0-9]{40}", base):
        raise ValueError("Missing run revision")

    def git(*args, binary=False):
        res = subprocess.run(["git", "-C", str(repo), *args], check=True, stdout=subprocess.PIPE)
        return res.stdout if binary else res.stdout.decode().strip()

    if git("branch", "--show-current") != "main":
        raise ValueError("Publish from main only.")
    for flags in ((), ("--push",)):
        url = git("remote", "get-url", "--all", *flags, "origin")
        if not ORIGIN.fullmatch(url):
            raise ValueError("Expected exactly one DVS-Lab/rf1-wmh GitHub origin.")
    if git("status", "--porcelain", "--", *WORKFLOW):
        raise ValueError("Local workflow edits. Preserve them before publishing.")
    if git("log", "-1", "--format=%H", "--", *WORKFLOW) != data["workflow_revision"]:
        raise ValueError("Workflow changed. Pull and rerun.")
    for path in PATHS:
        p = repo / path
        if p.resolve() != p or (p.exists() and not p.is_file()):
            raise ValueError("Unsafe results destination")
    if git("status", "--porcelain", "--untracked-files=all", "--", *PATHS):
        raise ValueError("Local edits in managed results. Review git status first.")
    if git("ls-files", "--others", "--ignored", "--exclude-standard", "--", *PATHS):
        raise ValueError("An ignored file occupies a results path.")

    git("fetch", "--no-tags", "origin", "refs/heads/main")
    remote = git("rev-parse", "FETCH_HEAD")
    head = git("rev-parse", "HEAD")
    if head == base:
        if remote != base:
            raise ValueError("Remote main changed. Check local edits, fast-forward and rerun.")
        print("Preparing the reviewed public files in", DEST, flush=True)
        for path, content in payload.items():
            p = repo / path
            p.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(dir=p.parent, delete=False) as tmp:
                tmp.write(content)
            Path(tmp.name).replace(p)
        git("add", "--", *PATHS)
        if not git("diff", "--cached", "--name-only", "--", *PATHS):
            print("Public results already match origin/main.")
            return
        git("commit", "--only", "-m", MESSAGE, "--", *PATHS)
        head = git("rev-parse", "HEAD")

    # Includes the retry case after an interrupted push. Never send prior local
    # commits, other staged paths, extra parents, filters or unexpected hook edits.
    if (
        remote not in (head, base)
        or git("show", "-s", "--format=%P", head) != base
        or git("show", "-s", "--format=%B", head) != MESSAGE
        or not set(git("diff", "--no-renames", "--name-only", base, head).splitlines()) <= set(PATHS)
    ):
        raise ValueError("Unexpected Git history. Inspect git status and git log before publishing.")
    for path, content in payload.items():
        if git("cat-file", "blob", f"{head}:{path}", binary=True) != content:
            raise ValueError("Committed files differ from the preview. Push stopped.")
    if remote != head:
        verify_policy(data, payload)
        git("push", "--no-follow-tags", "--recurse-submodules=no", "origin", head + ":refs/heads/main")
    if git("ls-remote", "origin", "refs/heads/main").split()[0] != head:
        raise ValueError("Could not confirm the remote commit. Inspect origin/main.")
    print("Verified public results on origin/main at", head)
