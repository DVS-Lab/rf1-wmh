"""Exercise the public boundary with invented visits and disposable, local-only Git remotes."""

import csv
from contextlib import redirect_stdout
import io
from pathlib import Path
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from fixtures import fixture, scan, write

MODULE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(MODULE.parent))

from structural_phenotypes import publish, release
from structural_phenotypes.core import Study, sha, write_table
from structural_phenotypes.inventory import inventory
from structural_phenotypes.qc import project


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


class PublicFields(unittest.TestCase):
    def test_key_and_numeric_domains(self):
        self.assertTrue(release.valid_key("sub-00041", "ses-02"))
        for sub, ses in [("sub-Alice", "ses-01"), ("sub-00041", "ses-20250112"), ("sub-041", "ses-01")]:
            self.assertFalse(release.valid_key(sub, ses))
        for value in ("=private", True, -1, float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                release.numeric(value)
        self.assertEqual(release.version("freesurfer-test-7.4.1-private-build"), "7.4.1")
        self.assertEqual(release.version("private-host"), "")
        self.assertEqual(release.version("private-host-01.02.03"), "")
        self.assertEqual(release.version("deepwmh_v1.0.1.sif"), "1.0.1")

    def test_inaccessible_exclusions_disable_preview(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            st = Study(dict(sra_root=str(root), wmh_root=str(root)), root)
            st.unknown.add("source_policy")
            with self.assertRaisesRegex(ValueError, "Source exclusions"):
                release.prepare(st, [], [])
            self.assertFalse((root / "github").exists())

    def test_exclusions_collisions_and_ineligible_records(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            cfg = json.loads(fixture(root, complete=True).read_text())
            for sub in ("sub-00008", "sub-00009", "sub-FakeName"):
                scan(root / "sra", sub, "ses-01", "T1w")
            (root / "policy/Smith-SRA-00008").mkdir()
            st = Study(cfg, root)
            inventory(st)
            st.blocked.add("sub-00009")
            st.add("sub-00010", "ses-01", "flair_manifest")
            visits, status, _ = project(st)
            status[0]["technical_reason"] = "summary_only|PRIVATE|source_excluded"
            status[0]["recovery_evidence"] = "PRIVATE|/private/file|fs_orig_compared"
            _, public, qc = release.tables(st, visits, status)
            self.assertEqual(qc[0]["technical_flags"], "fs_orig_compared|summary_only")
            self.assertEqual([v["subject"] for v in public], ["sub-00007"])
            self.assertEqual({q["subject"] for q in qc}, {"sub-00007"})
            status[0]["first_failure"] = "PRIVATE"
            with self.assertRaisesRegex(ValueError, "Unexpected"):
                release.tables(st, visits, status)


@unittest.skipUnless(shutil.which("git") and shutil.which("bash"), "local Git and bash required")
class Publication(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.dest = self.root / "private"
        self.run = self.dest / "structural-v1-20000101T000000Z-synthetic"
        self.repo = self.root / "repo"
        self.remote = self.root / "remote.git"
        self.policy = self.root / "policy"
        self.policy.mkdir()
        self.repo.mkdir()
        self.dest.mkdir(mode=0o700)
        self.env = patch.dict(
            os.environ,
            dict(GIT_ALLOW_PROTOCOL="file", GIT_CONFIG_NOSYSTEM="1", GIT_CONFIG_GLOBAL=os.devnull),
        )
        self.env.start()
        self.addCleanup(self.env.stop)
        self.git("init", "-b", "main")
        self.git("config", "user.name", "Synthetic test")
        self.git("config", "user.email", "tests@example.invalid")
        shutil.copy2(MODULE.parents[1] / ".gitignore", self.repo / ".gitignore")
        write(self.repo / "code/run_structural.sh", "placeholder")
        self.git("add", "--", ".gitignore", "code/run_structural.sh")
        self.git("commit", "-m", "Fixture")
        self.base = self.git("rev-parse", "HEAD")
        self.git("init", "--bare", "-b", "main", str(self.remote))
        self.git("remote", "add", "origin", str(self.remote))
        self.git("push", "origin", "main")
        self.local_origin = re.compile(re.escape(str(self.remote)))

    def git(self, *args):
        return subprocess.run(
            ["git", "-C", str(self.repo), *args], check=True, text=True, capture_output=True
        ).stdout.strip()

    def prepare(self):
        (self.root / "bids/sub-00007/ses-01").mkdir(parents=True)
        folder = self.run / "github"
        (folder / "figures").mkdir(parents=True)
        item = dict(subject="sub-00007", session="ses-01")
        write_table(folder / "visits.tsv", [item], release.VISIT)
        write_table(folder / "qc.tsv", [item], release.QC)
        for f in release.FILES:
            if not (folder / f).exists():
                write(folder / f, "synthetic\n")
        data = dict(
            output=str(self.run),
            exit_code=3,
            github={f: sha(folder / f) for f in release.FILES},
            settings=dict(exclusions_root=str(self.policy), sra_root=str(self.root)),
            unknown=[],
            source_policy="directories checked",
            repositories=dict(code=dict(commit=self.base)),
            workflow_revision=self.base,
        )
        write(self.run / "run_manifest.json", json.dumps(data))
        publish.mark_ready(self.run)

    def local_push(self):
        with patch.object(publish, "ORIGIN", self.local_origin):
            publish.publish(self.repo, self.dest)

    def test_concurrent_publisher_stops_before_selection(self):
        import fcntl

        with (self.dest / ".structural.lock").open("w") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            proc = subprocess.run(
                [sys.executable, "-B", str(MODULE), "publish", "--output-root", str(self.dest)],
                cwd=self.repo,
                capture_output=True,
                text=True,
                timeout=30,
            )
            self.assertEqual(proc.returncode, 2)
            self.assertIn("Another run or publication", proc.stderr)

    def test_new_remote_commit_blocks_stale_publication(self):
        self.prepare()
        self.git("commit", "--allow-empty", "-m", "Upstream edit")
        self.git("push", "origin", "main")
        self.git("switch", "-c", "previous", self.base)
        self.git("branch", "-m", "main", "advanced")
        self.git("branch", "-m", "main")
        with self.assertRaisesRegex(ValueError, "Remote main changed"):
            self.local_push()
        self.assertFalse((self.repo / "results").exists())

    def test_private_extras_ignored(self):
        p = write(self.repo / publish.DEST / "figures/overlay.png", "never stage")
        self.assertEqual(self.git("check-ignore", str(p)), str(p))

    def test_modified_preview_and_missing_receipt(self):
        with self.assertRaisesRegex(ValueError, "No completed preview"):
            publish.load_ready(self.dest)
        self.prepare()
        write(self.run / "github/visits.tsv", "private")
        with self.assertRaisesRegex(ValueError, "Preview changed"):
            publish.load_ready(self.dest)
        write(self.run / "run_manifest.json", "{}")
        with self.assertRaisesRegex(ValueError, "manifest changed"):
            publish.load_ready(self.dest)

    def test_policy_rechecked(self):
        self.prepare()
        hold = self.policy / "Smith-SRA-00007"
        hold.mkdir()
        with self.assertRaisesRegex(ValueError, "eligibility changed"):
            self.local_push()
        self.policy.rename(self.root / "unavailable")
        with self.assertRaises(OSError):
            self.local_push()
        self.assertFalse((self.repo / "results").exists())

    def test_wrong_remote_and_branch(self):
        self.prepare()
        with self.assertRaisesRegex(ValueError, "GitHub origin"):
            publish.publish(self.repo, self.dest)
        self.git("switch", "-c", "other")
        with self.assertRaisesRegex(ValueError, "main only"):
            self.local_push()

    def test_unpushed_history_and_destination_links(self):
        self.prepare()
        link = self.repo / "results"
        link.symlink_to(self.dest, target_is_directory=True)
        with self.assertRaisesRegex(ValueError, "Unsafe"):
            self.local_push()
        link.unlink()
        self.git("commit", "--allow-empty", "-m", "Unrelated local commit")
        with self.assertRaisesRegex(ValueError, "history"):
            self.local_push()
        self.assertEqual(self.git("rev-parse", "origin/main"), self.base)

    def test_edited_target(self):
        self.prepare()
        p = write(self.repo / publish.PATHS[0], "preserve")
        with self.assertRaisesRegex(ValueError, "Local edits"):
            self.local_push()
        self.assertEqual(p.read_text(), "preserve")

    def test_only_reviewed_files_and_safe_retry(self):
        self.prepare()
        write(self.run / "github/private.log", "PRIVATE")
        write(self.repo / "private.tsv", "PRIVATE")
        self.git("add", "--", "private.tsv")
        self.local_push()
        head = self.git("rev-parse", "HEAD")
        self.assertEqual(
            set(self.git("diff", "--name-only", self.base, head).splitlines()), set(publish.PATHS)
        )
        self.assertEqual(self.git("diff", "--cached", "--name-only"), "private.tsv")
        self.assertFalse((self.repo / publish.DEST / "private.log").exists())
        self.local_push()
        self.assertEqual(self.git("rev-parse", "HEAD"), head)
        self.assertEqual(self.git("ls-remote", "origin", "refs/heads/main").split()[0], head)

    def prepare_diagnostic(self):
        self.prepare()
        self.local_push()
        self.source = self.git("rev-parse", "HEAD")
        # The audit and its seven-file release preceded the diagnostic code.
        write(self.repo / "code/run_structural.sh", "new workflow")
        self.git("add", "code/run_structural.sh")
        self.git("commit", "-m", "Add diagnostic")
        self.git("push", "origin", "main")
        write(
            self.run / "wmh_candidates.tsv",
            "subject\tsession\tvariant\tpath\n"
            "sub-00007\tses-01\tdeepwmh\t/private/file1\n"
            "sub-00007\tses-01\tdeepwmh\t/private/file1\n"
            "sub-00007\tses-01\tdeepwmh\t/private/file2\n"
            "sub-00007\tses-02\tdeepwmh\t/private/wrongvisit\n"
            "sub-00007\t\tmwsc\t/private/map\n"
            "sub-00007\tses-01\tukbb\t/private/map2\n"
            "sub-00007\tses-01\tukbb_wm\t\n"
            "sub-00008\tses-01\tmwsc\tPRIVATE\n",
        )
        write(
            self.run / "discrepancies.tsv",
            "target\treason\tdetail\n"
            "/private/file1\timage_check_failed\tgrid_mismatch\n"
            "/private/file2\timage_check_failed\tPRIVATE email@example.invalid\n"
            "/private/wrongvisit\timage_check_failed\tnonbinary\n"
            "/private/map\timage_check_failed\tnot_3d\n",
        )
        write(
            self.run / "anatomy.tsv",
            "subject\tclassification\nsub-00007\tunresolved\nsub-00007\tPRIVATE\nsub-00008\treused\n",
        )

    def local_diagnose(self, push=True):
        log = io.StringIO()
        with patch.object(publish, "ORIGIN", self.local_origin), redirect_stdout(log):
            publish.diagnose(self.repo, self.dest, push=push)
        return log.getvalue()

    def test_diagnostic_after_update_only_publishes_counts(self):
        self.prepare_diagnostic()
        before = self.git("rev-parse", "HEAD")
        path = self.repo / publish.DIAGNOSTIC
        write(self.repo / "local.tsv", "PRIVATE")
        self.git("add", "--", "local.tsv")
        preview = self.local_diagnose(push=False)
        self.assertFalse(path.exists())
        self.assertIn(self.source, preview)
        for label in (
            "DeepWMH files for released visits | 2",
            "DeepWMH image check failures | 2",
            "TrUE-Net maps | 2",
            "TrUE-Net maps without a unique session | 1",
            "FreeSurfer reconstructions | 2",
            "`grid_mismatch` | 1",
            "`other_private_error` | 1",
            "`unresolved` | 1",
            "`other` | 1",
        ):
            self.assertIn(label, preview)
        for text in ("sub-", "ses-", "PRIVATE", "/private", "@", "reused", "nonbinary", "not_3d"):
            self.assertNotIn(text, preview)
        self.local_diagnose()
        self.assertEqual(path.read_text().strip(), preview.strip())
        self.assertEqual(self.git("diff", "--name-only", before, "HEAD"), publish.DIAGNOSTIC)
        self.assertEqual(self.git("diff", "--cached", "--name-only"), "local.tsv")
        head = self.git("rev-parse", "HEAD")
        self.assertEqual(self.git("ls-remote", "origin", "refs/heads/main").split()[0], head)
        self.local_diagnose()
        self.assertEqual(self.git("rev-parse", "HEAD"), head)

    def test_diagnostic_checks_source_tables_and_exclusions(self):
        self.prepare_diagnostic()
        hold = self.policy / "Smith-SRA-00007"
        hold.mkdir()
        with self.assertRaisesRegex(ValueError, "eligibility changed"):
            self.local_diagnose()
        hold.rmdir()
        write(self.repo / publish.DEST / "qc.tsv", "different")
        self.git("commit", "-am", "Later results")
        self.git("push", "origin", "main")
        with self.assertRaisesRegex(ValueError, "does not match"):
            self.local_diagnose()
        self.assertFalse((self.repo / publish.DIAGNOSTIC).exists())

    def test_diagnostic_blocks_bad_tables_and_unrelated_history(self):
        self.prepare_diagnostic()
        self.git("commit", "--allow-empty", "-m", "Unrelated")
        with self.assertRaisesRegex(ValueError, "history"):
            self.local_diagnose()
        table = self.run / "anatomy.tsv"
        write(table, "subject\n")
        with self.assertRaisesRegex(ValueError, "columns"):
            self.local_diagnose()
        table.unlink()
        table.symlink_to(self.run / "wmh_candidates.tsv")
        with self.assertRaisesRegex(ValueError, "linked"):
            self.local_diagnose()
        self.assertFalse((self.repo / publish.DIAGNOSTIC).exists())

    def test_real_preview_and_publication(self):
        tmp = self.root / "dataset"
        config = fixture(tmp)
        scan(tmp / "sra", "sub-00011", "ses-01", "FLAIR")
        (tmp / "policy/Smith-SRA-00011").mkdir()
        sidecar = next((tmp / "sra/bids/sub-00007").rglob("*_T1w.json"))
        write(
            sidecar,
            json.dumps(dict(DeviceSerialNumber="PRIVATE", ProtocolName="PRIVATE", AgeAtScanYears=78)),
        )
        shutil.copytree(
            MODULE, self.repo / "code" / MODULE.name, ignore=shutil.ignore_patterns("__pycache__")
        )
        shutil.copy2(MODULE.parent / "run_structural.sh", self.repo / "code")
        self.git("add", "--", "code")
        self.git("commit", "-m", "Synthetic workflow")
        self.git("push", "origin", "main")
        env = {**os.environ, "RF1_STRUCTURAL_OUT": str(self.dest), "PIP_NO_INDEX": "1"}
        if sys.prefix != sys.base_prefix and (Path(sys.prefix) / "pyvenv.cfg").is_file():
            env["RF1_STRUCTURAL_VENV"] = sys.prefix
            cmd = ["bash", "code/run_structural.sh"]
        else:
            cmd = [
                sys.executable,
                "-B",
                "code/structural_phenotypes",
                "run",
                "--prepare-github",
                "--output-root",
                str(self.dest),
            ]
        proc = subprocess.run(
            [*cmd, "--config", str(config)],
            cwd=self.repo,
            env=env,
            text=True,
            capture_output=True,
            timeout=240,
        )
        self.assertEqual(proc.returncode, 3, proc.stdout + proc.stderr)
        data, files = publish.load_ready(self.dest)
        run = Path(data["output"])
        self.assertIn("PRIVATE", (run / "acquisitions.tsv").read_text())
        self.assertIn("policy_hold", (run / "visit_candidates.csv").read_text())
        self.assertFalse((self.repo / "results").exists())
        self.assertEqual(set(files), set(publish.PATHS))
        for content in files.values():
            for word in (
                b"PRIVATE",
                b"sub-00011",
                b"policy_hold",
                b"Smith-SRA-",
                b".nii.gz",
                b"reviewer",
                b"age_years",
                b"diagnostic.log",
                str(tmp).encode(),
            ):
                self.assertNotIn(word, content)
        self.local_push()
        public = self.repo / publish.DEST
        visits = read(public / "visits.tsv")
        self.assertEqual(len(visits), 4)
        self.assertEqual(float(visits[0]["deepwmh_mm3"]), 6.0)
        self.assertEqual(float(visits[1]["deepwmh_mm3"]), 0.0)
        self.assertFalse(visits[1]["hippo_bilat_mm3"])
        self.assertIn("failed_or_stale", (public / "qc.tsv").read_text())
        self.assertTrue(all(not r["wmh_global_mm3"] for r in visits))
        self.assertEqual({r["people"] for r in read(public / "coverage.tsv")}, {"3"})
        self.assertEqual(read(public / "agreement.tsv")[0]["paired"], "1")
        self.assertTrue(all(r["visual_qc"] == "unreviewed" for r in read(public / "qc.tsv")))
        for fig in (public / "figures").glob("*.png"):
            self.assertTrue(fig.read_bytes().startswith(b"\x89PNG"))

        cli = cmd if cmd[0] == "bash" else cmd[:3]
        options = [] if cmd[0] == "bash" else ["--output-root", str(self.dest)]
        proc = subprocess.run(
            [*cli, "diagnose", *options], cwd=self.repo, env=env, text=True, capture_output=True, timeout=60
        )
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertIn("3 people and 4 visits", proc.stdout)
        self.assertNotIn("PRIVATE", proc.stdout)
        self.assertFalse((self.repo / publish.DIAGNOSTIC).exists())
        self.local_diagnose()
        self.assertEqual((self.repo / publish.DIAGNOSTIC).read_text().strip(), proc.stdout.strip())
        extended = subprocess.run(
            [*cli, "diagnose", "--inspect-masks", *options],
            cwd=self.repo,
            env=env,
            text=True,
            capture_output=True,
            timeout=60,
        )
        self.assertEqual(extended.returncode, 0, extended.stderr)
        self.assertIn("Exactly binary after scaling | 3", extended.stdout)
        self.assertIn("All three statistics files present | 1", extended.stdout)
        self.assertNotIn("sub-", extended.stdout)
        self.assertNotIn("PRIVATE", extended.stdout)
        with patch.object(publish, "ORIGIN", self.local_origin), redirect_stdout(io.StringIO()):
            publish.diagnose(self.repo, self.dest, push=True, inspect_masks=True)
        self.assertEqual(self.git("diff", "--name-only", "HEAD^", "HEAD"), publish.DIAGNOSTIC)
        self.assertEqual((self.repo / publish.DIAGNOSTIC).read_text().strip(), extended.stdout.strip())
