"""Blinded comparison uses only generated phantoms and the real inventory and QC logic."""

from contextlib import redirect_stdout
import csv
import io
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
import zipfile
from unittest.mock import patch

import nibabel as nib
import numpy as np
from PIL import Image

from fixtures import fixture, write, scan, nii

MODULE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(MODULE.parent))
from structural_phenotypes import blind, publish, release
from structural_phenotypes.core import Study, sha, write_table
from structural_phenotypes.inventory import inventory, export_inventory
from structural_phenotypes.qc import project
from structural_phenotypes.wmh import wmh


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def prepare(root, historical=True, ambiguous=False, flip=False, conflict=False):
    cfg = json.loads(fixture(root, complete=True).read_text())
    cfg.update(older_from=None, seed=4517)
    base = root / "wmh/derivatives"
    if historical:
        cfg["evidence"] = None
        shutil.move(base / "truenet-evaluate/sub-00007", base / "truenet-evaluate-archive/sub-00007")
        shutil.copyfile(
            base / "truenet-evaluate/truenet-summary_ses-01.tsv",
            base / "truenet-evaluate-archive/truenet-summary.tsv",
        )
    if flip:
        # LAS input and scaled uint8 endpoints reproduce the audited DeepWMH encoding.
        affine = np.diag([-1, 1, 3, 1])
        for p in [*base.rglob("*.nii.gz"), *root.glob("sra/bids/**/*FLAIR.nii.gz")]:
            values = nib.load(p).get_fdata()
            if "deepwmh" in p.parts:
                img = nib.Nifti1Image((255 * values).astype("uint8"), affine)
                img.header.set_xyzt_units("mm")
                img.header.set_slope_inter(1 / 255, 0)
                nib.save(img, p)
            else:
                nii(p, values, affine)
    if conflict:
        duplicate = base / "truenet-evaluate-second/sub-00007"
        shutil.copytree(base / "truenet-evaluate-archive/sub-00007", duplicate)
        p = next((duplicate / "mwsc").glob("*00007.nii.gz"))
        # Same burden, different location. Numeric agreement cannot select a mask.
        values = nib.load(p).get_fdata()
        values[21, 27, 17], values[22, 27, 17] = 0, 0.8
        nii(p, values)
    if ambiguous:
        scan(root / "sra", "sub-00007", "ses-02", "FLAIR", offset=3)
        shutil.copyfile(
            base / "truenet-evaluate/truenet-summary_ses-01.tsv",
            base / "truenet-evaluate/truenet-summary_ses-02.tsv",
        )
    dest = root / "private"
    dest.mkdir(mode=0o700)
    run = dest / "structural-v1-20000101T000000Z-synthetic"
    folder = run / "github"
    (folder / "figures").mkdir(parents=True)
    st = Study(cfg, run)
    st.manifest.update(rule_supported={}, settings=cfg)
    inventory(st)
    with patch("shutil.which", return_value=None):
        wmh(st)
    visits, status, _ = project(st)
    _, public, qc = release.tables(st, visits, status)
    write_table(folder / "visits.tsv", public, release.VISIT)
    write_table(folder / "qc.tsv", qc, release.QC)
    for name in release.FILES:
        if not (folder / name).exists():
            write(folder / name, "synthetic\n")
    write_table(run / "acquisitions.tsv", export_inventory(st))
    write_table(run / "wmh_candidates.tsv", st.lesions)
    write_table(run / "map_checks.tsv", st.map_checks)
    st.manifest.update(
        output=str(run),
        fingerprints=st.files,
        unknown=[],
        exit_code=3,
        github={name: sha(folder / name) for name in release.FILES},
    )
    write(run / "run_manifest.json", json.dumps(st.manifest))
    publish.mark_ready(run)
    write(root / "list", "00007\n")
    return run


class Packet(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.dest = self.root / "private"
        self.sublist = self.root / "list"
        self.quiet = io.StringIO()
        quiet = redirect_stdout(self.quiet)
        quiet.__enter__()
        self.addCleanup(quiet.__exit__, None, None, None)
        no_fsl = patch("shutil.which", return_value=None)
        no_fsl.start()
        self.addCleanup(no_fsl.stop)

    def build(self, provisional=True):
        before = set(self.dest.glob("blind-*/reader"))
        self.assertEqual(blind.build(self.dest, self.sublist, provisional, 20), 0)
        [reader] = set(self.dest.glob("blind-*/reader")) - before
        return reader.parent

    def test_verified_geometry_and_blinding(self):
        run = prepare(self.root, historical=False)
        before = {p: sha(p) for p in run.rglob("*") if p.is_file()}
        receipt = sha(self.dest / publish.READY)
        packet = self.build(False)
        reader = packet / "reader"
        key = json.loads((packet / "coordinator/key.json").read_text())
        [case] = key["cases"]
        self.assertFalse(case["provisional"])
        self.assertEqual(set(case["slots"].values()), set(blind.METHODS))
        self.assertEqual(packet.stat().st_mode & 0o077, 0)
        html = (reader / "index.html").read_text()
        for keyword in (
            *blind.METHODS,
            "sub-00007",
            "sub-",
            "ses-01",
            ".nii",
            "mm3",
            "key.json",
            str(self.root),
        ):
            self.assertNotIn(keyword, html.lower())
            self.assertNotIn(keyword, " ".join(str(p.relative_to(reader)) for p in reader.rglob("*")))
        self.assertNotIn("sub-00007", self.quiet.getvalue())
        self.assertEqual(len(list(reader.rglob("*.png"))), 64)
        images = reader / case["id"]
        gray = np.asarray(Image.open(images / "17.png"))
        overlay = np.asarray(Image.open(images / "17-o.png"))[:, :, 3]
        self.assertEqual(gray[63 - 27, 19], 255)
        self.assertFalse(np.asarray(Image.open(images / "14-o.png"))[:, :, 3].any())  # p=0.5
        bounds = dict(deepwmh=(19, 21), mwsc=(19, 22), mwsc_wm=(20, 22), ukbb=(19, 24), ukbb_wm=(20, 24))
        for code, tile in zip(blind.SLOTS, np.split(overlay, 5, axis=1)):
            start, stop = bounds[case["slots"][code]]
            expected = np.zeros_like(gray)
            expected[63 - 27, start:stop] = 255
            np.testing.assert_array_equal(tile, expected)
        self.assertNotEqual(packet, self.build(False))
        self.assertEqual(receipt, sha(self.dest / publish.READY))
        self.assertEqual(before, {p: sha(p) for p in run.rglob("*") if p.is_file()})

    def test_archived_opt_in_and_scoped_selection(self):
        prepare(self.root)
        with self.assertRaisesRegex(ValueError, "include-provisional"):
            self.build(False)
        write(self.sublist, "09999\n")
        with self.assertRaisesRegex(ValueError, "No eligible"):
            self.build()
        write(self.sublist, "sub-00007\n00007\n09999\n")
        folder = self.build() / "coordinator"
        [case] = json.loads((folder / "key.json").read_text())["cases"]
        self.assertTrue(case["provisional"])
        self.assertEqual(case["maps"]["deepwmh"][0]["lineage"], "verified")
        self.assertEqual(case["maps"]["mwsc_wm"][0]["mask_check"], "operation_matches")
        self.assertEqual(case["maps"]["ukbb"][0]["lineage"], "provisional")
        self.assertEqual(read(folder / "holds.tsv")[0]["subject"], "sub-09999")
        write(self.sublist, "00007,09999\n")
        with self.assertRaisesRegex(ValueError, "one per line"):
            self.build()

    def test_reorients_scaled_mask_and_flair_together(self):
        prepare(self.root, flip=True)
        packet = self.build()
        [case] = json.loads((packet / "coordinator/key.json").read_text())["cases"]
        images = packet / "reader" / case["id"]
        gray = np.asarray(Image.open(images / "17.png"))
        overlay = np.asarray(Image.open(images / "17-o.png"))[:, :, 3]
        idx = list(case["slots"].values()).index("deepwmh")
        tile = np.split(overlay, 5, axis=1)[idx]
        self.assertEqual(np.where(tile)[1].tolist(), [43, 44])
        self.assertTrue((gray[tile > 0] == 255).all())

    def test_equal_volume_different_position_holds(self):
        prepare(self.root, conflict=True)
        with self.assertRaisesRegex(ValueError, "No eligible"):
            self.build()
        self.assertIn(
            "Different spatial", read(next(self.dest.glob("blind-holds-*/holds.tsv")))[0]["reason"]
        )

    def test_cross_visit_ambiguity_holds(self):
        prepare(self.root, ambiguous=True)
        with self.assertRaisesRegex(ValueError, "No eligible"):
            self.build()
        self.assertFalse(list(self.dest.rglob("reader")))
        holds = read(next(self.dest.glob("blind-holds-*/holds.tsv")))
        self.assertIn("conflicting", holds[0]["reason"])

    def test_mask_changed_after_audit_and_current_exclusions(self):
        prepare(self.root)
        mask = next((self.root / "wmh/derivatives/truenet-evaluate-archive").rglob("*.nii.gz"))
        content = mask.read_bytes()
        mask.write_bytes(content[:-1] + b"x")
        with self.assertRaisesRegex(ValueError, "No eligible"):
            self.build()
        self.assertIn("digest", read(next(self.dest.glob("blind-holds-*/holds.tsv")))[0]["reason"])
        mask.write_bytes(content)
        (self.root / "policy/Smith-SRA-00007").mkdir()
        with self.assertRaisesRegex(ValueError, "eligibility"):
            self.build()

    def test_decode_only_complete_unchanged_packet(self):
        prepare(self.root)
        packet = self.build()
        folder = packet / "coordinator"
        key = folder / "key.json"
        [case] = json.loads(key.read_text())["cases"]
        items = {k: dict(rating="accept", reason="none") for k in blind.SLOTS}
        items["C"] = dict(rating="uncertain", reason="misses")
        items["D"] = dict(rating="fail", reason="spill")
        review = dict(
            packet=packet.name[6:],
            reviewer="R1",
            date="2026-01-13",
            complete=True,
            ratings={case["id"]: items},
        )
        path = self.root / "ratings.json"
        for change in (
            dict(complete=False),
            dict(reviewer="Name"),
            dict(ratings={}),
            dict(packet="../bad"),
            dict(ratings={case["id"]: {"A": items["A"]}}),
            dict(ratings={case["id"]: dict(items, C=dict(rating="fail", reason="none"))}),
        ):
            write(path, json.dumps(dict(review, **change)))
            with self.assertRaises(ValueError):
                blind.score(self.dest, path)
        write(path, json.dumps(review).replace('"R1"', '"R1", "reviewer": "R1"'))
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            blind.score(self.dest, path)
        self.assertFalse(list(folder.glob("scores-*")))
        write(path, json.dumps(review))
        self.assertEqual(blind.score(self.dest, path), 0)
        scores = next(folder.glob("scores-*"))
        decoded = read(scores / "decoded.tsv")
        self.assertEqual(len(decoded), 5)
        self.assertEqual({r["slot"]: r["method"] for r in decoded}, case["slots"])
        self.assertEqual({r["slot"] for r in decoded if r["second_review"] == "True"}, {"C", "D"})
        summary = read(scores / "summary.tsv")
        self.assertEqual(sum(int(r["accept"]) for r in summary), 3)
        self.assertEqual(sum(int(r["misses"]) for r in summary), 1)
        with (packet / "reader/index.html").open("a") as f:
            f.write("changed")
        with self.assertRaisesRegex(ValueError, "viewer changed"):
            blind.score(self.dest, path)
        with key.open("a") as f:
            f.write(" ")
        with self.assertRaisesRegex(ValueError, "changed packet key"):
            blind.score(self.dest, path)

    def test_pack_preserves_existing_viewer_and_excludes_private_files(self):
        prepare(self.root)
        packet = self.build()
        reader = packet / "reader"
        write(reader / "notes.tsv", "never export this")
        write(packet / "coordinator" / "scores.tsv", "private")
        before = {p: sha(p) for p in packet.rglob("*") if p.is_file()}
        self.assertEqual(blind.pack(self.dest, None, "reader@host.invalid"), 0)
        [archive] = packet.glob("rf1-reader-*.zip")
        self.assertEqual(archive.stat().st_mode & 0o777, 0o600)
        self.assertIn(sha(archive), self.quiet.getvalue())
        self.assertIn("reader@host.invalid:", self.quiet.getvalue())
        self.assertIn("--ratings -", self.quiet.getvalue())
        with zipfile.ZipFile(archive) as z:
            assets = [reader / "index.html", *reader.rglob("*.png")]
            self.assertEqual(len(z.namelist()), len(assets))
            for asset in assets:
                member = archive.stem + "/" + asset.relative_to(reader).as_posix()
                self.assertEqual(z.read(member), asset.read_bytes())
                self.assertEqual(z.getinfo(member).date_time, (1980, 1, 1, 0, 0, 0))
        self.assertEqual(blind.pack(self.dest, packet.name, "linux2"), 0)
        self.assertEqual(before, {p: sha(p) for p in before})
        self.assertFalse(list(self.dest.glob("*/.packing-*")))

    def test_pack_rejects_changed_packet_and_new_exclusions(self):
        prepare(self.root)
        packet = self.build()
        excluded = self.root / "policy/Smith-SRA-00007"
        excluded.mkdir()
        with self.assertRaisesRegex(ValueError, "Exclusions"):
            blind.pack(self.dest, None, "linux2")
        excluded.rmdir()
        write(next((packet / "reader").rglob("*.png")), "different")
        with self.assertRaisesRegex(ValueError, "images or viewer changed"):
            blind.pack(self.dest, None, "linux2")
        self.assertFalse(list(packet.rglob("*.zip")))
        self.assertFalse(list(packet.glob(".packing-*")))

    def test_pack_never_guesses_between_packets_or_runs_shell_input(self):
        prepare(self.root)
        one = self.build()
        two = self.build()
        for selection, host in [
            (None, "linux2"),
            ("../key.json", "linux2"),
            (one.name, "-oProxyCommand"),
            (one.name, "example; echo anything"),
        ]:
            with self.assertRaises(ValueError):
                blind.pack(self.dest, selection, host)
        self.assertFalse(list(self.dest.rglob("*.zip")))
        self.assertEqual(blind.pack(self.dest, one.name[6:], "linux2"), 0)
        self.assertEqual(len(list(one.glob("*.zip"))), 1)
        self.assertFalse(list(two.glob("*.zip")))

    def test_cli_exports_one_packet_and_scores_json_from_stdin(self):
        prepare(self.root)
        packet = self.build()
        args = [sys.executable, "-B", str(MODULE)]
        options = ["--output-root", str(self.dest), "--config", str(self.root / "config.json")]
        for extra in (["--publish"], ["--execute"], ["--include-provisional"]):
            rejected = subprocess.run(args + ["blind-pack"] + options + extra, capture_output=True)
            self.assertEqual(rejected.returncode, 2)
        res = subprocess.run(
            args + ["blind-pack", *options, "--ssh-host", "reader@host.invalid"],
            capture_output=True,
            text=True,
        )
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("scp reader@host.invalid:", res.stdout)
        self.assertIn("shasum -a 256 -c -", res.stdout)
        self.assertNotIn("sub-00007", res.stdout)
        self.assertNotIn("key.json", res.stdout)
        [case] = json.loads((packet / "coordinator/key.json").read_text())["cases"]
        items = {slot: dict(rating="accept", reason="none") for slot in blind.SLOTS}
        review = dict(packet=packet.name[6:], reviewer="R1", date="2026-01-13", ratings={case["id"]: items})
        for complete, rc in [(False, 2), (True, 0)]:
            result = subprocess.run(
                args + ["blind-score", *options, "--ratings", "-"],
                input=json.dumps(dict(review, complete=complete)),
                capture_output=True,
                text=True,
            )
            self.assertEqual(result.returncode, rc, result.stderr)
        [decoded] = list(packet.glob("coordinator/scores-*/decoded.tsv"))
        self.assertEqual(len(read(decoded)), 5)

    def test_cli_uses_private_destination_and_rejects_publish(self):
        prepare(self.root)
        args = [
            sys.executable,
            "-B",
            str(MODULE),
            "blind",
            "--output-root",
            str(self.dest),
            "--sublist",
            str(self.sublist),
            "--include-provisional",
            "--config",
            str(self.root / "config.json"),
        ]
        for flag in (["--publish"], ["--count", "0"], ["--execute"], ["--ratings", "x"]):
            self.assertEqual(subprocess.run(args + flag, capture_output=True).returncode, 2)
        result = subprocess.run(args, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("/reader/index.html", result.stdout)
        self.assertNotIn("sub-00007", result.stdout)


class Sampling(unittest.TestCase):
    def test_balanced_reproducible_selection_keeps_targeted_draws_separate(self):
        pool = [
            dict(subject=i, burden=i, spread=i, zero=i == 1, flair=dict(protocol=i % 3)) for i in range(39)
        ]
        queue = blind.sampling_order(pool, 20, 4517)
        self.assertEqual(queue, blind.sampling_order(pool, 20, 4517))
        self.assertEqual(len({r["subject"] for r, _ in queue}), 39)
        self.assertEqual([r["subject"] for r, s in queue if s == "targeted"], [1, 38, 37, 36, 35])
        for band in ("low", "middle", "high"):
            self.assertEqual(sum(r["band"] == band for r, s in queue[:20] if s == "stratified"), 5)
        self.assertEqual({s for r, s in blind.sampling_order(pool, 40, 4517)}, {"all"})

    def test_anisotropic_aspect_and_inner_edges(self):
        mask = np.ones((4, 3), dtype=bool)
        self.assertEqual(int(blind.edge(mask).sum()), 10)
        labels = {m: np.zeros((6, 4, 3), dtype=bool) for m in blind.METHODS}
        with tempfile.TemporaryDirectory() as tmp:
            info = blind.render(
                Path(tmp) / "a", np.arange(72).reshape(6, 4, 3), (1, 2, 3), labels, blind.METHODS
            )
        self.assertEqual(info, dict(id="a", n=3, aspect=0.75, peak=None, diff=None, clear=1))
