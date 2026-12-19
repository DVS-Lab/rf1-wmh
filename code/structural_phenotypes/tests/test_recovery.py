"""Private recovery uses fabricated reconstructions, source trees and lookup tables."""

from contextlib import redirect_stdout
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import nibabel as nib
import numpy as np

from fixtures import fixture, nii, phantom, reconstruction, scan, write
from test_blind import prepare, read

MODULE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(MODULE.parent))
from structural_phenotypes import recovery, fs_sources
from structural_phenotypes.core import ANAT, sidecar, sha

SUB = "sub-00007"


class Recovery(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.cfg = dict(json.loads(fixture(self.root, complete=True).read_text()), lut=None)
        self.sra = self.root / "sra"
        self.fs = self.sra / "derivatives/freesurfer" / SUB
        self.log = self.fs / "scripts/recon-all.log"
        self.lut = self.fs.parent / "FreeSurferColorLUT.txt"
        self.t1 = next(self.sra.glob("bids/**/*_T1w.nii.gz"))
        self.fm = self.sra / "derivatives/fmriprep" / SUB / "anat"
        self.sublist = write(self.root / "list", "00007\n")
        self.dest = self.root / "private"
        self.dest.mkdir(mode=0o700)
        env = patch.dict(
            os.environ, FREESURFER_HOME=str(self.root / "absent"), FMRIPREP_IMAGE=str(self.root / "none")
        )
        env.start()
        self.addCleanup(env.stop)

    def run_table(self):
        args = SimpleNamespace(sublist=self.sublist, ssh_host=None)
        before = set(self.dest.iterdir())
        with redirect_stdout(io.StringIO()):
            self.assertEqual(recovery.recover(args, self.cfg, self.dest, "test"), 0)
        (self.run_dir,) = set(self.dest.iterdir()) - before
        self.table = read(self.run_dir / "preliminary.tsv")
        return self.table[0]

    def unknown(self):
        write(self.log, "recon-all -s sub-00007 -i /scratch/reference.nii.gz\nfinished without error\n")

    def original(self, arr, index=1):
        p = self.fs / f"mri/orig/{index:03d}.mgz"
        p.parent.mkdir(parents=True, exist_ok=True)
        nib.save(nib.MGHImage(np.asarray(arr, dtype="float32"), np.diag([1, 1, 3, 1])), p)
        return p

    def reference(self, *raw, offset=10):
        native = nii(self.fm / f"{SUB}_desc-preproc_T1w.nii.gz", phantom() + offset)
        refs = ["bids:raw:" + r.relative_to(self.sra / "bids").as_posix() for r in raw]
        write(sidecar(native), json.dumps(dict(Sources=refs)))
        return native

    def test_one_row_per_eligible_person_with_partial_cases(self):
        write(self.sublist, "# private\nsub-00007\n00007\n00008\n00009\n")
        (self.root / "policy/Smith-SRA-00009").mkdir()
        for other in ("sub-00009", "sub-00010"):
            t1 = scan(self.sra, other, "ses-01", "T1w")
            reconstruction(self.sra, other, [t1])
        row = self.run_table()
        self.assertEqual([x["subject"] for x in self.table], [SUB, "sub-00008"])
        self.assertEqual(row["fs_status"], "complete_candidate")
        self.assertEqual(row["visit_confidence"], "verified")
        self.assertEqual(row["verified_visit"], "ses-01")
        self.assertFalse(row["suggested_visit"])
        self.assertEqual(row["visual_qc"], "unreviewed")
        self.assertEqual(row["hippocampal_lut"], "checked_local")
        self.assertEqual([float(row[k]) for k in ANAT], [3260.5, 3450, 6710.5, 1440, 1440, 2880, 1450000])
        self.assertEqual(self.table[1]["fs_status"], "no_record")
        self.assertFalse(any(self.table[1][k] for k in ANAT))
        for name in ("run_manifest.json", "sources.tsv", "reconstructions.tsv"):
            text = (self.run_dir / name).read_text()
            self.assertNotIn("sub-00009", text)
            self.assertNotIn("sub-00010", text)
        self.assertNotIn(SUB, (self.run_dir / "summary.txt").read_text())
        aggregate = (self.run_dir / "paste_back.txt").read_text()
        self.assertNotIn(SUB, aggregate)
        self.assertEqual(aggregate.count("suppressed"), 6)
        self.assertIn("Verified visit = 10", recovery.aggregate([row] * 10))
        self.assertNotIn(str(self.root), (self.run_dir / "preliminary.tsv").read_text())

    def test_single_available_does_not_make_a_verified_visit(self):
        self.unknown()
        self.original(phantom() + 10)
        self.lut.unlink()
        row = self.run_table()
        self.assertEqual(row["visit_confidence"], "single_available")
        self.assertEqual(row["suggested_visit"], "ses-01")
        self.assertFalse(row["verified_visit"])
        self.assertEqual(row["hippocampal_lut"], "unavailable")
        self.assertEqual(row["hippo_bilat_mm3"], "6710.5")
        self.assertEqual(row["deepwmh_snapshot"], "no_snapshot")
        self.assertFalse(row["deepwmh_ses01_mm3"])
        scan(self.sra, SUB, "ses-02", "T1w", offset=3)
        row = self.run_table()
        self.assertEqual(row["visit_confidence"], "ambiguous")
        self.assertFalse(row["suggested_visit"] or row["verified_visit"])

    def test_native_sources_can_suggest_or_support_but_cannot_verify(self):
        self.unknown()
        followup = scan(self.sra, SUB, "ses-02", "T1w", offset=3)
        self.reference(followup)
        self.original(phantom() + 15)
        row = self.run_table()
        self.assertEqual(row["visit_confidence"], "suggestive")
        self.assertEqual(row["suggested_visit"], "ses-02")
        self.assertFalse(row["verified_visit"])
        self.original(phantom() + 10)
        row = self.run_table()
        self.assertEqual(row["visit_confidence"], "supported")
        self.assertEqual(row["suggested_visit"], "ses-02")
        self.assertIn("native_voxel_match", row["visit_evidence"])
        self.assertFalse(row["verified_visit"])
        self.original(phantom() + 16, 2)
        row = self.run_table()
        self.assertEqual(row["visit_confidence"], "unresolved")
        self.assertFalse(row["verified_visit"] or row["suggested_visit"])

    def test_multiple_sources_within_session_and_across_sessions(self):
        self.unknown()
        second = scan(self.sra, SUB, "ses-01", "T1w", run="_run-2", offset=2)
        self.original(phantom() + 10)
        self.reference(self.t1, second)
        row = self.run_table()
        self.assertEqual((row["suggested_visit"], row["t1_count"]), ("ses-01", "2"))
        followup = scan(self.sra, SUB, "ses-02", "T1w", offset=3)
        self.reference(self.t1, followup)
        row = self.run_table()
        self.assertEqual(row["visit_confidence"], "mixed")
        self.assertTrue(row["etiv_mm3"])
        self.assertFalse(row["verified_visit"] or row["suggested_visit"])

    def test_incomplete_or_foreign_sources_cannot_be_cherry_picked(self):
        self.unknown()
        self.original(phantom() + 10)
        bad = self.sra / "bids/sub-00009/ses-02/anat/sub-00009_ses-02_T1w.nii.gz"
        self.reference(self.t1, bad)
        row = self.run_table()
        self.assertEqual(row["visit_confidence"], "conflict")
        self.assertFalse(row["verified_visit"] or row["suggested_visit"])

    def test_direct_inputs_and_exact_match_disagree(self):
        scan(self.sra, SUB, "ses-02", "T1w", offset=5)
        self.original(phantom() + 5)
        row = self.run_table()
        self.assertIn("raw_voxel_match", row["visit_evidence"])
        self.assertEqual(row["visit_confidence"], "conflict")
        self.assertFalse(row["verified_visit"] or row["suggested_visit"])

    def test_transform_and_intermediate_name_are_context_only(self):
        self.unknown()
        scan(self.sra, SUB, "ses-02", "T1w", offset=4)
        write(self.fm / f"{SUB}_ses-01_from-orig_to-T1w_mode-image_xfm.txt", "identity\n")
        row = self.run_table()
        self.assertEqual((row["visit_confidence"], row["suggested_visit"]), ("suggestive", "ses-01"))
        write(
            self.log,
            f"recon-all -s {SUB} -i /scratch/{SUB}_ses-02_T1w_conformed.nii.gz\nfinished without error",
        )
        row = self.run_table()
        self.assertEqual(row["visit_confidence"], "ambiguous")
        self.assertFalse(row["suggested_visit"] or row["verified_visit"])

    def test_reuse_cannot_move_a_verified_reconstruction_to_a_later_visit(self):
        followup = scan(self.sra, SUB, "ses-02", "T1w", offset=4)
        self.reference(followup)
        write(self.fm.parent.with_suffix(".html"), "Reusing existing FreeSurfer subject")
        row = self.run_table()
        self.assertEqual(row["verified_visit"], "ses-01")
        self.assertIn("possible_reuse", row["visit_evidence"])
        self.unknown()
        row = self.run_table()
        self.assertEqual(row["visit_confidence"], "ambiguous")
        self.assertFalse(row["suggested_visit"] or row["verified_visit"])

    def test_competing_and_longitudinal_reconstructions(self):
        write(self.fs / "scripts/base-tps", "mock")
        row = self.run_table()
        self.assertEqual(row["visit_confidence"], "longitudinal")
        self.assertFalse(any(row[k] for k in ANAT))
        shutil.copytree(self.fs, self.sra / "derivatives/freesurfer-alt" / SUB)
        row = self.run_table()
        self.assertEqual(len(read(self.run_dir / "reconstructions.tsv")), 2)
        self.assertEqual(row["visit_confidence"], "competing")
        self.assertFalse(any(row[k] for k in ANAT))

    def test_session_preproc_input_in_container_needs_the_complete_chain(self):
        native = self.reference(self.t1)
        dest = self.fm.parent / "ses-01/anat" / f"{SUB}_ses-01_desc-preproc_T1w.nii.gz"
        dest.parent.mkdir(parents=True)
        native.rename(dest)
        sidecar(native).rename(sidecar(dest))
        ref = Path("/base") / dest.relative_to(self.sra)
        write(self.log, f"recon-all -s {SUB} -i {ref}\nfinished without error\n")
        self.original(phantom() + 10)
        row = self.run_table()
        self.assertEqual((row["visit_confidence"], row["suggested_visit"]), ("supported", "ses-01"))
        self.assertFalse(row["verified_visit"])
        write(self.log, self.log.read_text().replace("/base/", "/different/"))
        row = self.run_table()
        self.assertEqual(row["visit_confidence"], "unresolved")
        self.assertFalse(row["verified_visit"] or row["suggested_visit"])

    def test_conversion_context_and_foreign_input(self):
        write(
            self.log,
            "mri_convert /scratch/sub-00007_ses-02_T1w_corrected.nii.gz mri/orig/001.mgz\nfinished without error",
        )
        row = self.run_table()
        self.assertEqual(row["visit_confidence"], "conflict")
        self.assertIn("missing_named_input", row["visit_evidence"])
        self.assertFalse(row["verified_visit"] or row["suggested_visit"])
        scan(self.sra, SUB, "ses-02", "T1w", offset=2)
        row = self.run_table()
        self.assertEqual((row["visit_confidence"], row["suggested_visit"]), ("suggestive", "ses-02"))
        write(self.log, self.log.read_text().replace("sub-00007", "sub-00008"))
        row = self.run_table()
        self.assertEqual((row["visit_confidence"], row["fs_status"]), ("conflict", "identity_hold"))
        self.assertFalse(any(row[k] for k in ANAT))

    def test_invalid_lut_wrong_atlas_and_failed_reconstruction(self):
        write(self.lut, self.lut.read_text() + "17 Wrong-Label 1 2 3 4\n")
        stats = self.fs / "stats/rh.aparc.stats"
        write(stats, stats.read_text().replace("rh.aparc.annot", "rh.aparc.a2009s.annot"))
        row = self.run_table()
        self.assertEqual(row["hippocampal_lut"], "conflict")
        self.assertFalse(any(row[k] for k in ANAT[:3]))
        self.assertEqual(row["entorhinal_l_mm3"], "1440.0")
        self.assertFalse(row["entorhinal_r_mm3"] or row["entorhinal_bilat_mm3"])
        self.assertTrue(row["etiv_mm3"])
        write(self.fs / "scripts/recon-all.error", "Mock failure")
        row = self.run_table()
        self.assertEqual(row["fs_status"], "processing_hold")
        self.assertFalse(any(row[k] for k in ANAT))

    def test_local_image_read_checks_build_and_labels(self):
        lut_text = self.lut.read_text()
        self.lut.unlink()
        # Stand in for Apptainer. Actually run the production shell fragment
        # against an isolated test installation and inspect the command.
        home = self.root / "mock-tools"
        write(home / "FreeSurferColorLUT.txt", lut_text)
        stamp = write(home / "build-stamp.txt", (self.fs / "scripts/build-stamp.txt").read_text())
        image = write(home / "test.simg", "local image")
        exe = write(
            home / "apptainer",
            """#!/bin/sh
set -eu
[ "$1 $2 $3" = "exec --cleanenv --containall" ]
[ "$4" = "$FMRIPREP_IMAGE" ]
export FREESURFER_HOME="$(dirname "$4")"
shift 4
exec "$@"
""",
        )
        exe.chmod(0o700)
        with patch.dict(
            os.environ, PATH=str(home) + os.pathsep + os.environ["PATH"], FMRIPREP_IMAGE=str(image)
        ):
            row = self.run_table()
            self.assertEqual(row["hippocampal_lut"], "checked_image")
            self.assertEqual(row["hippo_bilat_mm3"], "6710.5")
            write(stamp, "freesurfer-other-7.4.1-different\n")
            self.assertEqual(self.run_table()["hippocampal_lut"], "build_unconfirmed")
            write(home / "FreeSurferColorLUT.txt", lut_text.replace("17 ", "19 "))
            row = self.run_table()
            self.assertEqual(row["hippocampal_lut"], "conflict")
            self.assertFalse(row["hippo_l_mm3"])
            self.assertTrue(row["etiv_mm3"])
            with patch.object(
                fs_sources.subprocess, "run", side_effect=subprocess.TimeoutExpired("exec", 60)
            ):
                self.assertEqual(self.run_table()["hippocampal_lut"], "unavailable")

    def test_no_output_on_policy_change_or_missing_mount(self):
        with patch.object(recovery, "source_exclusions", side_effect=[set(), {SUB}]):
            with self.assertRaisesRegex(ValueError, "policy changed"):
                self.run_table()
        self.assertFalse(list(self.dest.iterdir()))
        self.fs.parent.rename(self.sra / "missing")
        with self.assertRaisesRegex(ValueError, "mount"):
            self.run_table()
        self.assertFalse(list(self.dest.iterdir()))


class Command(unittest.TestCase):
    def test_previous_preview_is_optional_read_only_and_independently_verified(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            run = prepare(root)
            receipt = run.parent / "structural-ready.json"
            digest = sha(receipt)
            cmd = [
                sys.executable,
                "-B",
                str(MODULE),
                "recover-fs",
                "--config",
                str(root / "config.json"),
                "--output-root",
                str(run.parent),
                "--ssh-host",
                "reader@host.invalid",
            ]
            options = ["--sublist", str(root / "list")]
            for bad in (
                [],
                options + ["--publish"],
                options + ["--prepare-github"],
                options + ["--execute"],
                options + ["--include-provisional"],
            ):
                self.assertEqual(subprocess.run(cmd + bad, capture_output=True).returncode, 2)

            def invoke():
                before = set(run.parent.glob("fs-preliminary-*"))
                res = subprocess.run(cmd + options, capture_output=True, text=True)
                self.assertEqual(res.returncode, 0, res.stderr)
                self.assertIn("scp reader@host.invalid:", res.stdout)
                self.assertNotIn(SUB, res.stdout)
                (folder,) = set(run.parent.glob("fs-preliminary-*")) - before
                self.assertEqual(folder.stat().st_mode & 0o077, 0)
                self.assertFalse((folder / "github").exists())
                path = folder / "preliminary.tsv"
                self.assertEqual(path.stat().st_mode & 0o077, 0)
                self.assertEqual(sha(receipt), digest)
                return path

            output = invoke()
            data = read(output)[0]
            self.assertEqual(float(data["deepwmh_ses01_mm3"]), 6)
            self.assertFalse(data["deepwmh_ses02_mm3"])
            self.assertEqual(output.read_bytes(), invoke().read_bytes())
            other = run / "github/visits.tsv"
            write(other, other.read_text() + "\n")
            data = read(invoke())[0]
            self.assertEqual(data["deepwmh_snapshot"], "snapshot_unavailable")
            self.assertFalse(data["deepwmh_ses01_mm3"])
            self.assertTrue(data["etiv_mm3"])
