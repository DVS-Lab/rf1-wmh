"""Regression and end-to-end checks with no external data or processing tools required."""

import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import nibabel as nib
import numpy as np

from fixtures import scan, reconstruction, deep, nii, write, truenet, fixture, digest

MODULE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(MODULE.parent))
from structural_phenotypes.core import Study, label, sidecar
from structural_phenotypes.anatomy import anatomy
from structural_phenotypes.images import load, same_grid, quantify, check_masked, probe_fsl, check_grid
from structural_phenotypes.inventory import inventory
from structural_phenotypes.metrics import ranks, spearman
from structural_phenotypes.wmh import wmh
from structural_phenotypes.qc import project
from structural_phenotypes.release import tables

SUB, SES = "sub-00007", "ses-01"


def rows(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="," if p.suffix == ".csv" else "\t"))


class Base(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name).resolve()
        self.s = self.tmp / "sra"
        self.w = self.tmp / "wmh"
        self.out = self.tmp / "results"
        self.cfg = dict(
            sra_root=str(self.s),
            wmh_root=str(self.w),
            exclusions_root=str(self.tmp / "policy"),
            older_from=None,
            evidence=None,
            lut=None,
        )

    def read(self):
        st = Study(self.cfg, self.tmp)
        st.manifest["rule_supported"] = {}
        inventory(st)
        anatomy(st)
        with patch("shutil.which", return_value=None):
            wmh(st)
        visits, _, _ = project(st)
        return st, {(r["subject"], r["session"]): r for r in visits}


class Images(Base):
    def test_volume_threshold_reported_precision(self):
        p = nii(self.tmp / "m.nii.gz", np.array([0.5, 0, 1, 0.501]).reshape(2, 1, 2))
        r = dict(reported_vox="2", reported_mm3="6.00")
        self.assertFalse(quantify(p, False, r)[2])
        self.assertEqual(r["recomputed_vox"], 2)
        self.assertAlmostEqual(r["recomputed_mm3"], 6)
        r.update(reported_vox="1", reported_mm3="6.02")
        self.assertEqual(quantify(p, False, r)[2], ["count_mismatch", "volume_mismatch"])
        with self.assertRaisesRegex(ValueError, "nonbinary"):
            quantify(p, True, {})

    def test_scaled_and_reordered_grid(self):
        p = self.tmp / "scaled.nii"
        im = nib.Nifti1Image(np.array([2, 1, 0, 2], dtype="int16").reshape(1, 2, 2), np.diag([-1, 1, 3, 1]))
        im.header.set_xyzt_units("mm")
        im.header.set_slope_inter(0.5, 0.0)
        nib.save(im, p)
        r = {}
        quantify(p, False, r)
        self.assertAlmostEqual(r["recomputed_mm3"], 6)
        self.assertEqual(r["orientation"], "LAS")

    def test_invalid_images(self):
        for arr, units, reason in [
            (np.zeros((2, 2, 2, 1)), "mm", "not_3d"),
            (np.zeros((1, 1, 1)), "unknown", "spatial_units"),
            (np.full((1, 2, 3), np.nan), "mm", "nonfinite"),
            (np.full((1, 2, 3), 2), "mm", "invalid_probability"),
        ]:
            p = nii(self.tmp / "m.nii.gz", arr, units=units)
            with self.assertRaisesRegex(ValueError, reason):
                quantify(p, False, {})
        write(p, "invalid")
        with self.assertRaises(ValueError):
            load(p)

    def test_affines_and_qform(self):
        p = nii(self.tmp / "a.nii", np.zeros((4, 3, 2)))
        b = load(p)
        a = b.affine.copy()
        a[1, 3] = 1
        other = nii(self.tmp / "b.nii", np.zeros((4, 3, 2)), a)
        with self.assertRaisesRegex(ValueError, "grid_mismatch"):
            same_grid(b, load(other))
        trans = self.tmp / "motion.txt"
        np.savetxt(trans, a @ np.linalg.inv(b.affine))
        record = dict(inputs=[str(other), str(trans)], transform=str(trans), corresponding_flair=str(other))
        self.assertEqual(check_grid(Study(self.cfg, self.tmp), "key", load(other), p, record), str(other))
        b.set_qform(a, code=1)
        nib.save(b, self.tmp / "bad.nii")
        with self.assertRaisesRegex(ValueError, "qform"):
            load(self.tmp / "bad.nii")

    def test_mask_operation(self):
        a = np.ones((2, 3, 2))
        orig = nii(self.tmp / "original.nii", a)
        other = nii(self.tmp / "mask.nii", a * 0)
        with self.assertRaisesRegex(ValueError, "operation"):
            check_masked(load(orig), a, orig, other)
        with self.assertRaisesRegex(ValueError, "exceeds"):
            check_masked(load(orig), a, other, orig)

    @unittest.skipUnless(shutil.which("fslstats"), "optional FSL unavailable")
    def test_real_fsl_boundary(self):
        self.assertEqual(probe_fsl(self.tmp), "pass")


class Anatomy(Base):
    def setUp(self):
        super().setUp()
        self.t1 = scan(self.s, SUB, SES, "T1w")
        self.fs = reconstruction(self.s, SUB, [self.t1])

    def test_reordered_columns_and_missing_side(self):
        (self.fs / "stats/rh.aparc.stats").unlink()
        st, visits = self.read()
        v = visits[SUB, SES]
        self.assertEqual(v["hippo_bilat_mm3"], 6710.5)
        self.assertEqual(v["entorhinal_l_mm3"], 1440)
        self.assertIsNone(v["entorhinal_bilat_mm3"])
        self.assertEqual(st.anatomy[0]["entorhinal_l_thickness_mm"], 3.212)
        self.assertEqual(v["etiv_mm3"], 1450000)

    def test_wrong_hemi_atlas_units_or_id(self):
        p = self.fs / "stats/lh.aparc.stats"
        text = p.read_text()
        for before, after in [
            ("lh.aparc.annot", "lh.aparc.a2009s.annot"),
            ("mm^3", "ml"),
            ("hemi lh", "hemi rh"),
            (SUB, "sub-999"),
        ]:
            write(p, text.replace(before, after))
            _, visits = self.read()
            self.assertIsNone(visits[SUB, SES]["entorhinal_l_mm3"])
            self.assertEqual(visits[SUB, SES]["entorhinal_r_mm3"], 1440)

    def test_duplicate_and_swapped_labels(self):
        p = self.fs / "stats/aseg.stats"
        text = p.read_text()
        for bad in (
            text + text.splitlines()[-2] + "\n",
            text.replace(" 17 ", " 53 "),
            text.replace("3260.5", "0"),
        ):
            write(p, bad)
            _, visits = self.read()
            self.assertIsNone(visits[SUB, SES]["hippo_bilat_mm3"])
            self.assertEqual(visits[SUB, SES]["etiv_mm3"], 1450000)

    def test_inconsistent_etiv_and_lut(self):
        p = self.fs / "stats/lh.aparc.stats"
        write(p, p.read_text().replace("1450000", "1300000"))
        write(self.fs.parent / "FreeSurferColorLUT.txt", "17 Wrong\n")
        _, v = self.read()
        self.assertIsNone(v[SUB, SES]["etiv_mm3"])
        self.assertIsNone(v[SUB, SES]["hippo_l_mm3"])
        self.assertEqual(v[SUB, SES]["entorhinal_bilat_mm3"], 2880)

    def test_multivisit_and_no_fills(self):
        later = scan(self.s, SUB, "ses-02", "T1w", offset=3)
        _, v = self.read()
        self.assertIsNone(v[SUB, "ses-02"]["etiv_mm3"])
        reconstruction(self.s, SUB, [self.t1, later])
        st, v = self.read()
        self.assertEqual(len(st.anatomy), 1)
        self.assertEqual(st.anatomy[0]["classification"], "multi_visit_composite")
        self.assertTrue(all(x["hippo_l_mm3"] is None for x in v.values()))

    def test_unresolved_with_one_t1_and_context_only(self):
        write(self.fs / "scripts/recon-all.log", "recon-all finished without error")
        write(
            self.s / "derivatives/fmriprep" / SUB / "anat/sub-00007_desc-preproc_T1w.json",
            json.dumps({"Sources": [str(self.t1)]}),
        )
        st, v = self.read()
        self.assertEqual(st.anatomy[0]["classification"], "unresolved")
        self.assertIsNone(v[SUB, SES]["etiv_mm3"])

    def test_repeat_and_longitudinal(self):
        repeat = scan(self.s, SUB, SES, "T1w", "_run-2", offset=1)
        reconstruction(self.s, SUB, [self.t1, repeat])
        st, v = self.read()
        self.assertEqual(st.anatomy[0]["classification"], "within_visit_composite")
        self.assertEqual(v[SUB, SES]["etiv_mm3"], 1450000)
        write(self.fs / "scripts/base-tps", "mock")
        st, v = self.read()
        self.assertEqual(st.anatomy[0]["classification"], "longitudinal_base")
        self.assertIsNone(v[SUB, SES]["etiv_mm3"])

    def test_source_policy(self):
        (self.tmp / "policy/Smith-SRA-00007").mkdir(parents=True)
        st, v = self.read()
        self.assertFalse(st.anatomy)
        self.assertTrue(v[SUB, SES]["policy_hold"])

    def test_participant_age_at_baseline_only(self):
        later = scan(self.s, SUB, "ses-02", "T1w", offset=3)
        for p in (self.t1, later):
            write(sidecar(p), "{}")
        p = write(self.s / "bids/participants.tsv", "participant_id\tage\nsub-00007\t69\n")
        write(
            p.with_suffix(".json"),
            json.dumps(
                dict(
                    age={"Units": "years"},
                    RF1BaselineDemographics={
                        "reference_session": "01",
                        "participants_sha256": digest(p),
                        "sources": {SUB: {}},
                    },
                )
            ),
        )
        st, _ = self.read()
        self.assertEqual([r["age_years"] for r in st.acq.values()], [69, None])

    def test_leading_zeros_and_id_collisions(self):
        self.assertNotEqual(label("007"), label("7"))
        with self.assertRaises(ValueError):
            label("sub-sub-007")
        write(self.s / "bids/participants.tsv", "participant_id\nsub-00007\n00007\n")
        st, v = self.read()
        self.assertIn(SUB, st.blocked)
        self.assertIsNone(v[SUB, SES]["etiv_mm3"])


class Lesions(Base):
    def setUp(self):
        super().setUp()
        self.flair = scan(self.s, SUB, SES, "FLAIR")

    def test_reused_and_stale(self):
        p = deep(self.w, self.flair, status="exists")
        log = self.w / "derivatives/deepwmh/logs/sub-00007_ses-01.log"
        write(log, log.read_text().splitlines()[0])
        st, v = self.read()
        self.assertIsNone(v[SUB, SES]["deepwmh_mm3"])
        self.assertAlmostEqual(st.lesions[0]["recomputed_mm3"], 6)
        write(log, log.read_text() + "\nTraceback (most recent call last)")
        st, v = self.read()
        self.assertIn("failed_or_stale", st.lesions[0]["flags"])
        self.assertTrue(p.exists())

    def test_zero_and_missing_mask(self):
        p = deep(self.w, self.flair, empty=True)
        st, v = self.read()
        self.assertEqual(v[SUB, SES]["deepwmh_mm3"], 0)
        self.assertIn("empty_mask", st.lesions[0]["alerts"])
        p.unlink()
        st, v = self.read()
        self.assertIsNone(v[SUB, SES]["deepwmh_mm3"])
        self.assertIn("summary_only", st.lesions[0]["flags"])

    def test_no_summary(self):
        deep(self.w, self.flair, summary=False)
        _, v = self.read()
        self.assertAlmostEqual(v[SUB, SES]["deepwmh_mm3"], 6)

    def test_duplicate_rows_do_not_multiply(self):
        deep(self.w, self.flair)
        deep(self.w, self.flair)
        st, v = self.read()
        self.assertEqual(len(v), 1)
        self.assertEqual(len(st.lesions), 3)
        self.assertIsNone(v[SUB, SES]["deepwmh_mm3"])
        self.assertTrue(all("duplicate_summary" in r["flags"] for r in st.lesions))

    def test_reused_binary_different_session(self):
        deep(self.w, self.flair)
        deep(self.w, scan(self.s, SUB, "ses-02", "FLAIR", offset=2))
        st, v = self.read()
        self.assertTrue(all("reused_map_across_visits" in r["flags"] for r in st.lesions))
        self.assertTrue(all(x["deepwmh_mm3"] is None for x in v.values()))

    def test_one_map_two_claims(self):
        t1 = scan(self.s, SUB, SES, "T1w")
        ev, table = truenet(self.w, t1, self.flair)
        write(table.with_name("truenet-summary_ses-02.tsv"), table.read_text())
        self.cfg["evidence"] = str(
            write(self.tmp / "ledger.json", json.dumps(ev + [{**ev[0], "session": "ses-02"}]))
        )
        st, v = self.read()
        self.assertEqual(len(v), 2)
        self.assertTrue(all(x["mwsc_mm3"] is None for x in v.values()))
        self.assertEqual(v[SUB, SES]["ukbb_mm3"], 15)
        self.assertIsNone(v[SUB, "ses-02"]["ukbb_mm3"])
        self.assertTrue(any("competing_evidence" in r["flags"] for r in st.lesions))

    def test_mixed_t1_independent_deep_and_digest(self):
        deep(self.w, self.flair)
        t1 = scan(self.s, SUB, "ses-02", "T1w")
        ev, _ = truenet(self.w, t1, self.flair)
        ev[0]["sha256"][ev[0]["output"]] = "wrong"
        self.cfg["evidence"] = str(write(self.tmp / "ledger.json", json.dumps(ev)))
        st, v = self.read()
        self.assertIsNone(v[SUB, SES]["ukbb_mm3"])
        self.assertIn("mixed_inputs", v[SUB, SES]["ukbb_mm3_reason"])
        self.assertIn("invalid_evidence", v[SUB, SES]["mwsc_mm3_reason"])
        self.assertAlmostEqual(v[SUB, SES]["deepwmh_mm3"], 6)

    def test_summary_only_and_no_filename_choice(self):
        t1 = scan(self.s, SUB, SES, "T1w")
        truenet(self.w, t1, self.flair)
        scan(self.s, SUB, SES, "FLAIR", "_run-2", offset=1)
        st, v = self.read()
        self.assertEqual(len(st.lesions), 8)
        self.assertIsNone(v[SUB, SES]["mwsc_mm3"])
        self.assertEqual(len(v), 1)

    def test_ties_and_constant(self):
        self.assertEqual(ranks([2, 2, 4, 3]), [1.5, 1.5, 4, 3])
        self.assertAlmostEqual(spearman([1, 2, 2], [4, 3, 3]), -1)
        self.assertIsNone(spearman([1, 1], [2, 3]))


class Workflow(Base):
    def call(self, action, config=None, dest=None, code=0, without_fsl=False):
        options = (
            ["--config", str(config)] if config else ["--sra-root", str(self.s), "--wmh-root", str(self.w)]
        )
        env = os.environ.copy()
        if without_fsl:
            env["PATH"] = str(self.tmp)
        proc = subprocess.run(
            [
                sys.executable,
                "-B",
                "code/structural_phenotypes",
                action,
                *options,
                "--output-root",
                str(dest or self.out),
            ],
            cwd=MODULE.parents[1],
            env=env,
            capture_output=True,
            text=True,
            timeout=200,
        )
        self.assertEqual(proc.returncode, code, proc.stdout + proc.stderr)
        return proc

    def test_preflight_inaccessible_and_symlinks(self):
        self.call("preflight", code=2)
        self.assertEqual(list(self.out.iterdir()), [])
        self.s.mkdir()
        self.w.mkdir()
        alias = self.tmp / "alias"
        alias.symlink_to(self.s, target_is_directory=True)
        for p in (alias / "unsafe", self.w / "unsafe"):
            result = self.call("run", dest=p, code=2)
            self.assertIn("outside", result.stderr)
            self.assertFalse(p.exists())
        exposed = self.tmp / "public"
        exposed.mkdir()
        exposed.chmod(0o755)
        self.assertIn("0700", self.call("run", dest=exposed, code=2).stderr)

    def test_complete_without_fsl(self):
        config = fixture(self.tmp, complete=True)
        self.call("run", config, without_fsl=True)
        root = next(self.out.glob("structural-v1-*"))
        record = json.loads((root / "run_manifest.json").read_text())
        self.assertEqual(record["fsl_boundary"], "unavailable")
        v = rows(root / "visit_candidates.csv")[0]
        self.assertEqual(float(v["deepwmh_mm3"]), 6.0)
        self.assertTrue(
            all(
                v["same_visit_" + k] == "True"
                for k in ("deepwmh_mm3", "mwsc_mm3", "mwsc_wm_mm3", "ukbb_mm3", "ukbb_wm_mm3")
            )
        )
        self.assertTrue(all(r["visual_qc"] == "unreviewed" for r in rows(root / "qc.tsv")))

    def test_end_to_end_reproducible(self):
        config = fixture(self.tmp)
        inputs = {p: digest(p) for p in self.tmp.rglob("*") if p.is_file()}
        self.call("preflight", config)
        self.assertFalse(list(self.out.iterdir()))
        for _ in range(2):
            proc = self.call("run", config, code=3)
            self.assertNotIn(SUB, proc.stdout + proc.stderr)
        one, two = sorted(self.out.glob("structural-v1-*"))
        tables = lambda root: {
            p.relative_to(root): sorted(p.read_text().splitlines())
            for p in root.rglob("*")
            if p.suffix in (".tsv", ".csv")
        }
        self.assertEqual(tables(one), tables(two))
        self.assertEqual({p: digest(p) for p in inputs}, inputs)
        self.assertEqual(one.stat().st_mode & 0o077, 0)
        self.assertTrue(
            all(
                (p.stat().st_mode & 0o077) == 0
                for p in one.rglob("*")
                if p.suffix in (".tsv", ".csv", ".log", ".png")
            )
        )
        manifest = json.loads((one / "run_manifest.json").read_text())
        self.assertEqual(manifest["exit_code"], 3)
        self.assertIn("sha256", manifest["fingerprints"][str(self.s / "bids/participants.tsv")])
        self.assertTrue((one / "report.md").is_file())
        self.assertTrue((one / "figures/difference_all.png").stat().st_size > 10000)
        queue = rows(one / "review/queue.tsv")
        self.assertEqual({r["type"] for r in queue}, {"FLAIR", "T1"})
        self.assertTrue(all(r["action"] == "rendered" for r in queue))
        self.assertTrue(all(not r["rating"] for r in rows(one / "review/scores.tsv")))
        v = rows(one / "visit_candidates.csv")
        self.assertEqual(len(v), 4)
        self.assertEqual(v[0]["subject"], SUB)
        self.assertEqual(float(v[0]["hippo_bilat_mm3"]), 6710.5)
        self.assertEqual(float(v[0]["deepwmh_mm3"]), 6.0)
        self.assertEqual(float(v[1]["deepwmh_mm3"]), 0.0)
        self.assertFalse(v[1]["etiv_mm3"] or v[1]["mwsc_mm3"] or v[-1]["deepwmh_mm3"])
        self.assertTrue(all(not r["wmh_global_mm3"] for r in v))
        for row in rows(one / "coverage.tsv"):
            self.assertEqual(sum(int(row[k]) for k in row if k.startswith("first_")), int(row["visits"]))
        aggregate = (one / "paste_back.txt").read_text()
        for private in (SUB, "ses-", "/", "Traceback", str(self.tmp), "00009"):
            self.assertNotIn(private, aggregate)
        self.assertNotRegex(aggregate, r" = \d\b|\d{4}-\d{2}-\d{2}")


class Recovery(Base):
    def public(self):
        st, _ = self.read()
        visits, status, _ = project(st)
        _, rows, checks = tables(st, visits, status)
        return rows, {(q["session"], q["measure"]): q for q in checks}

    def test_scaled_deepwmh_and_separate_geometry_holds(self):
        flair = scan(self.s, SUB, SES, "FLAIR")
        path = deep(self.w, flair)
        img = nib.load(path)
        scaled = nib.Nifti1Image(img.get_fdata(), img.affine, header=img.header.copy())
        scaled.set_data_dtype(np.uint8)
        nib.save(scaled, path)
        before = digest(path)
        visits, qc = self.public()
        self.assertAlmostEqual(visits[0]["deepwmh_mm3"], 6)
        self.assertTrue(qc[SES, "deepwmh_mm3"]["source_verified"])
        self.assertEqual(digest(path), before)
        moved = scaled.affine.copy()
        moved[0, 3] = 0.25
        scaled.set_qform(moved, code=1)
        nib.save(scaled, path)
        visits, qc = self.public()
        flags = qc[SES, "deepwmh_mm3"]["technical_flags"]
        self.assertIsNone(visits[0]["deepwmh_mm3"])
        self.assertIn("mask_qform_sform_conflict", flags)
        self.assertNotIn("flair_qform_sform_conflict", flags)
        raw = nib.load(flair)
        changed = nib.Nifti1Image(raw.get_fdata(), raw.affine, raw.header.copy())
        changed.set_qform(moved, code=1)
        nib.save(changed, flair)
        visits, qc = self.public()
        flags = qc[SES, "deepwmh_mm3"]["technical_flags"]
        self.assertIn("mask_qform_sform_conflict", flags)
        self.assertIn("flair_qform_sform_conflict", flags)
        self.assertIsNone(visits[0]["deepwmh_mm3"])

    def test_archived_maps_can_be_compared_but_never_assigned(self):
        f = scan(self.s, SUB, SES, "FLAIR")
        t = scan(self.s, SUB, SES, "T1w")
        _, p = truenet(self.w, t, f)
        # The second collection has no session-named summary or evidence ledger.
        archive = p.parent.with_name("truenet-evaluate-PRIVATE")
        (archive / SUB).mkdir(parents=True)
        (p.parent / SUB / "ukbb").rename(archive / SUB / "ukbb")
        write(archive / "truenet-summary.tsv", p.read_text())
        write(p.with_name("truenet-summary_ses-02.tsv"), p.read_text())
        scan(self.s, SUB, "ses-02", "FLAIR", offset=1)
        visits, qc = self.public()
        self.assertEqual(len(visits), 2)
        for ses in (SES, "ses-02"):
            for model, kind in (("mwsc", "same"), ("ukbb", "other")):
                for variant in ("_mm3", "_wm_mm3"):
                    q = qc[ses, model + variant]
                    self.assertIn("map_match_" + kind + "_collection", q["technical_flags"])
                    self.assertIn("map_matches_multiple_visits", q["technical_flags"])
                    self.assertFalse(q["source_verified"] or q["processed"])
                    self.assertTrue(all(v[model + variant] is None for v in visits))
        self.assertNotIn("PRIVATE", str(qc))

    def test_numbers_alone_and_wrapper_warning(self):
        f = scan(self.s, SUB, SES, "FLAIR")
        t = scan(self.s, SUB, SES, "T1w")
        _, p = truenet(self.w, t, f)
        write(p.with_name("truenet-summary_ses-02.tsv"), p.read_text())
        other = scan(self.s, SUB, "ses-02", "FLAIR", offset=1)
        nii(other, np.arange(6).reshape(1, 2, 3))
        st, _ = self.read()
        st.aux["ses-02"].add(SUB)
        visits, status, _ = project(st)
        _, rows, checks = tables(st, visits, status)
        flags = {(r["session"], r["measure"]): r["technical_flags"] for r in checks}
        self.assertIn("map_match_same_collection", flags[SES, "ukbb_mm3"])
        self.assertNotIn("map_matches_multiple_visits", flags[SES, "ukbb_mm3"])
        second = flags["ses-02", "ukbb_mm3"]
        self.assertIn("map_numbers_only", second)
        self.assertNotIn("map_match_same_collection", second)
        self.assertIn("possible_cross_visit_t1", second)
        self.assertNotIn("possible_cross_visit_t1", flags["ses-02", "deepwmh_mm3"])
        self.assertTrue(all(r["ukbb_mm3"] is None for r in rows))

    def test_original_match_is_visit_specific_and_never_assigned(self):
        raw = nib.load(scan(self.s, SUB, SES, "T1w"))
        scan(self.s, SUB, "ses-02", "T1w", offset=1)
        fs = reconstruction(self.s, SUB, [])
        (fs.parent / "FreeSurferColorLUT.txt").unlink()
        original = fs / "mri/orig/001.mgz"
        original.parent.mkdir(parents=True)
        flip = raw.as_reoriented(np.array([[0, -1], [1, 1], [2, 1]]))
        nib.save(nib.MGHImage(flip.get_fdata(dtype=np.float32), flip.affine), original)
        visits, qc = self.public()
        k = "hippo_bilat_mm3"
        self.assertIn("fs_orig_exact_match", qc[SES, k]["technical_flags"])
        self.assertIn("lut_unverified", qc[SES, k]["technical_flags"])
        self.assertNotIn("lut_unverified", qc[SES, "etiv_mm3"]["technical_flags"])
        self.assertIn("fs_orig_compared", qc["ses-02", k]["technical_flags"])
        self.assertNotIn("fs_orig_exact_match", qc["ses-02", k]["technical_flags"])
        self.assertTrue(all(v[k] is None and v["etiv_mm3"] is None for v in visits))
        # Equal voxel values but a shifted grid must not trigger an exact match.
        moved = raw.affine.copy()
        moved[1, 3] += 2
        nib.save(nib.MGHImage(raw.get_fdata(dtype=np.float32), moved), original)
        _, qc = self.public()
        self.assertNotIn("fs_orig_exact_match", qc[SES, k]["technical_flags"])


class AdditionalChecks(Base):
    def test_identity_mismatch_in_manifest_and_filename(self):
        p = scan(self.s, SUB, SES, "FLAIR")
        wrong = p.with_name(p.name.replace(SUB, "sub-00009"))
        p.rename(wrong)
        write(self.w / "code/paths_FLAIR_ses-1_mock.txt", str(wrong))
        st, v = self.read()
        self.assertTrue(any(i["reason"] == "manifest_mismatch_or_missing" for i in st.problems))
        self.assertIn("acquisition_identity", next(iter(st.acq.values()))["flags"])
        self.assertEqual(len(v), 2)

    def test_matching_count_does_not_resolve_a_visit(self):
        f = scan(self.s, SUB, SES, "FLAIR")
        t = scan(self.s, SUB, SES, "T1w")
        _, p = truenet(self.w, t, f)
        write(p.with_name("truenet-summary_ses-02.tsv"), p.read_text())
        st, v = self.read()
        self.assertEqual(len(st.map_checks), 8)
        self.assertTrue(all(r["count_match"] and r["mm3_match"] for r in st.map_checks))
        self.assertFalse(any(x["ukbb_mm3"] is not None for x in v.values()))

    def test_archived_run_manifest_and_logged_inputs(self):
        f = scan(self.s, SUB, SES, "FLAIR")
        t = scan(self.s, SUB, SES, "T1w")
        evidence, _ = truenet(self.w, t, f)
        logs = self.w / "derivatives/truenet-evaluate/logs"
        write(logs / "run.provenance.json", json.dumps(evidence[0]))
        write(logs / "prep.log", f"prepare_truenet_data --FLAIR={f} --T1={t} --outname=mock")
        st, v = self.read()
        self.assertEqual(v[SUB, SES]["mwsc_mm3"], 9)
        self.assertTrue(any(x["role"] == "logged_t1" for x in st.links))
        self.assertIsNone(v[SUB, SES]["ukbb_mm3"])

    def test_corrupt_mask_keeps_independent_tissue(self):
        t = scan(self.s, SUB, SES, "T1w")
        reconstruction(self.s, SUB, [t])
        write(deep(self.w, scan(self.s, SUB, SES, "FLAIR")), "truncated")
        st, v = self.read()
        self.assertIsNone(v[SUB, SES]["deepwmh_mm3"])
        self.assertEqual(v[SUB, SES]["hippo_bilat_mm3"], 6710.5)
        self.assertIn("image_check_failed", st.lesions[0]["flags"])

    def test_different_run_disables_agreement(self):
        from structural_phenotypes.qc import agreements

        t = scan(self.s, SUB, SES, "T1w")
        f1 = scan(self.s, SUB, SES, "FLAIR", "_run-1")
        f2 = scan(self.s, SUB, SES, "FLAIR", "_run-2", offset=1)
        deep(self.w, f1)
        ev, _ = truenet(self.w, t, f2)
        self.cfg["evidence"] = str(write(self.tmp / "ledger.json", json.dumps(ev)))
        st, v = self.read()
        result, _ = agreements(st, list(v.values()))
        self.assertEqual((result[0]["eligible_a"], result[0]["eligible_b"], result[0]["paired"]), (1, 1, 0))

    def test_single_and_longitudinal_products_are_distinct(self):
        t = scan(self.s, SUB, SES, "T1w")
        fs = reconstruction(self.s, SUB, [t])
        write(fs / "scripts/recon-all.cmd", f"recon-all -long {SUB} base\n")
        st, v = self.read()
        self.assertEqual(st.anatomy[0]["classification"], "longitudinal_time_point")
        self.assertIsNone(v[SUB, SES]["etiv_mm3"])

    def test_path_in_warning_is_not_a_source(self):
        t = scan(self.s, SUB, SES, "T1w")
        fs = reconstruction(self.s, SUB, [t])
        write(fs / "scripts/recon-all.log", "Ignored " + str(t) + "\nfinished without error\n")
        _, v = self.read()
        self.assertIsNone(v[SUB, SES]["etiv_mm3"])

    def test_container_binding_and_stale_path(self):
        t = scan(self.s, SUB, SES, "T1w")
        st, _ = self.read()
        relative = t.relative_to(self.s / "bids")
        self.assertTrue(st.lookup(Path("/base/bids") / relative, SUB, "T1w"))
        self.assertIsNone(st.lookup(self.tmp / "stale" / relative, SUB, "T1w"))

    def test_symlink_target_identity_conflict(self):
        original = scan(self.s, SUB, SES, "FLAIR")
        other = self.tmp / "sub-99999_ses-01_FLAIR.nii.gz"
        original.rename(other)
        original.symlink_to(other)
        deep(self.w, original)
        st, v = self.read()
        self.assertIn("symlink_identity_conflict", next(iter(st.acq.values()))["flags"])
        self.assertIsNone(v[SUB, SES]["deepwmh_mm3"])
