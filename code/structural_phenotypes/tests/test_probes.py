"""Use invented data to reproduce and separate the failure mechanisms."""

from pathlib import Path
import sys
import tempfile
import unittest

import nibabel as nib
import numpy as np

from fixtures import digest, write

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from structural_phenotypes.images import quantify
from structural_phenotypes.probes import endpoint_count, mask_checks, inspect_audit, MATCHED, SCALED


class MaskProbe(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.path = self.root / "PRIVATE-mask.nii.gz"
        self.grid = np.diag([1, 1, 3, 1])

    def save(self, dtype=np.uint8, conflict=0):
        # Simulate a floating mask saved using a previous segmentation's integer header.
        a = np.array([0, 1, 0, 1, 0, 0], dtype=dtype).reshape((3, 1, 2))
        template = nib.Nifti1Image(a, self.grid)
        template.header.set_xyzt_units("mm")
        if conflict:
            moved = self.grid.astype(float)
            moved[0, 3] = conflict
            template.set_qform(moved, 1)
        nib.save(nib.Nifti1Image(a.astype("float32"), None, header=template.header.copy()), self.path)
        p = str(self.path)
        self.row = dict(path=p, sha256=digest(self.path), reported_vox="2", reported_mm3="6.000000")
        self.fp = {p: dict(resolved=p, sha256=self.row["sha256"])}
        return nib.load(self.path)

    def test_recover_only_observed_encoding(self):
        for dtype in (np.uint8, np.uint16, np.int16):
            img = self.save(dtype)
            self.assertNotEqual(np.max(np.asarray(img.dataobj)), 1)
            if dtype == np.uint8:
                _, _, issues = quantify(self.path, True, self.row)
                self.assertEqual(issues, [])
                self.assertEqual(self.row["mask_encoding"], "uint8_0_255_scaled")
                self.assertEqual(self.row["recomputed_vox"], self.row["independent_vox"])
                self.assertEqual(self.row["recomputed_vox"], 2)
                self.assertAlmostEqual(self.row["recomputed_mm3"], 6)
                self.assertGreater(self.row["maximum"], 1)
                with self.assertRaisesRegex(ValueError, "invalid_probability_scale"):
                    quantify(self.path, False, {})
                mismatch = dict(reported_vox="3", reported_mm3="9.000")
                self.assertEqual(
                    quantify(self.path, True, mismatch)[2], ["count_mismatch", "volume_mismatch"]
                )
            else:
                with self.assertRaisesRegex(ValueError, "nonbinary"):
                    quantify(self.path, True, {})
            self.assertEqual(endpoint_count(img), 2)
            self.assertIn(MATCHED, mask_checks(self.row, self.fp))
            self.assertEqual(digest(self.path), self.row["sha256"])
            for change in [dict(reported_mm3="2.000"), dict(reported_vox="0")]:
                self.assertNotIn(MATCHED, mask_checks(self.row | change, self.fp))

    def test_no_generic_thresholding(self):
        self.assertIsNone(endpoint_count(self.save(np.float32)))
        for vals, slope in [
            ([0, 254, 255], 1 / 255),
            ([0, 255], 1.0),
            ([0, 0], 1 / 255),
            ([0, 255], 0.00392),
        ]:
            img = nib.Nifti1Image(np.array(vals, np.uint8).reshape(1, 1, -1), self.grid)
            img.header.set_slope_inter(slope, 0)
            nib.save(img, self.path)
            self.assertIsNone(endpoint_count(nib.load(self.path)))

    def test_reject_unexplained_near_binary_masks(self):
        for data, slope, offset in [
            ([0, 254, 255], 1 / 255, 0),
            ([0, 255], 1, 0),
            ([0, 255], 0.00392, 0),
            ([0, 255], 1 / 255, 1e-9),
            ([255, 255], 1 / 255, 0),
            ([0.0, 1.0000001], 1, 0),
        ]:
            dtype = np.float32 if type(data[0]) is float else np.uint8
            img = nib.Nifti1Image(np.array(data, dtype).reshape(1, 1, -1), self.grid)
            img.header.set_xyzt_units("mm")
            img.header.set_slope_inter(slope, offset)
            nib.save(img, self.path)
            with self.assertRaisesRegex(ValueError, "nonbinary"):
                quantify(self.path, True, {})

    def test_affine_conflict_and_stale_input(self):
        for offset, category in [(0.005, "up to 0.01"), (0.25, "over 0.01 to 1"), (2, "over 1 mm")]:
            self.save(conflict=offset)
            with self.assertRaisesRegex(ValueError, "qform_sform_conflict"):
                quantify(self.path, True, {})
            labels = mask_checks(self.row, self.fp)
            self.assertTrue(any(category in x for x in labels))
            self.assertIn(SCALED, labels)
        self.path.write_bytes(b"changed")
        self.assertIn("Missing, changed or unbound file", mask_checks(self.row, self.fp))

    def test_private_data_never_becomes_a_report_label(self):
        self.save()
        write(
            self.root / "wmh_candidates.tsv",
            "subject\tsession\tvariant\testimate_id\tpath\tsha256\treported_vox\treported_mm3\tflags\n"
            f"sub-00001\tses-01\tdeepwmh\ta\t{self.path}\t{self.row['sha256']}\t2\t6\tPRIVATE\n"
            "sub-00001\t\tmwsc\tb\tPRIVATE\t\t\t\tpossible_visit_collision\n"
            "sub-00002\tses-01\tdeepwmh\tc\tPRIVATE\t\t\t\t\n",
        )
        write(
            self.root / "discrepancies.tsv",
            f"target\treason\tdetail\n{self.path}\timage_check_failed\tnonbinary\n",
        )
        write(
            self.root / "anatomy.tsv",
            "subject\testimate_id\tclassification\tflags\nsub-00001\td\tunresolved\tincomplete_source_set\n",
        )
        write(self.root / "sources.tsv", "estimate_id\trole\nd\tcontext_T1w\n")
        write(
            self.root / "map_checks.tsv",
            "estimate_id\tproposed_session\tcount_match\tmm3_match\tmatching_grids\nb\tses-01\tTrue\tTrue\tPRIVATE\nb\tses-02\tTrue\tTrue\tPRIVATE\n",
        )
        report = inspect_audit(dict(output=str(self.root), fingerprints=self.fp), {("sub-00001", "ses-01")})
        for text in ["PRIVATE", "sub-", "ses-", self.row["sha256"], str(self.root), "unbound file"]:
            self.assertNotIn(text, report)
        for text in [
            "nonbinary and explained by integer scaling",
            "foreground count and volume matching the summary",
            "possible visit collision",
            "matching one visit by count, volume and grid",
            "T1w references found only in supporting material",
        ]:
            self.assertIn(text + " | 1 |", report)
