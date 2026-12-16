"""End-to-end, fake WMH commands only. No external images, network or GPUs."""

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from fixtures import nii, scan, write

CODE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CODE))
from structural_phenotypes.core import Study, WMH, write_table
from structural_phenotypes.inventory import inventory
from structural_phenotypes.wmh import wmh
from structural_phenotypes.qc import project


class Fill(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name).resolve()
        self.root = root
        self.s = root / "sra"
        self.w = root / "project"
        self.d = self.w / "derivatives"
        self.d.mkdir(parents=True)
        self.policy = root / "policy"
        self.policy.mkdir()
        self.cfg = dict(
            wmh_root=str(self.w),
            sra_root=str(self.s),
            exclusions_root=str(self.policy),
            evidence=None,
            older_from=None,
        )
        self.config = write(root / "config.json", json.dumps(self.cfg))
        self.sub = "sub-00015"
        self.ses = "ses-02"
        self.flair = scan(self.s, self.sub, self.ses, "FLAIR")
        self.t1 = scan(self.s, self.sub, self.ses, "T1w", "_run-1")
        self.legacy = write(self.d / "truenet-evaluate/previous.tsv", "untouched")
        out = self.w / "results/structural"
        out.mkdir(parents=True)
        write_table(
            out / "qc.tsv",
            [
                dict(
                    subject=self.sub,
                    session=self.ses,
                    measure=k,
                    processed=False,
                    numeric=False,
                    source_verified=False,
                    acquisition_available=True,
                    first_failure="no_processed_output",
                    technical_flags="",
                )
                for k in WMH
            ],
        )
        tool = root / "bin"
        self.env = dict(
            os.environ,
            PATH=f"{tool}:{os.environ['PATH']}",
            RF1_STRUCTURAL_OUT=str(root / "private"),
            TEST=str(root),
            PIP_NO_INDEX="1",
            RF1_STRUCTURAL_VENV=sys.prefix,
        )
        self.command = ["bash", str(CODE / "run_structural.sh"), "gaps"]
        if not (Path(sys.prefix) / "pyvenv.cfg").is_file():
            self.command = [
                sys.executable,
                "-B",
                str(CODE / "structural_phenotypes"),
                "gaps",
                "--output-root",
                str(root / "private"),
            ]
        data = np.zeros((64, 64, 32))
        data[9:11, 10, 10] = 1
        nii(root / "labels.nii.gz", data)
        nii(root / "prob.nii.gz", data * 0.9)
        nii(root / "wm.nii.gz", np.ones_like(data))
        self.calls = root / "calls"
        script = r"""#!/usr/bin/env bash
set -eu
case "$(basename "$0")" in
  prepare_truenet_data)
    echo prep >> "$TEST/calls"
    dest=${3#--outname=}
    cp "$TEST/wm.nii.gz" "$dest"_WMmask.nii.gz
    cp "$TEST/labels.nii.gz" "$dest"_T1.nii.gz
    cp "$TEST/labels.nii.gz" "$dest"_FLAIR.nii.gz ;;
  truenet)
    if [[ "$1" == --version ]]; then echo 'TrUE-Net 1.2.3'; exit 0; fi
    echo "$5" >> "$TEST/calls"
    cp "$TEST/prob.nii.gz" "$7/Predicted_probmap_truenet_sub-00015.nii.gz" ;;
  fslmaths) cp "$1" "$4" ;;
  fslstats) echo "2 6.000000" ;;
esac
"""
        for name in ("truenet", "fslmaths", "fslstats", "prepare_truenet_data"):
            write(tool / name, script).chmod(0o755)
        write(
            self.w / "code/deepwmh_all.sh",
            r"""set -eu
echo deep >> "$TEST/calls"
[[ "$OVERWRITE" == 0 && "$MAX_JOBS" == 1 && "$1" == 02 ]]
f=$(cat "$2")
base=$DEEPWMH_OUTROOT/sub-00015/ses-02
m=$base/002_Segmentations/003_postproc_fov/sub-00015_ses-02.nii.gz
mkdir -p "$(dirname "$m")" "$DEEPWMH_OUTROOT/logs"
cp "$TEST/labels.nii.gz" "$m"
log=$DEEPWMH_OUTROOT/logs/sub-00015_ses-02.log
echo "Command: apptainer exec fake_1.0.1.sif DeepWMH_predict -n sub-00015_ses-02 -i $f -o $base -m /model" > "$log"
printf 'subject\tsession\tstatus\tflair\toutput_seg\tvox\tmm3\tlog\tnote\nsub-00015\tses-02\tok\t%s\t%s\t2\t6.000000\t%s\t\n' "$f" "$m" "$log" > "$DEEPWMH_OUTROOT/deepwmh-summary_ses-02.tsv"
""",
        )

    def call(self, *args, status=0, subject="00015"):
        p = subprocess.run(
            self.command + ["--config", str(self.config), "--session", "02", "--subjects", subject, *args],
            env=self.env,
            capture_output=True,
            text=True,
            timeout=45,
        )
        self.assertEqual(p.returncode, status, p.stdout + p.stderr)
        self.assertEqual(self.legacy.read_text(), "untouched")
        return p.stdout

    def verify(self):
        st = Study(self.cfg, self.root)
        st.manifest["rule_supported"] = {}
        inventory(st)
        with patch("shutil.which", return_value=None):
            wmh(st)
        v = next(r for r in project(st)[0] if r["session"] == self.ses)
        self.assertEqual([v[k] for k in WMH], [6.0] * 5, [(r["flags"], r["path"]) for r in st.lesions])
        self.assertIsNone(v["wmh_global_mm3"])

    def test_preview_execute_reaudit_and_retry(self):
        self.call()
        self.assertFalse(self.calls.exists())
        self.call("--execute")
        self.verify()
        self.call("--execute")
        self.assertEqual(self.calls.read_text().splitlines(), ["deep", "prep", "mwsc", "ukbb"])

    def test_all_t1s_cached_no_implicit_choice(self):
        t2 = scan(self.s, self.sub, self.ses, "T1w", "_run-2", offset=2)
        self.call("--execute", status=3)
        self.assertFalse(list(self.d.glob("truenet-evaluate-fill-*")))
        self.call("--execute", "--choose-t1", "00015=" + t2.name)
        self.assertEqual(self.calls.read_text().splitlines().count("prep"), 2)
        self.verify()
        for p in self.d.glob("truenet-evaluate-fill-*/logs/*.provenance.json"):
            self.assertEqual(json.loads(p.read_text())["t1"], str(t2))

    def test_changed_T1_never_promoted(self):
        scan(self.s, self.sub, self.ses, "T1w", "_run-2", offset=2)
        self.call("--execute", status=3)
        scan(self.s, self.sub, self.ses, "T1w", "_run-1", offset=5)
        self.call("--execute", "--choose-t1", "00015=" + self.t1.name, status=2)
        self.assertFalse(list(self.d.glob("truenet-evaluate-fill-*")))

    def test_no_cross_visit_and_private_series_evidence(self):
        self.t1.unlink()
        scan(self.s, self.sub, "ses-01", "T1w")
        write(
            self.s / "bids/.heudiconv/00015/ses-02/info/dicominfo_ses-02.tsv",
            "protocol_name\tprivate\nMPRAGE\tPRIVATE\n",
        )
        report = self.call("--execute", status=3)
        self.assertIn("HeuDiConv table=1", report)
        self.assertNotIn("PRIVATE", report)
        self.assertEqual(self.calls.read_text(), "deep\n")

    def test_excluded_unlisted_or_invalid_request(self):
        self.call("--execute", subject="00017", status=2)
        self.call("--execute", subject="../17", status=2)
        (self.policy / "Smith-SRA-00015").mkdir()
        self.call("--execute", status=2)
        self.assertFalse(self.calls.exists())
