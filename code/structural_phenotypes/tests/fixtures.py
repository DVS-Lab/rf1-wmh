"""Entirely fabricated images, logs and source records. Always use a temporary root."""

import json
import hashlib
from pathlib import Path
import nibabel as nib
import numpy as np


def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def write(p, text):
    p.parent.mkdir(exist_ok=True, parents=True)
    p.write_text(text)
    return p


def nii(p, arr, affine=None, units="mm"):
    p.parent.mkdir(exist_ok=True, parents=True)
    image = nib.Nifti1Image(
        np.array(arr, dtype="float32"), np.diag([1, 1, 3, 1]) if affine is None else affine
    )
    image.header.set_xyzt_units(units)
    nib.save(image, p)
    return p


def phantom():
    x, y, z = np.indices((64, 64, 32))
    d = ((x - 32) / 28) ** 2 + ((y - 32) / 30) ** 2 + ((z - 16) / 14) ** 2
    vent = (((abs(x - 32) - 6) / 3) ** 2 + ((y - 32) / 11) ** 2 + ((z - 16) / 5) ** 2) < 1
    img = np.where(d < 1, 100 - 35 * d + 9 * np.cos(x / 2) * np.sin(y), 0)
    img[vent] = 15
    img[19:21, 27, 17] = 180
    return img


def scan(s, sub, ses, kind, run="", offset=0):
    filename = f"{sub}_{ses}{run}_{kind}"
    base = s / "bids" / sub / ses / "anat"
    write(
        base / (filename + ".json"),
        json.dumps(dict(ProtocolName="Mock 3T", SoftwareVersions="Synth", AgeAtScanYears=73)),
    )
    return nii(base / (filename + ".nii.gz"), phantom() + offset)


ETIV = (
    "# Measure EstimatedTotalIntraCranialVol, eTIV, Estimated Total Intracranial Volume, 1450000.00, mm^3\n"
)


def reconstruction(s, sub, refs, visual=False):
    fs = s / "derivatives/freesurfer" / sub
    write(
        fs.parent / "FreeSurferColorLUT.txt",
        "17 Left-Hippocampus 1 2 3 0\n53 Right-Hippocampus 1 2 3 0\n1006 ctx-lh-entorhinal 4 1 2 0\n2006 ctx-rh-entorhinal 4 1 2 0\n",
    )
    write(fs / "scripts/build-stamp.txt", "freesurfer-linux-test-7.4.1-mock\n")
    write(
        fs / "scripts/recon-all.log",
        "recon-all -s "
        + sub
        + " "
        + " ".join("-i " + str(p) for p in refs)
        + "\nrecon-all finished without error\n",
    )
    head = f"# subjectname {sub}\n# version 7.4.1\n" + ETIV
    write(
        fs / "stats/aseg.stats",
        head
        + """# TableCol  3 ColHeader Volume_mm3
# TableCol  3 Units mm^3
# ColHeaders Index StructName Volume_mm3 SegId NVoxels
11 Left-Hippocampus 3260.5 17 3000
27 Right-Hippocampus 3450.0 53 3550
""",
    )
    for side in ("lh", "rh"):
        write(
            fs / "stats" / (side + ".aparc.stats"),
            head
            + f"""# hemi {side}
# AnnotationFile ../label/{side}.aparc.annot
# TableCol  2 ColHeader SurfArea
# TableCol  2 Units mm^2
# TableCol  3 ColHeader GrayVol
# TableCol  3 Units mm^3
# TableCol  4 ColHeader ThickAvg
# TableCol  4 Units mm
# ColHeaders StructName SurfArea GrayVol ThickAvg NumVert
entorhinal 550 1440 3.212 820
""",
        )
    if visual:
        x, y, z = np.indices((64, 64, 64))
        base = ((x - 32) / 28) ** 2 + ((y - 32) / 30) ** 2 + ((z - 32) / 27) ** 2
        t = nib.MGHImage(
            np.where(base < 1, 110 - 45 * base + 8 * np.cos(z / 2), 0).astype("float32"), np.eye(4)
        )
        (fs / "mri").mkdir()
        nib.save(t, fs / "mri/T1.mgz")
        hip = ((abs(x - 32) - 10) / 4) ** 2 + ((y - 32) / 14) ** 2 + ((z - 26) / 3) ** 2 < 1
        ent = ((abs(x - 32) - 13) / 4) ** 2 + ((y - 39) / 10) ** 2 + ((z - 20) / 2) ** 2 < 1
        for name, mask, l, r in (("aseg", hip, 17, 53), ("aparc+aseg", ent, 1006, 2006)):
            arr = np.where(mask, np.where(x < 32, l, r), 0)
            nib.save(nib.MGHImage(arr.astype("int16"), np.eye(4)), fs / "mri" / (name + ".mgz"))
        (fs / "surf").mkdir()
        for side, c in [("lh", 18), ("rh", 46)]:
            for part, size in (("white", 10), ("pial", 13)):
                vertices = np.array(
                    [
                        [c - size, 32, 32],
                        [c + size, 32, 32],
                        [c, 12, 32],
                        [c, 52, 32],
                        [c, 32, 32 - size],
                        [c, 32, 32 + size],
                    ]
                )
                faces = np.array([[a, b, d] for a in [0, 1] for b in [2, 3] for d in [4, 5]])
                nib.freesurfer.write_geometry(
                    str(fs / "surf" / (side + "." + part)),
                    nib.affines.apply_affine(t.header.get_vox2ras_tkr(), vertices),
                    faces,
                )
    return fs


def deep(w, flair, status="ok", empty=False, summary=True, failed=False):
    sub, ses = flair.name.split("_")[:2]
    root = w / "derivatives/deepwmh"
    case = sub + "_" + ses
    base = root / sub / ses
    mask = np.zeros((64, 64, 32))
    if not empty:
        mask[19 : (22 if failed else 21), 27, 17] = 1
        if failed:
            mask[30, 32, 11] = 1
    out = nii(base / "002_Segmentations/003_postproc_fov" / (case + ".nii.gz"), mask)
    log = write(
        root / "logs" / (case + ".log"),
        f"Command: apptainer exec /models/mock_v1.2.3.sif DeepWMH_predict -i {flair} -n {case} -m /model -o {base} -g 0\n"
        + ("Traceback (most recent call last)\n" if failed else "DeepWMH finished successfully\n"),
    )
    if summary:
        p = root / ("deepwmh-summary_" + ses + ".tsv")
        head = (
            p.read_text()
            if p.exists()
            else "subject\tsession\tstatus\tflair\toutput_seg\tvox\tmm3\tlog\tnote\n"
        )
        write(
            p,
            head
            + f"{sub}\t{ses}\t{status}\t{flair}\t{out}\t{int(mask.sum())}\t{mask.sum()*3:.6f}\t{log}\t\n",
        )
    return out


def truenet(w, t1, flair):
    sub, ses = flair.name.split("_")[:2]
    root = w / "derivatives/truenet-evaluate"
    record = write(root / "logs" / "mock.log", "truenet evaluate succeeded\nfslstats map -l 0.5 -v\n")
    wm = np.ones((64, 64, 32))
    wm[19, 27, 17] = 0
    mask = nii(w / "derivatives/truenet-preprocess" / sub / ses / (sub + "_WMmask.nii.gz"), wm)
    evidence = []
    header = ["subject"]
    values = [sub[4:]]
    for model, n in (("mwsc", 3), ("ukbb", 5)):
        a = np.zeros(wm.shape)
        a[19 : 19 + n, 27, 17] = 0.8
        a[22, 18, 14] = 0.5
        unmasked = root / sub / model / ("Predicted_probmap_truenet_" + sub + ".nii.gz")
        for suffix in ("", "_wm"):
            p = (
                root
                / sub
                / model
                / ("Predicted_probmap_truenet_" + sub + ("_WMmasked" if suffix else "") + ".nii.gz")
            )
            b = a * wm if suffix else a
            nii(p, b)
            refs = [t1, flair]
            r = dict(
                subject=sub,
                session=ses,
                status="ok",
                version="test-1",
                model=model,
                variant=model + suffix,
                threshold=">0.5",
                output=str(p),
                run_record=str(record),
                flair=str(flair),
                t1=str(t1),
            )
            if suffix:
                refs.extend([mask, unmasked])
                r.update(wm_mask=str(mask), unmasked=str(unmasked), operation="-mas")
            r.update(
                inputs=list(map(str, refs)), sha256={str(ref): digest(ref) for ref in refs + [record, p]}
            )
            evidence.append(r)
            header.extend([model + suffix + "_vox", model + suffix + "_mm3"])
            count = int((b > 0.5).sum())
            values.extend([str(count), str(count * 3)])
    table = write(
        root / ("truenet-summary_" + ses + ".tsv"), "\t".join(header) + "\n" + "\t".join(values) + "\n"
    )
    return evidence, table


def fixture(tmp, complete=False):
    s, w = tmp / "sra", tmp / "wmh"
    sub, ses = "sub-00007", "ses-01"
    t1 = scan(s, sub, ses, "T1w")
    flair = scan(s, sub, ses, "FLAIR")
    write(s / "bids/participants.tsv", "participant_id\tage\nsub-00007\t73\n")
    (s / "derivatives/fmriprep").mkdir(parents=True)
    (tmp / "policy").mkdir()
    reconstruction(s, sub, [t1], True)
    deep(w, flair)
    ev, table = truenet(w, t1, flair)
    if not complete:
        alt = scan(s, sub, "ses-02", "FLAIR", offset=2)
        deep(w, alt, empty=True, summary=False)
        scan(s, "sub-00008", "ses-01", "T1w", offset=3)
        bad = scan(s, "sub-00009", "ses-01", "FLAIR", offset=5)
        deep(w, bad, status="failed", failed=True)
        write(table.with_name("truenet-summary_ses-02.tsv"), table.read_text())
    ledger = write(tmp / "ledger.json", json.dumps(ev))
    return write(
        tmp / "config.json",
        json.dumps(
            dict(
                sra_root=str(s), wmh_root=str(w), evidence=str(ledger), exclusions_root=str(tmp / "policy")
            )
        ),
    )
