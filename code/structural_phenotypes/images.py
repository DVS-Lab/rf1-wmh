"""Physical-space checks and an independent native volume calculation."""

from __future__ import annotations

import math
from pathlib import Path
import shutil
import subprocess
import tempfile
from decimal import Decimal

import nibabel as nib
import numpy as np

from .core import number, MISSING


def load(path, data=False):
    try:
        img = nib.load(path)
        if len(img.shape) != 3 or min(img.shape) < 1:
            raise ValueError("not_3d")
        if not isinstance(img, (nib.Nifti1Image, nib.Nifti2Image)):
            raise ValueError("not_nifti")
        if img.header.get_xyzt_units()[0] != "mm":
            raise ValueError("spatial_units_not_mm")
        q, qc = img.get_qform(coded=True)
        s, sc = img.get_sform(coded=True)
        if not (qc or sc):
            raise ValueError("no_coded_affine")
        if qc and sc and not np.allclose(q, s, rtol=0, atol=1e-3):
            raise ValueError("qform_sform_conflict")
        mat = img.affine[:3, :3]
        sizes = img.header.get_zooms()
        det = abs(np.linalg.det(mat))
        if (
            not np.isfinite(img.affine).all()
            or not det > 0
            or None in nib.aff2axcodes(img.affine)
            or not np.allclose(np.linalg.norm(mat, axis=0), sizes, rtol=1e-5, atol=1e-6)
            or not math.isclose(det, math.prod(map(float, sizes)), rel_tol=1e-5)
        ):
            raise ValueError("invalid_affine_or_voxel_size")
        if data:
            values = np.asanyarray(img.dataobj)
            if not np.isfinite(values).all():
                raise ValueError("nonfinite")
            return img, values
        return img
    except Exception as exc:
        # Different nibabel backends raise different format and decompression errors.
        raise ValueError(str(exc)) from exc


def geometry(img):
    # Scalar triple product is the 3 by 3 determinant without a log/exp round trip.
    x, y, z = img.affine[:3, :3].T
    return dict(
        shape="x".join(map(str, img.shape)),
        orientation="".join(nib.aff2axcodes(img.affine)),
        zooms_mm=" ".join(map(str, img.header.get_zooms())),
        affine_mm=" ".join(map(str, img.affine.ravel())),
        voxel_mm3=abs(float(x @ np.cross(y, z))),
        header_mm3=math.prod(map(float, img.header.get_zooms())),
        slope=float(img.dataobj.slope),
        intercept=float(img.dataobj.inter),
    )


def same_grid(a, b):
    if a.shape != b.shape or not np.allclose(a.affine, b.affine, rtol=0, atol=1e-3):
        raise ValueError("grid_mismatch")


def check_grid(st, estimate, output, raw, record):
    """A changed grid needs a hash-bound corresponding image and world transform.

    Accept only a documented rigid reorientation of the full sampling lattice.
    Resampled/cropped/corrected images with no exact correspondence need review.
    """
    src = load(raw)
    if not record.get("corresponding_flair"):
        same_grid(src, output)
        return raw
    other, transform = record["corresponding_flair"], record["transform"]
    for ref in (other, transform):
        if ref not in record["inputs"]:
            raise ValueError("unbound_transform")
    grid = load(other)
    same_grid(grid, output)
    world = np.loadtxt(transform)
    if (
        world.shape != (4, 4)
        or not np.allclose(world[3], [0, 0, 0, 1])
        or not np.allclose(world[:3, :3].T @ world[:3, :3], np.eye(3), atol=1e-5)
        or np.linalg.det(world[:3, :3]) < 0
    ):
        raise ValueError("invalid_rigid_transform")
    vox = np.linalg.inv(grid.affine) @ world @ src.affine
    perm = np.rint(vox[:3, :3])
    if (
        not np.allclose(vox[:3, :3], perm, atol=1e-4)
        or not np.array_equal(perm.T @ perm, np.eye(3))
        or not np.array_equal(abs(perm) @ src.shape, grid.shape)
        or not np.allclose(vox[:3, 3], np.where(perm.sum(1) < 0, np.array(grid.shape) - 1, 0), atol=1e-3)
    ):
        raise ValueError("unexplained_processing_grid")
    st.link(estimate, "corresponding_flair", other)
    st.link(estimate, "source_ras_to_grid_ras", transform)
    return other


def fsl(path, deep=False):
    cmd = ["fslstats", str(path)] + (["-V"] if deep else ["-l", "0.5", "-v"])
    vals = subprocess.run(cmd, timeout=90, capture_output=True, check=True, text=True).stdout.split()
    return int(vals[0]), float(vals[1])


def probe_fsl(out):
    if not shutil.which("fslstats"):
        return "unavailable"
    with tempfile.TemporaryDirectory(dir=out) as d:
        p = Path(d) / "boundary.nii.gz"
        image = nib.Nifti1Image(
            np.array([0, 0.499, 0.5, 0.501, 1, 0], np.float32).reshape(1, 2, 3), np.diag([1, 1, 3, 1])
        )
        image.header.set_xyzt_units("mm")
        nib.save(image, p)
        try:
            return "pass" if fsl(p) == (2, 6.0) else "boundary_mismatch"
        except (subprocess.SubprocessError, OSError, IndexError, ValueError):
            return "command_failed"


def agrees(raw, actual, header):
    value = number(raw)
    if value is None:
        return False
    # Half a reported unit, float32 header rounding, and observed determinant drift.
    last = Decimal(str(raw)).as_tuple().exponent
    tolerance = 0.5 * 10.0 ** min(last, 10) + 5e-7 * abs(header) + abs(header - actual)
    return abs(value - actual) <= tolerance and (value == 0) == (actual == 0)


def endpoint_count(img):
    """Recognize the precise integer representation of a saved floating 0/1 array.

    No intensity threshold or rounding. Every stored code must be a dtype endpoint.
    Reject constant images, intermediate codes and arbitrary two-level encodings.
    """
    proxy = img.dataobj
    dtype = img.get_data_dtype()
    if dtype.kind not in "ui" or dtype.itemsize > 2:
        return None
    limits = np.iinfo(dtype)
    low, high = int(limits.min), int(limits.max)
    slope = float(np.float32(1.0 / (high - low)))
    intercept = float(np.float32(-low / (high - low)))
    if (proxy.slope, proxy.inter) != (slope, intercept) or low * slope + intercept != 0:
        return None
    if not 0 < abs(high * slope + intercept - 1) <= np.finfo(np.float32).eps:
        return None
    raw = proxy.get_unscaled()
    if not ((raw == low) | (raw == high)).all():
        return None
    count = int(np.count_nonzero(raw == high))
    return count if 0 < count < raw.size else None


def quantify(path, deep, row):
    img, a = load(path, True)
    row.update(geometry(img), minimum=float(a.min()), maximum=float(a.max()))
    if deep:
        if ((a == 0) | (a == 1)).all():
            row["mask_encoding"] = "binary_0_1"
            n = int(np.count_nonzero(a))
        else:
            # Accept only the observed 8-bit encoding. Check the raw labels
            # and exact scaling before counting. Never threshold a probability.
            n = endpoint_count(img) if img.get_data_dtype() == np.uint8 else None
            if n is None:
                raise ValueError("nonbinary")
            row["mask_encoding"] = "uint8_0_255_scaled"
    else:
        if a.min() < 0 or a.max() > 1:
            raise ValueError("invalid_probability_scale")
        n = int(np.count_nonzero(a > 0.5))
    vol = n * row["voxel_mm3"]
    row.update(recomputed_vox=n, recomputed_mm3=vol)
    issues = []
    # Reopen and use a separate histogram split and header voxel product.
    b = np.asarray(nib.load(path).dataobj)
    count = int(b.size - (b <= (0 if deep else 0.5)).sum())
    header = count * row["header_mm3"]
    row.update(independent_vox=count, independent_mm3=header)
    if count != n or not math.isclose(header, vol, rel_tol=1e-5):
        issues.append("independent_read_mismatch")
    for col in ("reported_vox", "reported_mm3"):
        raw = row.get(col, "")
        if str(raw).lower() in MISSING:
            continue
        if col.endswith("_vox"):
            if number(raw) != n:
                issues.append("count_mismatch")
        elif not agrees(raw, vol, header):
            issues.append("volume_mismatch")
    if shutil.which("fslstats"):
        try:
            vox, mm3 = fsl(path, deep)
            row.update(fsl_vox=vox, fsl_mm3=mm3)
            if vox != n or not agrees(f"{mm3:.6f}", vol, header):
                issues.append("fsl_disagreement")
        except (OSError, ValueError, IndexError, subprocess.SubprocessError):
            issues.append("fsl_failed")
    return img, a, issues


def check_masked(img, a, unmasked, mask):
    prob, b = load(unmasked, True)
    wm, m = load(mask, True)
    same_grid(img, prob)
    same_grid(img, wm)
    if b.min() < 0 or b.max() > 1 or not ((m == 0) | (m == 1)).all():
        raise ValueError("invalid_mask_inputs")
    if np.count_nonzero(a > 0.5) > np.count_nonzero(b > 0.5):
        raise ValueError("masked_exceeds_unmasked")
    if not np.allclose(a, b * (m > 0), rtol=0, atol=1e-6) or not np.array_equal(
        a > 0.5, (b > 0.5) & (m > 0)
    ):
        raise ValueError("mask_operation_mismatch")
