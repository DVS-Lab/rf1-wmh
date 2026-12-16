"""Private, method-blinded baseline WMH comparison. Never promote audit evidence."""

from __future__ import annotations

from collections import Counter, defaultdict
from datetime import date
import gzip
import hashlib
import json
from pathlib import Path
import random
import re
import secrets
import shlex
import sys
import tempfile
import zipfile

import nibabel as nib
import numpy as np
from PIL import Image

from .core import IMAGE_ERRORS, TRUE, number, sha, write_table
from .diagnostics import rows
from .images import load, quantify, same_grid
from .inventory import source_exclusions
from .publish import load_ready

METHODS = ("deepwmh", *TRUE)
SLOTS = "ABCDE"
SESSION = "ses-01"
# Only these unresolved lineage conditions may enter an explicitly exploratory review.
HISTORICAL = {
    "unknown_session",
    "unbound_prediction",
    "unresolved_flair",
    "mask_unverified",
    "possible_visit_collision",
}
RATINGS = ("accept", "uncertain", "fail")
REASONS = ("none", "misses", "spill", "both", "alignment", "image", "other")


def subject_list(path):
    found = set()
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        raw = line.partition("#")[0].strip()
        if not raw:
            continue
        if not re.fullmatch(r"(?:sub-)?[0-9]{5}", raw):
            raise ValueError("Use a private list of five-digit IDs, one per line")
        found.add("sub-" + raw.removeprefix("sub-"))
    if not found:
        raise ValueError("Empty subject list")
    return found


def candidate_pool(run, requested, provisional):
    """Require a verified DeepWMH reference and one unambiguous baseline FLAIR."""
    release = run / "github"
    visits = {
        r["subject"]: r
        for r in rows(release, "visits.tsv", ("subject", "session", "deepwmh_mm3"))
        if r["session"] == SESSION and r["subject"] in requested
    }
    qc = {
        (r["subject"], r["measure"]): r
        for r in rows(release, "qc.tsv", ("measure", "source_verified"))
        if r["session"] == SESSION and r["subject"] in visits
    }
    flair = defaultdict(list)
    for a in rows(run, "acquisitions.tsv", ("subject", "session", "modality", "acquisition_id", "path")):
        if a["session"] == SESSION and a["modality"] == "FLAIR" and a["subject"] in visits:
            flair[a["subject"]].append(a)
    records = rows(
        run, "wmh_candidates.tsv", ("subject", "session", "variant", "estimate_id", "recomputed_mm3")
    )
    bound, maps, summaries = defaultdict(list), {}, {}
    for r in records:
        sub, ses, model = r["subject"], r["session"], r["variant"]
        if sub not in visits or model not in METHODS:
            continue
        if ses == SESSION and r.get("summary") and "duplicate_summary" not in r["flags"].split("|"):
            summaries[sub, model, r["summary"], r["line"]] = r
        if not r.get("path") or number(r["recomputed_mm3"]) is None:
            continue
        if ses == SESSION and not r["flags"] and number(r["candidate_mm3"]) is not None:
            bound[sub, model].append(r)
        elif not ses and model in TRUE and provisional:
            maps[r["estimate_id"]] = r

    # Search across collections, including archival copies. A map that matches
    # two visits or grids is unsafe even when only one visit was requested.
    matches = defaultdict(list)
    origins = defaultdict(set)
    if maps:
        for check in rows(
            run, "map_checks.tsv", ("estimate_id", "proposed_session", "count_match", "mm3_match")
        ):
            r = maps.get(check["estimate_id"])
            if not r or check["count_match"] != "True" or check["mm3_match"] != "True":
                continue
            for acq in check.get("matching_grids", "").split("|"):
                if not acq:
                    continue
                ses = check["proposed_session"]
                origins[r["resolved"]].add((ses, acq))
                if ses == SESSION:
                    matches[r["subject"], r["variant"], acq].append((r, check))

    pool, skipped = [], []
    for sub in sorted(requested):
        try:
            if sub not in visits:
                raise ValueError("baseline absent from release")
            if len(flair[sub]) != 1 or flair[sub][0]["flags"]:
                raise ValueError("absent, conflicting or ambiguous FLAIR")
            a = flair[sub][0]
            acq = a["acquisition_id"]
            selected, tentative = {}, False
            for m in METHODS:
                k = m + "_mm3"
                flags = set(qc[sub, k]["technical_flags"].split("|"))
                if flags & {
                    "possible_cross_visit_t1",
                    "map_matches_multiple_visits",
                    "mixed_inputs",
                    "competing_maps",
                    "failed_or_stale",
                }:
                    raise ValueError(m + " has conflicting evidence")
                if qc[sub, k]["source_verified"] == "True":
                    eligible = bound[sub, m]
                    if (
                        len(eligible) != 1
                        or eligible[0]["acquisition_id"] != acq
                        or number(eligible[0]["candidate_mm3"]) != number(visits[sub][k])
                    ):
                        raise ValueError(m + " has no unique verified match")
                    selected[m] = [eligible[0]]
                elif m == "deepwmh" or not provisional:
                    raise ValueError(m + " lacks verified source")
                else:
                    if not (flags & {"map_match_same_collection", "map_match_other_collection"}):
                        raise ValueError(m + " has no matched prediction")
                    candidates = {}
                    for r, c in matches[sub, m, acq]:
                        summary = summaries.get((sub, m, c.get("summary"), c.get("line")))
                        if not summary or set(summary["flags"].split("|")) - {"summary_only", ""}:
                            continue
                        if (
                            origins[r["resolved"]] != {(SESSION, acq)}
                            or set(r["flags"].split("|")) - HISTORICAL
                            or "possible_cross_visit_t1" in r["alerts"].split("|")
                            or c.get("mask_check") in {"masked_exceeds_unmasked", "mask_operation_mismatch"}
                        ):
                            continue
                        candidates[r["estimate_id"]] = dict(
                            r,
                            historical=c["summary"],
                            historical_line=c["line"],
                            mask_check=c.get("mask_check", ""),
                            reported_vox=summary["reported_vox"],
                            reported_mm3=summary["reported_mm3"],
                        )
                    if not candidates:
                        raise ValueError(m + " has no unambiguous historical match")
                    selected[m] = list(candidates.values())
                    tentative = True
            vol = {m: float(v[0]["recomputed_mm3"]) for m, v in selected.items()}
            pool.append(
                dict(
                    subject=sub,
                    flair=a,
                    maps=selected,
                    provisional=tentative,
                    burden=sorted(vol[k] for k in ("deepwmh", "mwsc", "ukbb"))[1],
                    spread=max(vol.values()) - min(vol.values()),
                    zero=min(vol.values()) == 0,
                )
            )
        except ValueError as exc:
            skipped.append(dict(subject=sub, reason=str(exc)))
    return pool, skipped


def sampling_order(pool, count, seed, older_from=None):
    """Separate a targeted quarter from protocol-balanced draws across burden thirds."""
    rng = random.Random(seed)
    pool = list(pool)
    rng.shuffle(pool)
    for i, row in enumerate(sorted(pool, key=lambda r: r["burden"])):
        row["band"] = ("low", "middle", "high")[3 * i // len(pool)]
    n = min(count, len(pool))
    if n == len(pool):
        return [(r, "all") for r in pool]
    targeted = sorted(pool, key=lambda r: (r["zero"], r["spread"]), reverse=True)[: n // 4]
    picked = [(r, "targeted") for r in targeted]
    for row in targeted:
        pool.remove(row)
    used = Counter()
    while pool:
        for band in ("low", "middle", "high"):
            options = [r for r in pool if r["band"] == band]
            if options:
                minimum = min(used[r["flair"]["protocol"]] for r in options)
                options = [r for r in options if used[r["flair"]["protocol"]] == minimum]
                # Use the parent audit's age preference only where the age is documented.
                ages = [number(r["flair"].get("age_years")) for r in options]
                weights = [
                    3 if older_from is not None and age is not None and age >= older_from else 1
                    for age in ages
                ]
                pick = rng.choices(options, weights=weights, k=1)[0]
                picked.append((pick, "stratified"))
                used[pick["flair"]["protocol"]] += 1
                pool.remove(pick)
    return picked


def fingerprint(data, path, digest=None):
    path = Path(path)
    fp = data["fingerprints"].get(str(path), {})
    if (
        not path.is_absolute()
        or not path.is_file()
        or (str(path.resolve()) != fp.get("resolved") or path.stat().st_size != fp.get("bytes"))
    ):
        raise ValueError("Missing or changed audit input")
    actual = sha(path)
    if fp.get("sha256"):
        if actual != fp["sha256"] or (digest is not None and actual != digest):
            raise ValueError("Input digest changed")
    elif (
        digest is not None
        or path.stat().st_mtime_ns > (Path(data["output"]) / "run_manifest.json").stat().st_mtime_ns
    ):
        raise ValueError("Input changed or lacks audit digest")
    return actual


def native(data, case):
    """Recheck all geometry and native values. Never interpolate a mask."""
    a = case["flair"]
    path = Path(a["path"])
    expected = Path(data["settings"]["sra_root"]) / "bids" / case["subject"] / SESSION / "anat"
    if path.parent != expected or not path.name.endswith(("_FLAIR.nii", "_FLAIR.nii.gz")):
        raise ValueError("Unexpected baseline FLAIR location")
    flair_hash = fingerprint(data, path)
    if a.get("content_sha256"):
        # The audit hashes decompressed FLAIR bytes when it must check for duplicate scans.
        contents = hashlib.sha256()
        with (gzip.open if path.suffix == ".gz" else open)(path, "rb") as stream:
            for chunk in iter(lambda: stream.read(1 << 20), b""):
                contents.update(chunk)
        if contents.hexdigest() != a["content_sha256"]:
            raise ValueError("FLAIR content changed")
    flair = load(path)
    if not np.allclose(flair.affine.ravel(), np.fromstring(a["affine_mm"], sep=" "), atol=1e-3, rtol=0):
        raise ValueError("FLAIR affine changed")
    canonical = nib.as_closest_canonical(flair)
    image = np.asarray(canonical.dataobj, dtype=np.float32)
    if not np.isfinite(image).all() or image.max() == image.min():
        raise ValueError("Unreadable FLAIR intensity")
    labels, evidence = {}, {}
    for m, records in case["maps"].items():
        refs = []
        for r in records:
            if not r.get("sha256"):
                raise ValueError("Missing mask digest")
            digest = fingerprint(data, r["path"], r["sha256"])
            if r.get("historical"):
                fingerprint(data, r["historical"])
            check = dict(r)
            img, arr, issues = quantify(r["path"], m == "deepwmh", check)
            same_grid(flair, img)
            if (
                issues
                or int(r["recomputed_vox"]) != int(np.count_nonzero(arr > 0.5))
                or float(r["recomputed_mm3"]) != check["recomputed_mm3"]
            ):
                raise ValueError("Volume check failed for " + m)
            # Apply the same permutation and flips to the validated common grid.
            perm = nib.orientations.io_orientation(flair.affine)
            mask = nib.orientations.apply_orientation(arr > 0.5, perm)
            if m in labels and not np.array_equal(labels[m], mask):
                raise ValueError("Different spatial predictions share summary for " + m)
            labels[m] = mask
            refs.append(
                dict(
                    id=r["estimate_id"],
                    sha256=digest,
                    lineage="provisional" if r.get("historical") else "verified",
                    mask_check=r.get("mask_check", ""),
                    summary=r.get("historical") or r.get("summary"),
                    line=r.get("historical_line") or r.get("line"),
                )
            )
        evidence[m] = refs
    for m in ("mwsc", "ukbb"):
        if np.any(labels[m + "_wm"] & ~labels[m]):
            raise ValueError("Masked prediction contains new voxels")
    return image, canonical.header.get_zooms(), labels, dict(flair_sha256=flair_hash, maps=evidence)


def edge(mask):
    """One-pixel inner boundary on this plane, including isolated voxels."""
    p = np.pad(mask, 1)
    inside = p[2:, 1:-1] & p[:-2, 1:-1] & p[1:-1, 2:] & p[1:-1, :-2]
    return mask & ~inside


def render(folder, image, zooms, labels, order):
    """Write two plain PNGs per axial slice. Every panel uses the same FLAIR pixels."""
    folder.mkdir(mode=0o700)
    w, h, n = image.shape
    sample = image[::2, ::2, :]
    lo, hi = np.percentile(sample, [1, 99.95])
    if hi <= lo:
        lo, hi = float(image.min()), float(image.max())
    total, split = [], []
    for z in range(n):
        # L on left, anterior up after the lossless RAS reorientation.
        plane = image[:, :, z].T[::-1]
        gray = np.clip((plane - lo) * (255.0 / (hi - lo)), 0, 255).astype(np.uint8)
        masks = [labels[m][:, :, z].T[::-1] for m in order]
        votes = np.sum(masks, axis=0, dtype=np.uint8)
        total.append(np.count_nonzero(votes))
        split.append(np.count_nonzero((votes > 0) & (votes < len(order))))
        outline = np.concatenate([edge(a) for a in masks], axis=1)
        overlay = Image.new("RGBA", (w * len(order), h), (53, 241, 207, 0))
        overlay.putalpha(Image.fromarray(outline.astype(np.uint8) * 255))
        Image.fromarray(gray).save(folder / f"{z}.png", compress_level=3)
        overlay.save(folder / f"{z}-o.png", compress_level=3)
    clear = min((i for i, v in enumerate(total) if not v), key=lambda i: abs(i - n // 2), default=None)
    return dict(
        id=folder.name,
        n=n,
        aspect=float(w * zooms[0] / (h * zooms[1])),
        peak=total.index(max(total)) if any(total) else None,
        diff=split.index(max(split)) if any(split) else None,
        clear=clear,
    )


def reader_hash(reader, packet, export=None):
    """Bind the presented stacks and viewer to the key, omitting the key's own identifier."""
    digest = hashlib.sha256()
    if reader.resolve() != reader:
        raise ValueError("Linked review folder")
    for p in sorted(reader.rglob("*")):
        if p.is_symlink():
            raise ValueError("Linked review asset")
        if p.is_file() and p.suffix in (".html", ".png"):
            rel = p.relative_to(reader).as_posix()
            data = p.read_bytes()
            if export is not None:
                export(rel, data)
            digest.update(rel.encode())
            if p.name == "index.html":
                if data.count(packet.encode()) != 1:
                    raise ValueError("Incorrect packet identifier in review page")
                data = data.replace(packet.encode(), b"__PACKET__")
            digest.update(hashlib.sha256(data).digest())
    return digest.hexdigest()


def check_policy(root, cases):
    if source_exclusions(root).intersection(c["subject"] for c in cases):
        raise ValueError("Exclusions changed. Stop review and regenerate after a new audit.")


def packet_key(dest, packet):
    if not re.fullmatch("[0-9a-f]{24}", packet):
        raise ValueError("Use the packet name or its 24-character identifier")
    folder = dest / ("blind-" + packet)
    key_path = folder / "coordinator/key.json"
    if key_path.resolve() != key_path or not key_path.is_file() or sha(key_path)[:24] != packet:
        raise ValueError("Missing or changed packet key. Check RF1_STRUCTURAL_OUT.")
    return folder, json.loads(key_path.read_text())


def check_reader(folder, packet, key, export=None):
    if reader_hash(folder / "reader", packet, export) != key["reader_sha256"]:
        raise ValueError("Review images or viewer changed. Stop review and check the original packet.")
    check_policy(key["exclusions_root"], key["cases"])


def mac_commands(archive, digest, host, packet):
    """Print commands for the operator. No network connection is made here."""
    remote = shlex.quote(host + ":" + str(archive))
    wrapper = Path(__file__).resolve().parent.parent / "run_structural.sh"
    score_command = shlex.join(
        [
            "env",
            "RF1_STRUCTURAL_OUT=" + str(archive.parent.parent),
            "RF1_STRUCTURAL_VENV=" + sys.prefix,
            "bash",
            str(wrapper),
            "blind-score",
            "--ratings",
            "-",
        ]
    )
    print(
        f"""
On your Mac, copy the entire block into Terminal to download, verify and open the reader:

(
  set -e
  umask 077
  folder=$(mktemp -d "$HOME/RF1-review.XXXXXXXX")
  cd "$folder"
  scp {remote} reader.zip
  echo '{digest}  reader.zip' | shasum -a 256 -c -
  unzip -q reader.zip
  pwd
  open "$PWD/{archive.stem}/index.html"
)

After all readers finish, run this separately on your Mac to send only the final R1 JSON for scoring.
Adjust the input filename if your browser saved it elsewhere.

ssh -T {host} {shlex.quote(score_command)} < "$HOME/Downloads/ratings-{packet}-R1.json"
"""
    )


def pack(dest, packet, host):
    """Export only the exact blinded viewer that was originally generated."""
    if not re.fullmatch(r"(?:[a-zA-Z0-9_][a-zA-Z0-9_.-]*@)?[a-zA-Z0-9_][a-zA-Z0-9_.-]*", host):
        raise ValueError("Use --ssh-host with your SSH alias or USER@HOST")
    if packet is None:
        choices = sorted(
            p.name
            for p in dest.glob("blind-*")
            if re.fullmatch("blind-[0-9a-f]{24}", p.name) and p.is_dir() and not p.is_symlink()
        )
        if not choices:
            raise ValueError("No completed packet here. Check RF1_STRUCTURAL_OUT or run blind first.")
        if len(choices) != 1:
            raise ValueError("Choose one packet with --packet NAME from " + ", ".join(choices))
        packet = choices[0]
    packet = packet.removeprefix("blind-")
    folder, key = packet_key(dest, packet)
    ids = {case["id"] for case in key["cases"]}
    check_policy(key["exclusions_root"], key["cases"])
    name = "rf1-reader-" + packet
    archive = folder / (name + ".zip")
    # Only release an archive after verifying the hashes of the exact bytes packaged.
    with tempfile.TemporaryDirectory(dir=folder, prefix=".packing-") as tmp:
        staged = Path(tmp) / archive.name
        with zipfile.ZipFile(staged, "x") as out:

            def add(rel, data):
                if rel != "index.html":
                    match = re.fullmatch(r"(c[0-9a-f]{16})/[0-9]+(?:-o)?\.png", rel)
                    if not match or match[1] not in ids:
                        raise ValueError("Unexpected file in the blinded viewer")
                # Fixed ZIP metadata excludes original times, permissions and filesystem paths.
                info = zipfile.ZipInfo(f"{name}/{rel}")
                info.external_attr = 0o100600 << 16
                out.writestr(info, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=1)

            check_reader(folder, packet, key, add)
        staged.chmod(0o600)
        digest = sha(staged)
        if archive.is_symlink() or (archive.exists() and (not archive.is_file() or sha(archive) != digest)):
            raise ValueError("Existing reader ZIP differs. Move it aside before exporting again.")
        if not archive.exists():
            staged.rename(archive)
    print(f"Private ZIP for {len(ids)} cases ({archive.stat().st_size / 2**20:.2f} MiB).")
    print("Contains scan images. Keep the ZIP and extracted viewer private and outside Git.")
    mac_commands(archive, digest, host, packet)
    return 0


def build(dest, sublist, provisional, count):
    requested = subject_list(sublist)
    data, _ = load_ready(dest)
    run = Path(data["output"])
    policy = data["settings"]["exclusions_root"]
    pool, holds = candidate_pool(run, requested, provisional)
    seed = data["settings"]["seed"]
    queue = sampling_order(pool, count, seed, data.get("older_descriptive_from"))
    print(
        f"{len(requested)} requested, {len(pool)} potential matches. Checking up to {min(len(pool),count)} cases serially.",
        flush=True,
    )
    rng = secrets.SystemRandom()
    with tempfile.TemporaryDirectory(prefix=".building-", dir=dest) as tmp:
        stage = Path(tmp) / "review"
        reader, coordinator = stage / "reader", stage / "coordinator"
        stage.mkdir(mode=0o700)
        reader.mkdir(mode=0o700)
        coordinator.mkdir(mode=0o700)
        paired = []
        for case, selection in queue:
            if len(paired) == count:
                break
            try:
                image, zooms, labels, evidence = native(data, case)
            except IMAGE_ERRORS as exc:
                holds.append(dict(subject=case["subject"], reason=str(exc)))
                continue
            code = "c" + secrets.token_hex(8)
            order = rng.sample(METHODS, len(METHODS))
            info = render(reader / code, image, zooms, labels, order)
            del image, labels
            row = dict(
                id=code,
                subject=case["subject"],
                session=SESSION,
                acquisition_id=case["flair"]["acquisition_id"],
                slots=dict(zip(SLOTS, order)),
                selection=selection,
                band=case["band"],
                provisional=case["provisional"],
                **evidence,
            )
            paired.append((info, row))
            print(f"Rendered {len(paired)} cases", flush=True)
        write_table(coordinator / "holds.tsv", holds, ("subject", "reason"))
        if not paired:
            folder = dest / ("blind-holds-" + secrets.token_hex(8))
            coordinator.rename(folder)
            hint = (
                "Check private holds and rerun the audit if inputs changed."
                if provisional
                else "Historical matches require --include-provisional."
            )
            raise ValueError(f"No eligible cases. {hint} See {folder/'holds.tsv'}")
        rng.shuffle(paired)
        public, private = zip(*paired)
        check_policy(policy, private)
        # Only opaque codes, slice indexes, dimensions and an opaque packet ID reach the viewer.
        template = Path(__file__).with_name("blind_viewer.html").read_text(encoding="utf-8")
        html = template.replace("__PUBLIC_DATA__", json.dumps(public, allow_nan=False))
        page = reader / "index.html"
        page.write_text(html, encoding="utf-8")
        key = dict(
            cases=private,
            run=run.name,
            manifest=sha(run / "run_manifest.json"),
            exclusions_root=policy,
            seed=seed,
            requested=len(requested),
            limit=count,
            eligible_before_checks=len(pool),
            include_provisional=provisional,
            reader_sha256=reader_hash(reader, "__PACKET__"),
        )
        key_path = coordinator / "key.json"
        key_path.write_text(json.dumps(key, indent=2, allow_nan=False) + "\n")
        packet = sha(key_path)[:24]
        page.write_text(html.replace("__PACKET__", packet), encoding="utf-8")
        final = dest / ("blind-" + packet)
        stage.rename(final)
    print(
        f"Built {len(paired)} cases, {len(holds)} held, {len(requested)-len(holds)-len(paired)} unsampled."
    )
    print("Open on Linux2:", (final / "reader/index.html").as_uri())
    print("For a private offline copy, run bash code/run_structural.sh blind-pack --packet", packet)
    print("Keep the original packet on Linux2. Leave coordinator/ closed until all readers finish.")
    return 0


def unique_object(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("Duplicate field in ratings")
    return obj


def complete_ratings(path):
    raw = sys.stdin.read() if path == Path("-") else path.read_text(encoding="utf-8")
    review = json.loads(raw, object_pairs_hook=unique_object)
    if (
        not isinstance(review, dict)
        or set(review) != {"packet", "reviewer", "date", "complete", "ratings"}
        or review["complete"] is not True
        or not isinstance(review["ratings"], dict)
    ):
        raise ValueError("Use Finish in the viewer to export a complete review")
    if (
        not isinstance(review["packet"], str)
        or not re.fullmatch("[0-9a-f]{24}", review["packet"])
        or not isinstance(review["reviewer"], str)
        or not re.fullmatch("R[0-9]{1,3}", review["reviewer"])
    ):
        raise ValueError("Invalid packet or reader code")
    if date.fromisoformat(str(review["date"])).isoformat() != review["date"]:
        raise ValueError("Invalid review date")
    for slots in review["ratings"].values():
        if not isinstance(slots, dict) or set(slots) != set(SLOTS):
            raise ValueError("Expected one rating per slot")
        for item in slots.values():
            if (
                not isinstance(item, dict)
                or set(item) != {"rating", "reason"}
                or item["rating"] not in RATINGS
                or item["reason"] not in REASONS
                or (item["rating"] == "accept") != (item["reason"] == "none")
            ):
                raise ValueError("Expected accept or an uncertain/fail rating with a reason")
    return review


def score(dest, path):
    review = complete_ratings(path)
    packet = review["packet"]
    folder, key = packet_key(dest, packet)
    coordinator = folder / "coordinator"
    cases = key["cases"]
    if set(review["ratings"]) != {c["id"] for c in cases} or not cases:
        raise ValueError("Incomplete review or wrong packet")
    check_reader(folder, packet, key)
    decoded, totals = [], defaultdict(Counter)
    for case in cases:
        for slot, method in case["slots"].items():
            item = review["ratings"][case["id"]][slot]
            lineage = case["maps"][method][0]["lineage"]
            decoded.append(
                dict(
                    packet=packet,
                    reader=review["reviewer"],
                    date=review["date"],
                    case=case["id"],
                    subject=case["subject"],
                    session=case["session"],
                    slot=slot,
                    method=method,
                    source=lineage,
                    provisional_case=case["provisional"],
                    selection=case["selection"],
                    band=case["band"],
                    **item,
                    second_review=item["rating"] != "accept",
                )
            )
            group = (case["selection"], case["provisional"], method, lineage)
            totals[group][item["rating"]] += 1
            totals[group][item["reason"]] += 1
    summary = []
    for (selection, provisional, method, lineage), counter in sorted(totals.items()):
        summary.append(
            dict(
                selection=selection,
                provisional_case=provisional,
                method=method,
                source=lineage,
                cases=sum(counter[r] for r in RATINGS),
                **{r: counter[r] for r in (*RATINGS, *REASONS[1:])},
            )
        )
    with tempfile.TemporaryDirectory(dir=coordinator, prefix=".scoring-") as tmp:
        stage = Path(tmp) / "scores"
        stage.mkdir(mode=0o700)
        write_table(stage / "decoded.tsv", decoded)
        write_table(stage / "summary.tsv", summary)
        (stage / "ratings.json").write_text(json.dumps(review, indent=2) + "\n")
        result = coordinator / ("scores-" + review["reviewer"] + "-" + secrets.token_hex(5))
        stage.rename(result)
    print(f"Decoded {len(decoded)} ratings, {sum(r['second_review'] for r in decoded)} for second review.")
    print("Private decoded.tsv and summary.tsv:", result)
    return 0
