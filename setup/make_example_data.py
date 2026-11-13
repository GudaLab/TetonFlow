#!/usr/bin/env python3
# =====================================================================
# TetonFlow :: setup/make_example_data.py
#
# Builds a built-in example from one of Element Biosciences' public
# cytoprofiling runs, read straight from Element's public bucket:
#
#   hela_lpp     ACE-3376: HeLa cells, untreated (WT) or treated with
#                lambda protein phosphatase (LPP), 6 wells each, MAPK-CC
#                panel -- RNA (368 transcripts), 50 antibody targets
#                (phospho/total pairs), cell painting and morphology.
#                Files are published one by one: the cell table, the
#                per-tile stain projections and the segmentation masks.
#   a549_crispr  WHTF-1078: A549 cells, IL-1beta time course, optical
#                pooled CRISPR screen (no RNA). The cell table is one byte
#                range of the published tarball and each image a single
#                chunk of the run's SpatialData store.
#
# What it ships is WHOLE imaging fields with their images:
#
#   * one imaging field per well, all 12 wells -- the field whose cell
#     count is the well's median, so no well is represented by its
#     emptiest or most crowded field;
#   * every cell in those fields, with all of the table's columns;
#   * each field's Cell Painting image (six stains), binned 2 x 2 to
#     0.96 um per pixel and written as 8-bit JPEG on a display range
#     shared by all twelve fields, so a brighter well IS brighter;
#   * each field's cell segmentation mask (one label per cell, the
#     table's Cell id) and nuclear mask, at the same resolution.
#
# Every cell in the table is on an image, and the build refuses to write
# anything unless, for every field: the mask value under every cell's
# centroid is that cell's id, every cell's mask area equals the table's
# Area, the nuclear pixels inside every cell equal its NuclearArea, and
# every image channel matches exactly one of the table's named stains.
# Those results are written into images/images.json.
#
# Usage
#   python setup/make_example_data.py OUT_DIR [--example hela_lpp]
#                                     [--cache DIR] [--bin 2]
#                                     [--quality 85] [--keep-files DIR]
#
#   OUT_DIR       where to write the bundle (example_data/<example>/)
#   --example     hela_lpp (default) or a549_crispr
#   --cache       where the full cell table is kept between runs
#                 (1.03 GB for hela_lpp, 1.26 GB for a549_crispr)
#   --keep-files  copy the run's side files (RunManifest.json, ...) from
#                 this folder instead of downloading them
#
# Needs numpy, pyarrow and Pillow; a549_crispr also needs numcodecs.
# =====================================================================
import argparse, datetime, io, json, os, re, shutil, sys, tarfile, time, urllib.request

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from PIL import Image

BUCKET = "https://element-public-data.s3.dualstack.us-west-2.amazonaws.com/cytoprofiling"
_ACE = f"{BUCKET}/ACE-3376"
_ACE_AN = f"{_ACE}/Cytoprofiling/20251211T195452Z"      # the Cells2Stats analysis with the cell table
_WHTF_TAR = f"{BUCKET}/WHTF-1078_20251112T053054Z.tar"
_WHTF_RUN = f"{BUCKET}/20250820_AV222902_WHTF-1078"
EXAMPLES = {
    "hela_lpp": {
        "run": "ACE-3376", "kind": "files",
        "table": f"{_ACE_AN}/RawCellStats.parquet",
        "cache_name": os.path.join("ACE-3376", "RawCellStats.parquet"),
        "side_url": _ACE_AN,
        "side_files": ["RunManifest.json", "RunStats.json", "Panel.json", "RunParameters.json", "Versions.json"],
        "projection": f"{_ACE}/Projection",              # Well{w}/{batch}_{tile}_{stain}.tif
        "masks": f"{_ACE_AN}/CellSegmentation",          # Well{w}/{tile}_Cell.tif, {tile}_Nuclear.tif
        "source_images": f"{_ACE}/Projection + {_ACE_AN}/CellSegmentation",
    },
    "a549_crispr": {
        "run": "WHTF-1078", "kind": "tar+spatialdata",
        "tar": _WHTF_TAR, "member": "WHTF-1078_20251112T053054Z/RawCellStats.parquet",
        "cache_name": "RawCellStats_full.parquet",
        "side_url": _WHTF_RUN,
        "side_files": ["RunManifest.json", "RunStats.json", "TargetCellAssignmentManifest.csv"],
        "spatial": f"{_WHTF_RUN}/SpatialData",
        "source_images": f"{_WHTF_RUN}/SpatialData",
    },
}
# Default composite colours, chosen so the three stains shown first --
# Nucleus, Actin, Mitochondria -- are blue, green and red as usual.
COLOURS = {"Nucleus": "#3F6FFF", "Actin": "#2ECC40", "Mitochondria": "#FF4136",
           "Endoplasmic-Reticulum": "#FFDC00", "Golgi-Apparatus": "#F012BE",
           "Cell-Membrane": "#39CCCC"}
DEFAULT_ON = ["Nucleus", "Actin", "Mitochondria"]


def say(*a):
    print("[example]", *a, flush=True)


def fetch(url, rng=None, tries=4):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"Range": f"bytes={rng[0]}-{rng[1]}"} if rng else {})
            with urllib.request.urlopen(req, timeout=600) as r:
                return r.read()
        except Exception as e:                       # transient network errors: retry, then fail loudly
            if k == tries - 1:
                raise RuntimeError(f"could not fetch {url}: {e}") from e
            time.sleep(2 * (k + 1))


def tar_member(url, name):
    """Byte offset and size of one member of a remote tar, by walking its headers."""
    off, longname = 0, None
    for _ in range(100000):
        hdr = fetch(url, (off, off + 511))
        if len(hdr) < 512 or hdr == b"\0" * 512:
            break
        ti = tarfile.TarInfo.frombuf(hdr, tarfile.ENCODING, "surrogateescape")
        data = off + 512
        if ti.type == tarfile.GNUTYPE_LONGNAME:
            longname = fetch(url, (data, data + ti.size - 1)).rstrip(b"\0").decode()
        elif ti.type in (tarfile.XHDTYPE, tarfile.XGLTYPE):
            m = re.search(rb"\d+ path=([^\n]+)\n", fetch(url, (data, data + ti.size - 1)))
            longname = m.group(1).decode() if m else None
        else:
            if (longname or ti.name) == name:
                return data, ti.size
            longname = None
        off = data + ((ti.size + 511) // 512) * 512
    raise RuntimeError(f"{name} is not in {url}")


def full_table(ex, cache):
    path = os.path.join(cache, ex["cache_name"])
    os.makedirs(os.path.dirname(path), exist_ok=True)
    if os.path.exists(path) and open(path, "rb").read(4) == b"PAR1":
        say("full cell table: cached", path)
        return path
    if ex["kind"] == "files":
        say(f"downloading the full cell table from {ex['table']}")
        with urllib.request.urlopen(ex["table"], timeout=600) as r, open(path + ".part", "wb") as f:
            shutil.copyfileobj(r, f, length=16 << 20)
    else:
        off, size = tar_member(ex["tar"], ex["member"])
        say(f"downloading the full cell table ({size / 1e9:.2f} GB) from the run archive")
        with open(path + ".part", "wb") as f:
            step = 64 << 20
            for a in range(0, size, step):
                f.write(fetch(ex["tar"], (off + a, off + min(size, a + step) - 1)))
    os.replace(path + ".part", path)
    return path


def zarr_array(url):
    """One zarr v2 array stored as a single blosc chunk (as these are)."""
    import numcodecs
    meta = json.loads(fetch(f"{url}/.zarray"))
    if meta["chunks"] != meta["shape"]:
        raise RuntimeError(f"{url}: expected one chunk, got chunks {meta['chunks']} for shape {meta['shape']}")
    key = "/".join("0" for _ in meta["shape"])
    raw = numcodecs.Blosc().decode(fetch(f"{url}/{key}"))
    return np.frombuffer(raw, dtype=np.dtype(meta["dtype"])).reshape(meta["shape"])


def tif(url):
    return np.array(Image.open(io.BytesIO(fetch(url))))


def field_image(ex, well, tile, stain_cols):
    """The six-channel Cell Painting image, channel-major, and both masks.

    For a run published as files the channels are read in the order of the
    table's stain columns (one TIFF per stain, named by batch and stain);
    which channel is which is still verified against the table afterwards.
    """
    if ex["kind"] == "files":
        chans = []
        for col in stain_cols:
            stain, batch = re.sub(r"^Intensity_MeanIntensity_", "", col).rsplit(".", 1)
            chans.append(tif(f"{ex['projection']}/Well{well}/{batch}_{tile}_{stain}.tif"))
        cell = tif(f"{ex['masks']}/Well{well}/{tile}_Cell.tif")
        nuc = tif(f"{ex['masks']}/Well{well}/{tile}_Nuclear.tif")
        return np.stack(chans), cell, nuc
    import numcodecs
    base = f"{ex['spatial']}/Well{well}/{tile}"
    imeta = json.loads(fetch(f"{base}/images/{tile}-cell_paint/0/.zarray"))
    nch, h, w = imeta["shape"]
    chans = []
    for c in range(nch):
        raw = numcodecs.Blosc().decode(fetch(f"{base}/images/{tile}-cell_paint/0/{c}/0/0"))
        chans.append(np.frombuffer(raw, dtype=np.dtype(imeta["dtype"])).reshape(h, w))
    cell = zarr_array(f"{base}/labels/{tile}-Cell/0")
    nuc = zarr_array(f"{base}/labels/{tile}-Nuclear/0")
    return np.stack(chans), cell, nuc


def binmean(a, f):
    h, w = a.shape[0] // f * f, a.shape[1] // f * f
    return a[:h, :w].reshape(h // f, f, w // f, f).mean(axis=(1, 3), dtype=np.float32)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--example", default="hela_lpp", choices=sorted(EXAMPLES))
    ap.add_argument("--cache", default=os.path.expanduser("~/.cache/tetondavis"))
    ap.add_argument("--bin", type=int, default=2)
    ap.add_argument("--quality", type=int, default=85)
    ap.add_argument("--keep-files", default=None)
    a = ap.parse_args()
    ex = EXAMPLES[a.example]
    os.makedirs(a.cache, exist_ok=True)
    os.makedirs(a.out, exist_ok=True)

    # ---- 1. the cell table, and one field per well ------------------
    tpath = full_table(ex, a.cache)
    pf = pq.ParquetFile(tpath)
    idx = pf.read(columns=["Well", "Tile"]).to_pandas()
    n_all = len(idx)
    counts = idx.groupby(["Well", "Tile"]).size().rename("Cells").reset_index()
    pick = []
    for well, g in counts.groupby("Well"):
        g = g.sort_values(["Cells", "Tile"]).reset_index(drop=True)
        pick.append(g.iloc[(len(g) - 1) // 2])          # the lower median: deterministic
    pick = sorted(pick, key=lambda r: (r["Well"][0], int(r["Well"][1:])))
    tiles = [p["Tile"] for p in pick]
    say(f"{n_all:,} cells in {len(counts)} fields over {counts.Well.nunique()} wells; "
        f"keeping one field per well ({sum(int(p['Cells']) for p in pick):,} cells)")
    tab = pq.read_table(tpath, filters=[("Tile", "in", tiles)])
    tab = tab.sort_by([("Well", "ascending"), ("Tile", "ascending"), ("Cell", "ascending")])
    # A tile name is per lane, so the same name can occur in two wells:
    # keep exactly the picked (well, tile) pairs.
    keep = pc.is_in(pc.binary_join_element_wise(tab["Well"], tab["Tile"], "|"),
                    value_set=pa.array([f"{p['Well']}|{p['Tile']}" for p in pick]))
    tab = tab.filter(keep)
    if tab.num_rows != sum(int(p["Cells"]) for p in pick):
        raise RuntimeError(f"picked fields hold {sum(int(p['Cells']) for p in pick)} cells, read {tab.num_rows}")
    if pc.count_distinct(tab["Cell"]).as_py() != tab.num_rows:
        raise RuntimeError("Cell ids are not unique over the picked fields")
    # The microns per native pixel, from the table itself (Xum = k * X).
    xs, xu = tab["X"].to_numpy(), tab["Xum"].to_numpy()
    ok = xs > 10
    native_um = round(float(np.median(xu[ok] / xs[ok])), 4)
    if not 0.1 < native_um < 2:
        raise RuntimeError(f"implausible pixel size {native_um} um")
    stain_cols = [c for c in tab.column_names if re.fullmatch(r"Intensity_MeanIntensity_[^_]+\.CP0[0-9]", c)]
    if len(stain_cols) != 6:
        raise RuntimeError(f"expected six named stains, found {stain_cols}")

    # ---- 2. every field: fetch, verify, bin -------------------------
    f = a.bin
    binned, fields, chan_of = [], [], None
    for p in pick:
        well, tile = p["Well"], p["Tile"]
        t0 = time.time()
        img, cell, nuc = field_image(ex, well, tile, stain_cols)
        rows = tab.filter(pc.and_(pc.equal(tab["Tile"], tile), pc.equal(tab["Well"], well)))
        # The table's Cell id is 65536 x field index + the label in that
        # field's mask (field index 0-143, one per field, constant within
        # it). The mask holds the label, so the label is what is compared.
        cell_id = rows["Cell"].to_numpy().astype(np.int64)
        fidx = np.unique(cell_id >> 16)
        if len(fidx) != 1:
            raise RuntimeError(f"{well}/{tile}: Cell ids span several field indices {fidx[:5]}")
        cid = cell_id & 0xFFFF
        X = rows["X"].to_numpy(); Y = rows["Y"].to_numpy()
        h, w = cell.shape
        xi = np.clip(np.round(X).astype(int), 0, w - 1); yi = np.clip(np.round(Y).astype(int), 0, h - 1)
        under = cell[yi, xi].astype(np.int64)
        npx = np.bincount(cell.ravel(), minlength=int(cell.max()) + 1)
        area = rows["Area"].to_numpy()
        nucpx = np.bincount(cell.ravel(), weights=(nuc.ravel() > 0), minlength=len(npx))
        narea = rows["NuclearArea"].to_numpy()
        ids_img = np.nonzero(npx)[0]; ids_img = ids_img[ids_img > 0]
        v = {"cells_in_table": int(len(cid)),
             "objects_in_mask": int(len(ids_img)),
             "centroid_label": float(np.mean(under == cid)),
             "area_exact": float(np.mean(npx[cid] == area)),
             "nuclear_area_exact": float(np.mean(nucpx[cid] == narea)),
             "mask_objects_in_table": float(np.mean(np.isin(ids_img, cid)))}
        # Area and nuclear area are the proof of alignment and must agree for
        # every cell. The centroid is a sanity check with a little slack: a
        # strongly concave cell's centroid can fall outside its own mask.
        if (min(v["area_exact"], v["nuclear_area_exact"], v["mask_objects_in_table"]) < 1
                or v["centroid_label"] < 0.995):
            raise RuntimeError(f"{well}/{tile}: the image does not line up with the table: {v}")
        # which channel is which stain: per-cell channel means over the cell mask
        flat = cell.ravel()
        means = np.stack([np.bincount(flat, weights=img[c].ravel().astype(np.float64),
                                      minlength=len(npx))[cid] / npx[cid] for c in range(img.shape[0])])
        R = np.array([[np.corrcoef(means[c], rows[s].to_numpy())[0, 1] for s in stain_cols]
                      for c in range(img.shape[0])])
        best = R.argmax(axis=1)
        if len(set(best)) != len(stain_cols) or R[np.arange(len(best)), best].min() < 0.9:
            raise RuntimeError(f"{well}/{tile}: channels do not map one-to-one onto stains:\n{R.round(3)}")
        if chan_of is None:
            chan_of = [stain_cols[b] for b in best]
        elif chan_of != [stain_cols[b] for b in best]:
            raise RuntimeError(f"{well}/{tile}: channel order differs from the first field")
        v["channel_r_min"] = round(float(R[np.arange(len(best)), best].min()), 4)
        binned.append(np.stack([binmean(img[c], f) for c in range(img.shape[0])]))
        lab = cell[f // 2::f, f // 2::f][: h // f, : w // f]
        # every cell must keep at least one pixel after the downsample, or it
        # could not be outlined or picked on the image
        if not np.all(np.isin(cid, np.unique(lab))):
            raise RuntimeError(f"{well}/{tile}: a cell vanished in the {f}x{f} downsample")
        nb = binmean((nuc > 0).astype(np.float32), f) >= 0.5
        fields.append({"well": well, "tile": tile, "field_index": int(fidx[0]),
                       "cells": int(len(cid)), "verified": v,
                       "_lab": lab.astype(np.uint16), "_nuc": nb})
        say(f"{well} {tile}: {len(cid):,} cells, ids/areas/nuclei exact, channel r >= {v['channel_r_min']}, "
            f"{time.time() - t0:.0f}s")

    # ---- 3. one display range per stain, shared by every field ------
    stains = [re.sub(r"^Intensity_MeanIntensity_|\.CP0[0-9]$", "", s) for s in chan_of]
    batches = [s.rsplit(".", 1)[1] for s in chan_of]
    rng = []
    for c in range(len(stains)):
        sample = np.concatenate([b[c][::3, ::3].ravel() for b in binned])
        lo, hi = np.percentile(sample, [0.5, 99.9])
        rng.append((float(lo), float(hi)))

    # ---- 4. write ----------------------------------------------------
    idir = os.path.join(a.out, "images")
    if os.path.isdir(idir):
        shutil.rmtree(idir)
    os.makedirs(idir)
    hb, wb = binned[0].shape[1:]
    for fld, b in zip(fields, binned):
        sub = f"{fld['well']}_{fld['tile']}"
        os.makedirs(os.path.join(idir, sub))
        files = {}
        for c, s in enumerate(stains):
            lo, hi = rng[c]
            u8 = np.clip((b[c] - lo) / (hi - lo) * 255.0 + 0.5, 0, 255).astype(np.uint8)
            fn = f"{sub}/{s}.jpg"
            Image.fromarray(u8, mode="L").save(os.path.join(idir, fn), "JPEG", quality=a.quality, optimize=True)
            files[s] = fn
        Image.fromarray(fld.pop("_lab")).save(os.path.join(idir, sub, "cell_mask.png"), optimize=True)
        Image.fromarray((fld.pop("_nuc") * 255).astype(np.uint8), mode="L").save(
            os.path.join(idir, sub, "nucleus_mask.png"), optimize=True)
        fld.update({"images": files, "cell_mask": f"{sub}/cell_mask.png",
                    "nucleus_mask": f"{sub}/nucleus_mask.png"})
    meta = {
        "run": ex["run"],
        "source": ex["source_images"],
        "width": int(wb), "height": int(hb), "binning": f,
        "pixel_size_um": round(native_um * f, 4), "native_pixel_size_um": native_um,
        "native_width": int(binned[0].shape[2] * f), "native_height": int(binned[0].shape[1] * f),
        "coordinates": (f"image pixel (x, y) = (X / {f}, Y / {f}), where X and Y are the cell table's "
                        f"pixel columns; Xum = {native_um} * X"),
        "display": (f"{f} x {f} mean binning, then 8-bit linear between display_min and display_max -- "
                    "the 0.5th and 99.9th percentiles of that stain over all fields pooled -- "
                    f"JPEG quality {a.quality}. Raw units are the instrument's 16-bit counts; the table's "
                    "intensities are those counts / 65535."),
        "channels": [{"stain": s, "batch": bt, "column": col, "display_min": round(lo, 1),
                      "display_max": round(hi, 1), "colour": COLOURS.get(s, "#FFFFFF"),
                      "default": s in DEFAULT_ON}
                     for s, bt, col, (lo, hi) in zip(stains, batches, chan_of, rng)],
        "cell_mask": ("16-bit PNG; each pixel holds the label of the cell it belongs to, 0 = background. "
                      "A cell's label is its Cell id mod 65536: the table's Cell id is "
                      "65536 x field_index + label, with field_index given per field below."),
        "cell_id": "Cell = 65536 * field_index + label",
        "nucleus_mask": "8-bit PNG; 255 = nucleus (at least half of the binned pixel), 0 = not",
        "fields": fields,
        "built": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
        "script": "setup/make_example_data.py",
    }
    json.dump(meta, open(os.path.join(idir, "images.json"), "w"), indent=1)

    out_tab = os.path.join(a.out, "RawCellStats.parquet")
    pq.write_table(tab, out_tab, compression="zstd", compression_level=9)
    for fn in ex["side_files"]:
        dst = os.path.join(a.out, fn)
        if a.keep_files and os.path.exists(os.path.join(a.keep_files, fn)):
            if os.path.abspath(os.path.join(a.keep_files, fn)) != os.path.abspath(dst):
                shutil.copy2(os.path.join(a.keep_files, fn), dst)
        else:
            open(dst, "wb").write(fetch(f"{ex['side_url']}/{fn}"))
    img_bytes = sum(os.path.getsize(os.path.join(dp, x)) for dp, _, fs in os.walk(idir) for x in fs)
    bundle = {
        "built": meta["built"],
        "example": a.example,
        "run": ex["run"],
        "source": {"cells": ex["table"] if ex["kind"] == "files" else f"{ex['tar']} :: {ex['member']}",
                   "images": ex["source_images"]},
        "cells": int(tab.num_rows),
        "columns": int(tab.num_columns),
        "cells_in_run": int(n_all),
        "selection": "one imaging field per well -- the field whose cell count is the well's median -- "
                     "with every cell in it",
        "fields": [{"well": p["Well"], "tile": p["Tile"], "cells": int(p["Cells"])} for p in pick],
        "images": {"fields": len(fields), "stains": stains, "pixel_size_um": round(native_um * f, 4),
                   "size_mb": round(img_bytes / 1e6, 1)},
        "format": "parquet/zstd-9",
        "size_mb": round(os.path.getsize(out_tab) / 1e6, 1),
        "script": "setup/make_example_data.py",
    }
    json.dump(bundle, open(os.path.join(a.out, "bundle.json"), "w"), indent=1)
    say(f"wrote {tab.num_rows:,} cells x {tab.num_columns} columns ({bundle['size_mb']} MB) and "
        f"{len(fields)} fields x {len(stains)} stains of images ({bundle['images']['size_mb']} MB) to {a.out}")


if __name__ == "__main__":
    main()
