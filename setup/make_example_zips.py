#!/usr/bin/env python3
# =====================================================================
# TetonFlow :: setup/make_example_zips.py
#
# Packs each built-in example (example_data/<id>/) into the zip the app
# downloads when the example is chosen, and records its SHA-256 and sizes in
# config/example_download.json, which the app checks every download
# against.
#
#   python setup/make_example_zips.py [--out www/example] [--ids hela_lpp,a549_crispr]
#
# The zips are written to www/example/, which the Shiny server publishes as
# the folder named in config/example_download.json ("base_url"):
# https://www.gudalab-rtools.net/TetonFlow/example/<zip>. Deploy them unchanged.
#
# The zips are reproducible: entries are sorted, every timestamp is the
# same fixed date, and files that are already compressed (Parquet, JPEG,
# PNG) are stored rather than deflated -- so rebuilding from the same
# files gives the same bytes, and the same SHA-256.
# =====================================================================
import argparse, hashlib, json, os, sys, zipfile

APP = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
CONFIG = os.path.join(APP, "config", "example_download.json")
STORED = (".parquet", ".jpg", ".jpeg", ".png", ".zip", ".gz")
FIXED_TIME = (2026, 1, 1, 0, 0, 0)
SKIP = (".DS_Store", "Thumbs.db")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def pack(ex_id, out_dir):
    src = os.path.join(APP, "example_data", ex_id)
    if not os.path.exists(os.path.join(src, "RawCellStats.parquet")):
        sys.exit(f"{src} has no RawCellStats.parquet; build the example first")
    files = []
    for root, dirs, names in os.walk(src):
        dirs[:] = sorted(d for d in dirs if not d.startswith("."))
        for n in sorted(names):
            if n.startswith(".") or n in SKIP:
                continue
            p = os.path.join(root, n)
            files.append((p, os.path.join(ex_id, os.path.relpath(p, src)).replace(os.sep, "/")))
    files.sort(key=lambda x: x[1])
    zpath = os.path.join(out_dir, f"TetonDAVis_example_{ex_id}.zip")
    tmp = zpath + ".part"
    unpacked = 0
    with zipfile.ZipFile(tmp, "w", allowZip64=True) as z:
        for p, arc in files:
            zi = zipfile.ZipInfo(arc, date_time=FIXED_TIME)
            zi.external_attr = 0o644 << 16
            zi.compress_type = zipfile.ZIP_STORED if arc.lower().endswith(STORED) else zipfile.ZIP_DEFLATED
            # zip64 only where a member needs it (> 2 GiB): R's own unzip
            # reads plain entries everywhere.
            big = os.path.getsize(p) >= (1 << 31) - 1
            with open(p, "rb") as f, z.open(zi, "w", force_zip64=big) as w:
                for b in iter(lambda: f.read(1 << 20), b""):
                    w.write(b)
            unpacked += os.path.getsize(p)
    os.replace(tmp, zpath)
    meta = json.load(open(os.path.join(src, "bundle.json")))
    return {"file": os.path.basename(zpath), "sha256": sha256(zpath), "bytes": os.path.getsize(zpath),
            "unpacked_bytes": unpacked, "files": len(files), "cells": meta.get("cells"),
            "columns": meta.get("columns"), "run": meta.get("run")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(APP, "www", "example"))
    ap.add_argument("--ids", default="")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    cfg = json.load(open(CONFIG))
    want = [x for x in a.ids.split(",") if x] or [e["id"] for e in cfg["examples"]]
    for e in cfg["examples"]:
        if e["id"] not in want:
            continue
        info = pack(e["id"], a.out)
        e.update(info)
        print(f"[zips] {info['file']}: {info['bytes'] / 1e6:.1f} MB ({info['files']} files, "
              f"{info['unpacked_bytes'] / 1e6:.1f} MB unpacked), sha256 {info['sha256']}")
    tmp = CONFIG + ".part"
    with open(tmp, "w") as f:
        json.dump(cfg, f, indent=2)
        f.write("\n")
    os.replace(tmp, CONFIG)
    print(f"[zips] {CONFIG} updated; upload the zips to {cfg['base_url']}")


if __name__ == "__main__":
    main()
