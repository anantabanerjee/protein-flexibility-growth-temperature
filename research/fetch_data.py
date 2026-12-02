#!/usr/bin/env python3
"""Download the growth-temperature table that the analysis scripts read.

Source: Zenodo record 1175609, "Growth temperatures for 21,498 microorganisms"
(CC-BY-SA 4.0). The download URL and the expected MD5 are taken from the Zenodo
API record (https://zenodo.org/api/records/1175609), not hard-coded.

With --meltome it instead downloads the three ProMelt CSV files that meltome.py,
calibrate.py and orthologs.py read, from Zenodo record 20067528, "Training and
evaluation datasets for the TmProt tool" (CC-BY-4.0). Their URLs and MD5 values
are also taken from the Zenodo API record. They go to research/data/meltome/.

Usage:  ../.venv/bin/python fetch_data.py                 # writes research/data/temperature_data.tsv
        ../.venv/bin/python fetch_data.py --out DIR/x.tsv   # write somewhere else (for testing)
        ../.venv/bin/python fetch_data.py --force           # overwrite an existing file
        ../.venv/bin/python fetch_data.py --meltome         # the three ProMelt CSVs
        ../.venv/bin/python fetch_data.py --meltome --out-dir DIR   # ProMelt CSVs into DIR (for testing)

An existing file is never overwritten without --force. The script always prints
the size and SHA-256 of each file it leaves in place. Each download is checked
against the MD5 that Zenodo publishes for that file before it replaces anything.
"""
import argparse
import hashlib
import os
import sys
import warnings

warnings.filterwarnings("ignore")
import requests

RECORD = 1175609
API_URL = f"https://zenodo.org/api/records/{RECORD}"
FILE_KEY = "temperature_data.tsv"
HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_OUT = os.path.join(HERE, "data", "temperature_data.tsv")

MELTOME_RECORD = 20067528
MELTOME_FILES = ["train_promelt_seq.csv", "val_promelt_seq.csv", "test_promelt_seq.csv"]
DEFAULT_MELTOME_DIR = os.path.join(HERE, "data", "meltome")


def record_files(record):
    """Return the {key: file entry} mapping of a Zenodo record, read from its API."""
    rec = requests.get(f"https://zenodo.org/api/records/{record}", timeout=60)
    rec.raise_for_status()
    return {f["key"]: f for f in rec.json().get("files", [])}


def file_info():
    """Return (download_url, expected_md5, expected_size) for FILE_KEY from the Zenodo record."""
    files = record_files(RECORD)
    if FILE_KEY not in files:
        sys.exit(f"error: {FILE_KEY} is not listed in Zenodo record {RECORD}")
    f = files[FILE_KEY]
    md5 = f.get("checksum", "").split(":", 1)[-1] or None
    return f["links"]["self"], md5, f.get("size")


def digest(path, algo):
    h = hashlib.new(algo)
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def report(path):
    print(f"file:   {path}")
    print(f"size:   {os.path.getsize(path)} bytes")
    print(f"sha256: {digest(path, 'sha256')}")


def download_verified(url, md5, out):
    """Stream url to out via a .part file; keep it only if its MD5 matches the record."""
    os.makedirs(os.path.dirname(out), exist_ok=True)
    tmp = out + ".part"
    with requests.get(url, stream=True, timeout=300) as r:
        r.raise_for_status()
        with open(tmp, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 20):
                fh.write(chunk)
    if md5 and digest(tmp, "md5") != md5:
        os.remove(tmp)
        sys.exit(f"error: MD5 of the download of {os.path.basename(out)} does not match "
                 f"the Zenodo record; nothing was written for it")
    os.replace(tmp, out)


def fetch_meltome(out_dir, force):
    files = record_files(MELTOME_RECORD)
    for key in MELTOME_FILES:
        if key not in files:
            sys.exit(f"error: {key} is not listed in Zenodo record {MELTOME_RECORD}")
    for key in MELTOME_FILES:
        out = os.path.join(out_dir, key)
        if os.path.exists(out) and not force:
            print(f"{out} already exists; not overwriting (use --force to replace it).")
            report(out)
            continue
        f = files[key]
        md5 = f.get("checksum", "").split(":", 1)[-1] or None
        print(f"downloading {key} from Zenodo record {MELTOME_RECORD} ({f.get('size')} bytes expected)")
        download_verified(f["links"]["self"], md5, out)
        report(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default=DEFAULT_OUT, help="where to write the file (default: research/data/temperature_data.tsv)")
    ap.add_argument("--meltome", action="store_true",
                    help="download the three ProMelt CSVs (Zenodo record 20067528) instead")
    ap.add_argument("--out-dir", default=DEFAULT_MELTOME_DIR,
                    help="with --meltome: folder for the CSVs (default: research/data/meltome)")
    ap.add_argument("--force", action="store_true", help="overwrite the file(s) if they already exist")
    args = ap.parse_args()

    if args.meltome:
        fetch_meltome(os.path.abspath(args.out_dir), args.force)
        return

    out = os.path.abspath(args.out)
    if os.path.exists(out) and not args.force:
        print(f"{out} already exists; not overwriting (use --force to replace it).")
        report(out)
        return

    url, md5, size = file_info()
    print(f"downloading {FILE_KEY} from Zenodo record {RECORD} ({size} bytes expected)")
    download_verified(url, md5, out)
    report(out)


if __name__ == "__main__":
    main()
