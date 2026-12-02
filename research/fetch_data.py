#!/usr/bin/env python3
"""Download the growth-temperature table that the analysis scripts read.

Source: Zenodo record 1175609, "Growth temperatures for 21,498 microorganisms"
(CC-BY-SA 4.0). The download URL and the expected MD5 are taken from the Zenodo
API record (https://zenodo.org/api/records/1175609), not hard-coded.

Usage:  ../.venv/bin/python fetch_data.py                 # writes research/data/temperature_data.tsv
        ../.venv/bin/python fetch_data.py --out DIR/x.tsv   # write somewhere else (for testing)
        ../.venv/bin/python fetch_data.py --force           # overwrite an existing file

An existing file is never overwritten without --force. The script always prints
the size and SHA-256 of the file it leaves in place. The download is checked
against the MD5 that Zenodo publishes for the file before it replaces anything.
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


def file_info():
    """Return (download_url, expected_md5, expected_size) for FILE_KEY from the Zenodo record."""
    rec = requests.get(API_URL, timeout=60)
    rec.raise_for_status()
    for f in rec.json().get("files", []):
        if f.get("key") == FILE_KEY:
            md5 = f.get("checksum", "").split(":", 1)[-1] or None
            return f["links"]["self"], md5, f.get("size")
    sys.exit(f"error: {FILE_KEY} is not listed in Zenodo record {RECORD}")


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


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default=DEFAULT_OUT, help="where to write the file (default: research/data/temperature_data.tsv)")
    ap.add_argument("--force", action="store_true", help="overwrite the file if it already exists")
    args = ap.parse_args()
    out = os.path.abspath(args.out)

    if os.path.exists(out) and not args.force:
        print(f"{out} already exists; not overwriting (use --force to replace it).")
        report(out)
        return

    url, md5, size = file_info()
    print(f"downloading {FILE_KEY} from Zenodo record {RECORD} ({size} bytes expected)")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    tmp = out + ".part"
    with requests.get(url, stream=True, timeout=300) as r:
        r.raise_for_status()
        with open(tmp, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 20):
                fh.write(chunk)

    if md5 and digest(tmp, "md5") != md5:
        os.remove(tmp)
        sys.exit("error: MD5 of the download does not match the Zenodo record; nothing was written")
    os.replace(tmp, out)
    report(out)


if __name__ == "__main__":
    main()
