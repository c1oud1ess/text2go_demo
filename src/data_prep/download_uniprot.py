#!/usr/bin/env python
# -*- coding: utf-8 -*-
import argparse, gzip, logging, os, shutil, sys
from pathlib import Path
import requests
from tqdm import tqdm

UNI_STREAM = "https://rest.uniprot.org/uniprotkb/stream"

def build_url(query: str, compressed: bool=True, fmt: str="fasta")->str:
    params = {"query": query, "format": fmt, "compressed": "true" if compressed else "false"}
    return requests.Request("GET", UNI_STREAM, params=params).prepare().url

def stream_download(url: str, outfile: Path, chunk: int=1<<20, timeout: int=60):
    with requests.get(url, stream=True, timeout=timeout) as r:
        r.raise_for_status()
        total = int(r.headers.get("Content-Length", 0))
        with tqdm(total=total, unit="B", unit_scale=True, desc=f"Downloading to {outfile.name}") as pbar:
            with open(outfile, "wb") as f:
                for buf in r.iter_content(chunk_size=chunk):
                    if buf:
                        f.write(buf); pbar.update(len(buf))

def maybe_decompress_gz(gz_path: Path, out_path: Path):
    logging.info("Decompressing %s -> %s", gz_path, out_path)
    with gzip.open(gz_path, "rb") as fin, open(out_path, "wb") as fout:
        shutil.copyfileobj(fin, fout)

def main():
    ap = argparse.ArgumentParser(description="Download UniProtKB FASTA via REST stream")
    ap.add_argument("--query", default="reviewed:true")
    ap.add_argument("--out", required=True)
    ap.add_argument("--decompress", action="store_true")
    ap.add_argument("--timeout", type=int, default=120)
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(asctime)s | %(levelname)s | %(message)s")
    outfile = Path(args.out); outfile.parent.mkdir(parents=True, exist_ok=True)
    compressed = outfile.suffix == ".gz"
    url = build_url(args.query, compressed=compressed, fmt="fasta")
    logging.info("Query: %s", args.query); logging.info("URL: %s", url)

    try: stream_download(url, outfile, timeout=args.timeout)
    except requests.HTTPError as e:
        logging.error("HTTP error: %s", e); sys.exit(1)

    if args.decompress and compressed:
        maybe_decompress_gz(outfile, outfile.with_suffix(""))
    logging.info("Done: %s", outfile.resolve())

if __name__ == "__main__": main()
