#!/usr/bin/env python
# -*- coding: utf-8 -*-
import argparse, gzip, json, logging, pickle, re
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, Set

DEFAULT_EVIDENCES = {"EXP","IDA","IPI","IMP","IGI","IEP","HDA","HMP","HEP","HGI","HTP",
                     "IEA","ISS","ISO","ISA","ISM","IGC","RCA","IBA","IBD","IKR","IRD","TAS","NAS","IC"}

def open_maybe_gz(path: Path):
    return gzip.open(path, "rt", encoding="utf-8", errors="ignore") if path.suffix==".gz" \
        else open(path, "rt", encoding="utf-8", errors="ignore")

def parse_gaf_lines(lines: Iterable[str], evidences: Set[str]=None) -> Dict[str, list]:
    if evidences is None: evidences = DEFAULT_EVIDENCES
    mapping = defaultdict(set)
    for ln in lines:
        if not ln or ln.startswith("!"): continue
        parts = ln.rstrip("\n").split("\t")
        if len(parts) < 8: continue
        db, acc, qualifier, go_id, evidence = parts[0], parts[1], parts[3], parts[4], parts[6]
        if db!="UniProtKB" or not go_id.startswith("GO:"): continue
        if "NOT" in (qualifier or ""): continue
        if evidences and evidence not in evidences: continue
        mapping[acc].add(go_id)
    return {k: sorted(v) for k,v in mapping.items()}

def parse_go_obo(obo_path: Path):
    go2phrases = defaultdict(set)
    with open(obo_path, "rt", encoding="utf-8", errors="ignore") as f:
        cur=None
        for line in f:
            s=line.strip()
            if s=="[Term]": cur=None; continue
            if not s or s.startswith("!"): continue
            if s.startswith("id: GO:"): cur=s.split("id: ")[1].strip(); continue
            if cur is None: continue
            if s.startswith("name: "): go2phrases[cur].add(s[6:].strip())
            elif s.startswith("synonym:"):
                m=re.search(r'"(.+?)"', s)
                if m: go2phrases[cur].add(m.group(1))
    phrase2go=defaultdict(set)
    for go, phs in go2phrases.items():
        for p in phs:
            key=p.strip().lower()
            if key: phrase2go[key].add(go)
    return {k: sorted(v) for k,v in phrase2go.items()}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gaf", required=True)
    ap.add_argument("--out_json", required=True)
    ap.add_argument("--obo", help="go-basic.obo")
    ap.add_argument("--out_synonyms", help="go_synonyms.pkl")
    ap.add_argument("--only_exp_iea", action="store_true")
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s | %(levelname)s | %(message)s")

    evid = {"EXP","IDA","IPI","IMP","IGI","IEP","HDA","HMP","HEP","HGI","HTP","IEA"} if args.only_exp_iea else DEFAULT_EVIDENCES
    with open_maybe_gz(Path(args.gaf)) as f:
        mapping = parse_gaf_lines(f, evidences=evid)
    Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out_json, "w", encoding="utf-8") as fout:
        json.dump(mapping, fout, ensure_ascii=False, indent=2)
    logging.info("Wrote %s (%d proteins)", args.out_json, len(mapping))

    if args.obo and args.out_synonyms:
        syn = parse_go_obo(Path(args.obo))
        with open(args.out_synonyms, "wb") as fout:
            pickle.dump(syn, fout)
        logging.info("Wrote %s (%d phrases)", args.out_synonyms, len(syn))

if __name__ == "__main__": main()
