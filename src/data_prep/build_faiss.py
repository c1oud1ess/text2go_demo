#!/usr/bin/env python
# -*- coding: utf-8 -*-
import argparse, json, logging
from pathlib import Path
from typing import List, Tuple
import faiss, numpy as np, torch
from tqdm import tqdm
import esm
from Bio import SeqIO

def parse_fasta_ids(fasta_path: Path, max_seqs: int|None=None)->List[Tuple[str,str]]:
    def to_uid(rec): 
        if "|" in rec.id:
            parts = rec.id.split("|")
            if len(parts)>=2 and parts[1]: return parts[1]
        return rec.id.split()[0]
    seqs=[]; n=0
    with open(fasta_path, "rt", encoding="utf-8", errors="ignore") as h:
        for rec in SeqIO.parse(h, "fasta"):
            uid = to_uid(rec); seq = str(rec.seq)
            if not seq: continue
            seqs.append((uid, seq)); n+=1
            if max_seqs and n>=max_seqs: break
    return seqs

@torch.no_grad()
def esm_embed(seqs: List[Tuple[str,str]], model_name="esm2_t33_650M_UR50D",
              batch_size=8, device=None, fp16=True)->tuple[np.ndarray, List[str]]:
    device = device or ("cuda" if torch.cuda.is_available() else "cpu")
    model, alphabet = getattr(esm.pretrained, model_name)(); model.eval().to(device)
    if fp16 and device=="cuda": model.half()
    batch_converter = alphabet.get_batch_converter()
    ids=[u for u,_ in seqs]; embs=np.empty((len(seqs), model.embed_dim), dtype=np.float32)
    for i in tqdm(range(0,len(seqs),batch_size), desc="Embedding"):
        batch=seqs[i:i+batch_size]
        _,_, toks = batch_converter([("uid", s) for _,s in batch])
        toks=toks.to(device)
        out = model(toks, repr_layers=[33], return_contacts=False)
        reps = out["representations"][33]
        for b,(_,s) in enumerate(batch):
            L=len(s); vec = reps[b,1:L+1].float().mean(dim=0).cpu().numpy().astype(np.float32)
            embs[i+b]=vec
    # cosine: L2 normalize
    embs = embs / (np.linalg.norm(embs, axis=1, keepdims=True)+1e-12)
    return embs, ids

def build_index(emb: np.ndarray, metric="ip")->faiss.Index:
    d=emb.shape[1]; metric_type=faiss.METRIC_INNER_PRODUCT if metric=="ip" else faiss.METRIC_L2
    index = faiss.IndexFlat(d, metric_type)
    index.add(emb)
    return index

def save_idmap(ids: List[str], path: Path):
    with open(path, "w", encoding="utf-8") as f:
        json.dump({str(i): ids[i] for i in range(len(ids))}, f, ensure_ascii=False, indent=2)

def main():
    ap=argparse.ArgumentParser(description="Build FAISS from FASTA using ESM-2 (Flat baseline)")
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--index_out", required=True)
    ap.add_argument("--emb_out", default=None)
    ap.add_argument("--idmap_out", default="data/protein_ids.json")
    ap.add_argument("--model", default="esm2_t33_650M_UR50D")
    ap.add_argument("--batch_size", type=int, default=8)
    ap.add_argument("--max_seqs", type=int, default=None)
    ap.add_argument("--device", default=None)
    ap.add_argument("--no_fp16", action="store_true")
    args=ap.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(asctime)s | %(levelname)s | %(message)s")
    fasta_path=Path(args.fasta); assert fasta_path.exists(), f"FASTA not found: {fasta_path}"
    seqs = parse_fasta_ids(fasta_path, max_seqs=args.max_seqs)
    logging.info("Loaded sequences: %d", len(seqs))
    emb, ids = esm_embed(seqs, model_name=args.model, batch_size=args.batch_size,
                         device=args.device, fp16=not args.no_fp16)
    logging.info("Embeddings shape: %s", emb.shape)
    if args.emb_out: np.save(args.emb_out, emb)
    index = build_index(emb, metric="ip")
    faiss.write_index(index, str(Path(args.index_out)))
    save_idmap(ids, Path(args.idmap_out))
    logging.info("Done: index=%s  idmap=%s", args.index_out, args.idmap_out)

if __name__ == "__main__": main()
