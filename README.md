cat > README.md <<'EOF'
# Seq-Text Hybrid GO Annotator (Demo)

## Quick Start (local)
- Install: `pip install -r requirements.txt`
- Code lives under `src/`
- Data artifacts (downloaded/generated) under `data/` (ignored by git)

## Pipeline (phase 1: homology-only)
1) On CSC GPU: download Swiss-Prot FASTA + GOA GAF, build FAISS index.
2) Copy `data/faiss_flat.index`, `data/protein_ids.json`, `data/protein2gos.json` back to local.
3) Run `uvicorn api.main:app --reload --port 8000`, POST sequence to `/annotate`.
EOF
