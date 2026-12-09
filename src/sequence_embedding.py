"""PCA + UMAP of the 439 VHH sequences used in the BSA analysis.

Sequences: full VH from SAbDab (not the crystal-modelled residues, so
disordered loops don't become false gaps), IMGT-numbered with the same HMM
and hmmalign route as fetch_sabdab_vhh.py.

Two feature sets:
  full : every IMGT position (1-128 incl. insertion codes)
  cdr  : CDR1 27-38 + CDR2 56-65 + CDR3 105-117 only

PCA  : on one-hot encoding (21 symbols per aligned position, '-' = gap)
UMAP : on the integer-encoded alignment with Hamming distance
       (= fraction of aligned positions that differ)

UMAP's layout is only defined up to rotation and reflection, and it can come
out flipped on a different computer even with a fixed seed (floating-point
differences). Each UMAP is therefore rotated/reflected (no scaling, so all
distances are unchanged) to best match the published layout stored in
data/umap_reference.csv, so the figure looks the same everywhere.

Writes results/bsa/embedding/sequence_embedding.csv (coords + metadata) and
pca_variance.csv.      python src/sequence_embedding.py
"""
import os
import sys
import tempfile

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

sys.path.insert(0, os.path.join(os.getcwd(), "src"))
import fetch_sabdab_vhh as F  # noqa: E402  (reuse the validated numbering)

OUT = "results/bsa/embedding"
os.makedirs(OUT, exist_ok=True)
SEED = 42
AA = "ACDEFGHIKLMNPQRSTVWY-"

pts = pd.read_csv("results/bsa/region_ranking.csv")
bsa = pd.read_csv("results/bsa/cdr_bsa.csv").set_index("id")
vt = pd.read_csv("results/vhh_table.csv").set_index("id")
sab = pd.read_csv("data/sd_summary.tsv")
sab = sab[sab.type == "SD-H"].copy()
sab["key"] = sab.PDB.str[-4:].str.lower() + "_" + sab.Hchain
sab = sab.drop_duplicates("key").set_index("key")

seqs = {}
for vid in pts.id:
    key = f"{bsa.at[vid, 'pdb']}_{bsa.at[vid, 'chain']}"
    seqs[vid] = str(sab.at[key, "VH"]).strip().upper()
print(f"{len(seqs)} sequences")

# --- IMGT numbering (same HMM + hmmalign path as the pipeline) --------------
work = tempfile.mkdtemp(prefix="vhhemb_")
hmm = F.ensure_hmm("alpaca_H", work)
numbering = F.number_all(seqs, hmm, work)
missing = set(seqs) - set(numbering)
if missing:
    sys.exit(f"numbering failed for {sorted(missing)}")


def keyed(vid):
    """{(imgt_pos, ins): aa} for residues inside the V domain."""
    return {num: aa for aa, num in zip(seqs[vid], numbering[vid]) if num}


res = {vid: keyed(vid) for vid in seqs}
cols = sorted({k for r in res.values() for k in r})


def in_cdr(pos):
    return any(lo <= pos <= hi for lo, hi in F.CDR_RANGES.values())


feature_sets = {"full": cols, "cdr": [c for c in cols if in_cdr(c[0])]}
ids = list(seqs)

rows = pd.DataFrame({"id": ids})
var_rows = []
import umap  # noqa: E402  (slow import; after the cheap checks)

REF = "data/umap_reference.csv"


def orient(emb, name):
    """Rigidly rotate/reflect `emb` onto the published layout (Procrustes)."""
    if not os.path.exists(REF):
        return emb
    ref = pd.read_csv(REF).set_index("id")
    keep = [i for i, v in enumerate(ids) if v in ref.index]
    if len(keep) < 10:
        return emb
    A = emb[keep]
    B = ref.loc[[ids[i] for i in keep], [f"{name}_UMAP1", f"{name}_UMAP2"]].to_numpy()
    ma, mb = A.mean(0), B.mean(0)
    U, _, Vt = np.linalg.svd((A - ma).T @ (B - mb))
    return (emb - ma) @ (U @ Vt) + mb


for name, fc in feature_sets.items():
    # aligned matrix of symbols
    M = np.array([[res[v].get(c, "-") for c in fc] for v in ids])
    M = np.where(np.isin(M, list(AA)), M, "-")
    idx = np.vectorize(AA.index)(M)                       # (n, L) ints
    onehot = np.eye(len(AA), dtype=np.float32)[idx].reshape(len(ids), -1)
    # drop constant columns (all one symbol) -- carry no information
    onehot = onehot[:, onehot.std(0) > 0]

    pca = PCA(n_components=10, random_state=SEED).fit(onehot)
    pc = pca.transform(onehot)
    rows[f"{name}_PC1"], rows[f"{name}_PC2"] = pc[:, 0], pc[:, 1]
    for k, v in enumerate(pca.explained_variance_ratio_[:10], 1):
        var_rows.append({"features": name, "PC": k, "variance_pct": 100 * v})

    emb = umap.UMAP(n_neighbors=15, min_dist=0.3, metric="hamming",
                    random_state=SEED).fit_transform(idx)
    emb = orient(emb, name)
    rows[f"{name}_UMAP1"], rows[f"{name}_UMAP2"] = emb[:, 0], emb[:, 1]
    print(f"{name}: {len(fc)} aligned positions, {onehot.shape[1]} informative "
          f"one-hot features, PC1 {100*pca.explained_variance_ratio_[0]:.1f}% "
          f"PC2 {100*pca.explained_variance_ratio_[1]:.1f}%")

# metadata for colouring
meta = pts.set_index("id")[["top", "second"]]
rows = rows.join(meta, on="id")
rows["antigen_name"] = [bsa.at[v, "antigen_name"] for v in ids]
rows["species"] = [vt.at[v, "organism"] for v in ids]
for n in "123":
    rows[f"CDR{n}_len"] = [len("".join(a for (p, i), a in res[v].items()
                                       if F.CDR_RANGES[f"CDR{n}"][0] <= p
                                       <= F.CDR_RANGES[f"CDR{n}"][1]))
                           for v in ids]
rows["hallmark_42_49_50_52"] = ["".join(res[v].get((p, ""), "-")
                                        for p in F.HALLMARK_POS) for v in ids]
rows.to_csv(f"{OUT}/sequence_embedding.csv", index=False)
pd.DataFrame(var_rows).to_csv(f"{OUT}/pca_variance.csv", index=False)
print(f"wrote {OUT}/sequence_embedding.csv")
