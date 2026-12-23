"""Identity matrix, conservation plot and neighbour-joining tree from a protein alignment."""
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor

ALN = Path("data/hbb_aligned.fasta")
fig_dir, tab_dir = Path("results/figures"), Path("results/tables")
fig_dir.mkdir(parents=True, exist_ok=True); tab_dir.mkdir(parents=True, exist_ok=True)

# 1. read the alignment (the web tool can give FASTA or Clustal format)
try:
    aln = AlignIO.read(ALN, "fasta")
except ValueError:
    aln = AlignIO.read(ALN, "clustal")
names = [r.id for r in aln]
print(f"{len(names)} sequences, alignment length {aln.get_alignment_length()} columns")

# 2. pairwise % identity = identical positions / positions where BOTH sequences have a residue
def pct_identity(a, b):
    pairs = [(x, y) for x, y in zip(a, b) if x != "-" and y != "-"]
    return 100 * sum(x == y for x, y in pairs) / len(pairs)

ident = pd.DataFrame(index=names, columns=names, dtype=float)
for r1 in aln:
    for r2 in aln:
        ident.loc[r1.id, r2.id] = pct_identity(str(r1.seq), str(r2.seq))
ident.round(1).to_csv(tab_dir / "percent_identity_matrix.csv")
print("\n% identity to human:")
print(ident["Homo_sapiens"].sort_values(ascending=False).round(1).to_string())

plt.figure(figsize=(7, 5.5))
sns.heatmap(ident.astype(float), annot=True, fmt=".0f", cmap="viridis", vmin=40, vmax=100,
            cbar_kws={"label": "% identity"})
plt.title("Haemoglobin beta: pairwise protein identity")
plt.tight_layout(); plt.savefig(fig_dir / "identity_heatmap.png", dpi=200); plt.close()

# 3. per-position conservation (share of sequences carrying the commonest residue)
cons = []
for i in range(aln.get_alignment_length()):
    col = [c for c in aln[:, i] if c != "-"]
    cons.append(Counter(col).most_common(1)[0][1] / len(names))
cons = np.array(cons)
print(f"\nFully conserved columns: {(cons == 1).sum()} of {len(cons)} ({100*(cons==1).mean():.0f}%)")

# 4. are the key residues conserved? (numbering = RefSeq NP_000509.1, initiator Met = 1)
human = str(aln[names.index("Homo_sapiens")].seq)
col_of = {}; k = 0
for j, c in enumerate(human):
    if c != "-":
        k += 1; col_of[k] = j
checks = {7: "Glu7 (mutated to Val in sickle-cell haemoglobin)",
          64: "His64 (distal histidine)", 93: "His93 (proximal histidine, binds haem iron)"}
rows = []
for pos, label in checks.items():
    j = col_of[pos]
    residues = {n: aln[i, j] for i, n in enumerate(names)}
    rows.append({"position": pos, "meaning": label, "human": human[j],
                 "conserved_in_all": len(set(residues.values())) == 1,
                 "residues": " ".join(f"{n.split('_')[0][0]}{n.split('_')[1][:3]}:{r}" for n, r in residues.items())})
key = pd.DataFrame(rows); key.to_csv(tab_dir / "key_residue_conservation.csv", index=False)
print("\nKey residues:"); print(key[["position", "meaning", "human", "conserved_in_all"]].to_string(index=False))

plt.figure(figsize=(9, 3))
plt.plot(range(1, len(cons) + 1), cons, lw=1, color="#2a6f97")
for pos in checks:
    plt.axvline(col_of[pos] + 1, color="crimson", ls="--", lw=0.8)
plt.xlabel("Alignment column"); plt.ylabel("Conservation"); plt.ylim(0, 1.05)
plt.title("Per-position conservation (dashed: Glu7, His64, His93)")
plt.tight_layout(); plt.savefig(fig_dir / "conservation_profile.png", dpi=200); plt.close()

# 5. neighbour-joining tree rooted on the fish (outgroup)
dm = DistanceCalculator("identity").get_distance(aln)
tree = DistanceTreeConstructor().nj(dm)
tree.root_with_outgroup("Danio_rerio")
tree.ladderize()
Phylo.write(tree, tab_dir / "hbb_nj_tree.nwk", "newick")
fig, ax = plt.subplots(figsize=(7, 4.5))
Phylo.draw(tree, axes=ax, do_show=False,
           label_func=lambda c: c.name if c.is_terminal() else None)
ax.set_ylabel(""); ax.set_yticks([]); ax.set_xlabel("Distance (1 - fraction identical)")
ax.set_title("Neighbour-joining tree of haemoglobin beta (rooted on zebrafish)")
plt.tight_layout(); fig.savefig(fig_dir / "nj_tree.png", dpi=200); plt.close()
print("\nTree saved. Plain-text view:"); Phylo.draw_ascii(tree)
