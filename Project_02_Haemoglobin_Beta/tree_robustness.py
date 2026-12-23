"""Does the tree hold up? Bootstrap support and a second distance model."""
import csv, random
from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from Bio.Phylo.Consensus import bootstrap_trees
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUTGROUP = "Danio_rerio"
try:
    aln = AlignIO.read("data/hbb_aligned.fasta", "fasta")
except ValueError:
    aln = AlignIO.read("data/hbb_aligned.fasta", "clustal")

def make_builder(model):
    return DistanceTreeConstructor(DistanceCalculator(model), "nj")

def groups(tree):
    """Each branch splits the species in two; keep the side WITHOUT the outgroup."""
    everything = {t.name for t in tree.get_terminals()}
    found = set()
    for clade in tree.get_nonterminals():
        side = {t.name for t in clade.get_terminals()}
        if OUTGROUP in side:
            side = everything - side
        if len(side) > 1:
            found.add(frozenset(side))
    return found

def short(name):                       # Homo_sapiens -> Hsap
    genus, species = name.split("_")
    return genus[0] + species[:3]

# 1. same tree with two different distance models?
tree_identity = make_builder("identity").build_tree(aln)
tree_blosum = make_builder("blosum62").build_tree(aln)
same = groups(tree_identity) == groups(tree_blosum)
print("Identity-distance tree and BLOSUM62-distance tree have the same branching:", same)

# 2. bootstrap: resample alignment columns with replacement, rebuild the tree, 200 times
random.seed(1)
boot = list(bootstrap_trees(aln, 200, make_builder("identity")))
reference = groups(tree_identity)
rows = []
print("\nBootstrap support (% of 200 trees that contain each group):")
for grp in sorted(reference, key=len):
    support = 100 * sum(grp in groups(t) for t in boot) / len(boot)
    rows.append((round(support, 1), " ".join(sorted(short(n) for n in grp))))
    print(f"  {support:5.1f}%  {rows[-1][1]}")
with open("results/tables/bootstrap_support.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["support_percent", "species_in_group"]); w.writerows(rows)

# 3. draw the tree with support values on the branches
tree_identity.root_with_outgroup(OUTGROUP)
for clade in tree_identity.get_nonterminals():
    side = {t.name for t in clade.get_terminals()}
    clade.confidence = None
    if OUTGROUP not in side and 1 < len(side) < len(aln) - 1:
        clade.confidence = 100 * sum(frozenset(side) in groups(t) for t in boot) / len(boot)
tree_identity.ladderize()
fig, ax = plt.subplots(figsize=(7, 4.5))
Phylo.draw(tree_identity, axes=ax, do_show=False,
           label_func=lambda c: c.name if c.is_terminal() else None,
           branch_labels=lambda c: f"{c.confidence:.0f}" if c.confidence is not None else None)
ax.set_ylabel(""); ax.set_yticks([]); ax.set_xlabel("Distance (1 - fraction identical)")
ax.set_title("NJ tree with bootstrap support (200 replicates)")
plt.tight_layout(); fig.savefig("results/figures/nj_tree_bootstrap.png", dpi=200)
print("\nSaved results/figures/nj_tree_bootstrap.png and results/tables/bootstrap_support.csv")
