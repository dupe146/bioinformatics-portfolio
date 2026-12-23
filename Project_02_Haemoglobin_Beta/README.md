# Project 02: Conservation and evolution of haemoglobin beta across vertebrates

How similar is the haemoglobin beta protein across species, which positions never change, and does a tree built from the sequences agree with the accepted species tree?

**Tools:** Python (Biopython, pandas, matplotlib, seaborn), NCBI BLASTp, EBI Clustal Omega
**Data:** NCBI RefSeq protein sequences (accessions in `data/accessions.tsv`) and UniProt/Swiss-Prot
**Status:** Complete

---

## Summary of results

- **Identity to human falls with evolutionary distance:** macaque 94.6%, cow 84.1%, horse 83.7%, mouse 80.3%, rat 73.5%, chicken 69.4%, zebrafish 49.7%.
- **The haem-binding residues are conserved in all 8 species.** His64 (distal) and His93 (proximal) are identical everywhere, although only 52 of 147 alignment columns (35%) are fully conserved.
- **Glu7 is not conserved.** Mouse and rat have Ala and zebrafish has Ser at this position. In humans, Glu7 is the residue replaced by Val in sickle-cell haemoglobin (Hb S).
- **The tree separates fish, bird and mammals correctly and groups human with macaque, but places the rodents apart from the primates**, which disagrees with the accepted species tree. Section 5 explains why I treat this as a limitation of the method.

## 1. Sequences

One adult beta-globin protein per species, taken from NCBI RefSeq: human, rhesus macaque, mouse, rat, cow, horse, chicken and zebrafish. All are 147 aa except cow (145 aa).

I chose accessions by **gene name**, not only protein title. A first attempt at including *Xenopus tropicalis* was dropped because the RefSeq entries titled "hemoglobin subunit beta-1/-2" belong to the genes `hbg1` and `hbe1` (larval and embryonic globins), so they are not the adult beta chain. Mouse and rat carry several beta-globin genes, and I used the adult `Hbb-bs` chain.

## 2. BLASTp of human HBB against Swiss-Prot

Human haemoglobin beta (NP_000509.1) was searched against Swiss-Prot with NCBI BLASTp (web interface). The top 100 hits are in `results/tables/blastp_hit_table_swissprot.csv`.

- The top hit is the query itself (UniProt P68871, 100% identity, e-value 5.8e-106).
- All 100 hits have at least 78.2% identity, at least 87% query coverage and e-values of 2.6e-85 or lower, so they are genuine homologues.
- The next hits are other primates (gorilla 99.3%, gibbon 98.6%).
- The list also includes related globins that are **paralogues**, not the same gene in another species, for example a gamma-globin from the African elephant (Q45XH8) and mouse beta-2 (P02089). A hit being a "hemoglobin" does not mean it is the beta chain of that species.

## 3. Multiple sequence alignment

The 8 sequences were aligned with Clustal Omega (EBI web service, default settings, protein). The alignment is 147 columns long. Only the cow sequence contains gaps (2), which matches its length of 145 aa.

![Pairwise identity](results/figures/identity_heatmap.png)

## 4. Conservation

![Per-position conservation](results/figures/conservation_profile.png)

I checked three positions by their numbering in human RefSeq NP_000509.1 (initiator Met = 1):

| Position | Role | Conserved in all 8? | Residues seen |
|---|---|---|---|
| Glu7 | Replaced by Val in sickle-cell haemoglobin (Hb S) | No | Glu in human, macaque, cow, horse, chicken; Ala in mouse and rat; Ser in zebrafish |
| His64 | Distal haem-binding residue | Yes | His |
| His93 | Proximal haem-binding residue | Yes | His |

UniProt P68871 lists His64 and His93 as the distal and proximal haem b binding residues, and lists position 7 as the site of the Hb S variant (E7V, rs334).

## 5. Phylogenetic tree and its robustness

I built a neighbour-joining tree from identity distances, rooted on zebrafish.

![Neighbour-joining tree with bootstrap support](results/figures/nj_tree_bootstrap.png)

**Checks:**
- A second distance model (BLOSUM62) gave the same branching as the identity model.
- Bootstrap support (200 resamples of alignment columns; numbers on the branches, also in `results/tables/bootstrap_support.csv`): human + macaque 99.5%, mouse + rat 95.5%, cow + horse 63%, primates + cow + horse 98.5%, all mammals 98.5%.

**What the tree gets right:** fish outside, then bird, then mammals; human and macaque together; mouse and rat together.

**What looks wrong:** the accepted mammalian phylogeny places primates and rodents together and cow and horse together. In this tree, primates group with cow and horse, and the rodents are on their own, with 98.5% bootstrap support. High support means the data give the same answer under this method every time. It does not show that the method is right.

**Likely explanation (not tested here):** the method is simple. It uses a single short protein (147 residues) and a distance based on identity, and it assumes all lineages evolve at the same speed. Rodent beta-globins may be evolving faster than those of the other mammals. A tree built from many genes, or with a maximum-likelihood method and a substitution model, would be needed to test this.

## Limitations

- Eight species and one gene. A gene tree is not a species tree.
- The tree is built from a simple distance method, with no substitution-model-based or maximum-likelihood analysis.
- Mouse and rat each have more than one beta-globin gene. I picked one, and a different choice could change the tree.
- Percent identity is calculated over positions where both sequences have a residue, so gaps are not penalised. This only matters for the cow sequence here.

## Reproduce

```bash
pip install biopython pandas matplotlib seaborn
python fetch_sequences.py        # downloads sequences from NCBI to data/
# Align data/hbb_vertebrates.fasta with Clustal Omega (EBI web service), FASTA output,
# and save it as data/hbb_aligned.fasta
python analyse_alignment.py      # identity matrix, conservation, key residues, NJ tree
python tree_robustness.py        # BLOSUM62 comparison and bootstrap support
```

## References

- UniProt entry P68871 (Hemoglobin subunit beta, human). https://www.uniprot.org/uniprotkb/P68871
- NCBI RefSeq protein database. https://www.ncbi.nlm.nih.gov/refseq/
- Sievers F, et al. Fast, scalable generation of high-quality protein multiple sequence alignments using Clustal Omega. Mol Syst Biol. 2011;7:539.
- Cock PJA, et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. Bioinformatics. 2009;25(11):1422-1423.
