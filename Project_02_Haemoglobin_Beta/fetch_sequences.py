"""Download haemoglobin beta protein sequences (NCBI RefSeq) for 8 vertebrates."""
import time
from pathlib import Path
from Bio import Entrez, SeqIO

Entrez.email = "modupeoluwa2001@gmail.com"   # NCBI asks for a real contact email

# species -> RefSeq protein accession (one adult beta-globin per species)
ACCESSIONS = {
    "Homo_sapiens":        "NP_000509.1",
    "Macaca_mulatta":      "NP_001157900.1",
    "Mus_musculus":        "NP_001188320.1",
    "Rattus_norvegicus":   "NP_942071.2",
    "Bos_taurus":          "NP_776342.1",
    "Equus_caballus":      "NP_001157490.1",
    "Gallus_gallus":       "NP_990820.1",
    "Danio_rerio":         "NP_001003431.2",
}

out_dir = Path("data")
out_dir.mkdir(exist_ok=True)

with open(out_dir / "hbb_vertebrates.fasta", "w") as fasta, open(out_dir / "accessions.tsv", "w") as table:
    table.write("species\taccession\tgene\tlength_aa\tdescription\n")
    for species, acc in ACCESSIONS.items():
        handle = Entrez.efetch(db="protein", id=acc, rettype="gb", retmode="text")
        rec = SeqIO.read(handle, "genbank")
        gene = next((f.qualifiers["gene"][0] for f in rec.features if "gene" in f.qualifiers), "?")
        print(f"{species:<18} {rec.id:<15} {len(rec.seq):>4} aa  gene={gene:<8} {rec.description}")
        fasta.write(f">{species}\n{rec.seq}\n")
        table.write(f"{species}\t{rec.id}\t{gene}\t{len(rec.seq)}\t{rec.description}\n")
        time.sleep(0.5)                      # be polite to NCBI

print("\nSaved data/hbb_vertebrates.fasta and data/accessions.tsv")
