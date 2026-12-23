"""BLASTp the human haemoglobin beta protein against Swiss-Prot (curated proteins)."""
from pathlib import Path
import pandas as pd
from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML

query = next(SeqIO.parse("data/hbb_vertebrates.fasta", "fasta"))   # first record = Homo_sapiens
assert query.id == "Homo_sapiens"
print(f"Query: {query.id}, {len(query.seq)} aa. Sending to NCBI (can take 1-3 minutes)...")

handle = NCBIWWW.qblast("blastp", "swissprot", str(query.seq), hitlist_size=25, expect=1e-5)
Path("results/tables").mkdir(parents=True, exist_ok=True)
xml_text = handle.read()
Path("results/tables/blastp_human_HBB.xml").write_text(xml_text)

record = NCBIXML.read(open("results/tables/blastp_human_HBB.xml"))
rows = []
for aln in record.alignments:
    hsp = aln.hsps[0]
    rows.append({
        "hit": aln.hit_def.split(">")[0][:70],
        "accession": aln.accession,
        "identity_%": round(100 * hsp.identities / hsp.align_length, 1),
        "query_coverage_%": round(100 * (hsp.query_end - hsp.query_start + 1) / record.query_length, 1),
        "bit_score": round(hsp.bits, 1),
        "e_value": f"{hsp.expect:.1e}",
    })
table = pd.DataFrame(rows)
table.to_csv("results/tables/blastp_top_hits.csv", index=False)
print(table.to_string(index=False))
