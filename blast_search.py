#!/usr/bin/env python3
"""Run remote NCBI BLASTP and export raw XML plus a parsed CSV hit table."""
import argparse
import csv
from pathlib import Path
from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML

def main():
    p = argparse.ArgumentParser(description="Search NCBI nr with a protein FASTA query.")
    p.add_argument("query_fasta")
    p.add_argument("--outdir", default="results")
    p.add_argument("--database", default="nr")
    p.add_argument("--expect", type=float, default=0.001)
    p.add_argument("--max-hits", type=int, default=10)
    p.add_argument("--email", required=True, help="Contact email for responsible NCBI use")
    a = p.parse_args()

    qpath = Path(a.query_fasta)
    if not qpath.is_file():
        p.error(f"Query file not found: {qpath}")
    records = list(SeqIO.parse(str(qpath), "fasta"))
    if len(records) != 1:
        p.error("Provide exactly one protein FASTA record.")
    query = records[0]
    valid = set("ABCDEFGHIKLMNPQRSTVWXYZJUO*")
    if not set(str(query.seq).upper()) <= valid:
        p.error("Query contains invalid protein characters.")

    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    xml_path = out / "blastp_raw.xml"
    csv_path = out / "blast_hits.csv"
    params_path = out / "search_parameters.txt"
    params = [
        "Program: BLASTP", f"Database: {a.database}",
        f"Query file: {qpath}", f"Query ID: {query.id}",
        f"Query length: {len(query.seq)} aa", f"E-value threshold: {a.expect}",
        f"Maximum target sequences: {a.max_hits}",
        "Substitution matrix: NCBI BLASTP default (BLOSUM62 for standard protein searches)",
        "Low-complexity filtering: NCBI BLASTP default",
        "Gap costs and word size: NCBI BLASTP defaults",
        "Service: NCBI remote BLAST"
    ]
    params_path.write_text("\n".join(params) + "\n", encoding="utf-8")
    print("Submitting query to NCBI BLASTP; this can take several minutes...")
    handle = NCBIWWW.qblast("blastp", a.database, query.seq,
                            expect=a.expect, hitlist_size=a.max_hits,
                            format_type="XML")
    xml = handle.read()
    handle.close()
    xml_path.write_text(xml, encoding="utf-8")

    with xml_path.open(encoding="utf-8") as fh:
        record = NCBIXML.read(fh)
    fields = ["rank","accession","description","organism",
              "query_coverage_percent","percent_identity",
              "alignment_length","evalue","bit_score"]
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for rank, aln in enumerate(record.alignments, 1):
            if not aln.hsps:
                continue
            h = aln.hsps[0]
            title = aln.title
            organism = title.rsplit("[", 1)[-1].split("]", 1)[0] if "[" in title and "]" in title else ""
            writer.writerow({
                "rank": rank, "accession": aln.accession,
                "description": aln.hit_def, "organism": organism,
                "query_coverage_percent": round(h.align_length / len(query.seq) * 100, 2),
                "percent_identity": round(h.identities / h.align_length * 100, 2),
                "alignment_length": h.align_length, "evalue": h.expect,
                "bit_score": round(h.bits, 2)
            })
    print(f"Saved raw output: {xml_path}")
    print(f"Saved parsed hits: {csv_path}")
    print(f"Saved parameters: {params_path}")
    print("Verify hit annotations in NCBI/UniProt before biological interpretation.")

if __name__ == "__main__":
    main()
