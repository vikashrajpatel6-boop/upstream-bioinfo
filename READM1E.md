# Database Search and Annotation (BLASTP)

## Objective
Search a public protein database with a query sequence, record search settings, interpret similarity hits, and prepare an annotation table for the best matches.

## Query
- Protein: Cytochrome c
- Organism: *Homo sapiens*
- UniProt accession: **P99999**
- Gene: **CYCS**
- Length: 105 amino acids
- FASTA: `data/human_cytochrome_c.fasta`

Cytochrome c is a mitochondrial electron carrier in respiratory electron transport and also participates in apoptosis.

## Repository contents
```text
database-search-annotation/
├── data/human_cytochrome_c.fasta
├── results/search_parameters.txt
├── results/reference_annotation_table.csv
├── blast_search.py
├── requirements.txt
├── README.md
└── PROMPT.txt
```
After a live run, `results/blastp_raw.xml` and `results/blast_hits.csv` are also created.

## Installation
```bash
python -m pip install -r requirements.txt
```

## Run the live NCBI BLASTP search
Replace the example email with your own contact email:
```bash
python blast_search.py data/human_cytochrome_c.fasta --email your_email@example.com
```
Optional parameters:
```bash
python blast_search.py data/human_cytochrome_c.fasta --email your_email@example.com --database nr --expect 0.001 --max-hits 10
```
An internet connection is required. NCBI may take several minutes to return results. Avoid repeatedly submitting identical jobs.

## Search parameters
- Program: BLASTP
- Database: nr
- E-value threshold: 0.001
- Maximum target sequences: 10
- Scoring matrix: NCBI default (BLOSUM62 for standard protein searches)
- Low-complexity filtering, gap costs and word size: NCBI defaults
- Query accession and length: P99999, 105 aa

The script records the actual configured parameters in `results/search_parameters.txt`.

## Interpreting hits
Interpret multiple statistics together:
- **E-value:** lower values indicate a match less likely to occur by chance in the searched database.
- **Percent identity:** fraction of identical amino acids in the aligned region.
- **Query coverage:** fraction of the query represented by the alignment. High identity over a short fragment is not necessarily a strong full-length match.
- **Bit score:** higher values indicate stronger alignments under the scoring system.
- **Annotation:** verify protein name, gene, organism and function in the accession's NCBI or UniProt record.

Full-length, high-scoring cytochrome c matches from other vertebrates are biologically plausible homologs. Sequence similarity supports homology, but orthology should be checked using curated orthology resources or phylogenetic evidence, not inferred from BLAST alone.

## Annotation table
`results/reference_annotation_table.csv` is a starter reference worksheet of known cytochrome c homologs. It is **not** represented as the output of a completed live BLAST search. After running BLASTP, compare the returned accessions with this worksheet, verify each actual hit, and prepare the final best-hit annotation table from the live results.

For the final submission, commit the generated `blastp_raw.xml`, `blast_hits.csv`, and your verified final annotation table.

## Data sources
- Human cytochrome c sequence and function: https://www.uniprot.org/uniprotkb/P99999/entry
- NCBI Protein record: https://www.ncbi.nlm.nih.gov/protein/P99999
- NCBI BLAST: https://blast.ncbi.nlm.nih.gov/Blast.cgi
- Example homolog accessions: P62897, P62898, P00004 and P67881 (verify each record before use).

## Limitations
BLAST reports local sequence similarity, not a definitive functional experiment. Annotation transfer should consider coverage, identity, E-value, conserved domains, organism and curated database evidence. A hit alone does not prove that every biological role is identical.
