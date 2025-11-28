# ---------------- Load genome into memory ----------------
def load_genome(fasta_file: str) -> dict[str, str]:
    genome = {}
    chrom = None
    seq_chunks = []
    with open(fasta_file) as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if chrom:
                    genome[chrom] = ''.join(seq_chunks).upper()
                chrom = line[1:].split()[0]
                seq_chunks = []
            else:
                seq_chunks.append(line)
        if chrom:
            genome[chrom] = ''.join(seq_chunks).upper()
    return genome

# Usage
genome = load_genome("Data/hg38.fa")
print("Chromosomes loaded:", list(genome.keys())[:5])

def fetch_genomic_sequence(chrom: str, start: int, end: int) -> str:
    """
    Replicates the UCSC API fetch using a local genome dictionary.
    Coordinates are 0-based, end-exclusive.
    """
    if chrom not in genome:
        raise ValueError(f"Chromosome {chrom} not found in local genome.")
    return genome[chrom][start:end].upper()

# ---------------- Load RefGene ----------------
import csv

def load_refgene(refgene_file: str) -> dict[str, list]:
    """
    Returns a dict mapping gene_name -> list of transcript dicts
    """
    gene_to_transcripts = {}
    with open(refgene_file) as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            # convert numeric fields to int
            for field in ['cdsStart','cdsEnd','txStart','txEnd']:
                if field in row:
                    row[field] = int(row[field])
            # keep exonStarts/Ends as comma-separated strings (parse later in classifier)
            gene_to_transcripts.setdefault(row['name2'], []).append(row)
    return gene_to_transcripts

# Usage
refgene = load_refgene("Data/hg38_RefGene_Table.tsv")

def fetch_all_transcripts(gene_name: str):
    """
    Returns all transcript dicts for a given gene.
    """
    return refgene.get(gene_name, [])