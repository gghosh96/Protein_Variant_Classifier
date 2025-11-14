from utils.sequence_utils import translate_dna   

# -------------------- Helper Functions --------------------

def parse_fasta(fasta_path):
    """Return dict of {header: sequence} from a FASTA file."""
    seqs = {}
    with open(fasta_path, "r") as f:
        header, seq_lines = None, []
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header and seq_lines:
                    seqs[header] = "".join(seq_lines)
                header, seq_lines = line[1:], []
            else:
                seq_lines.append(line)
        if header and seq_lines:
            seqs[header] = "".join(seq_lines)
    return seqs

def parse_fasta_for_gene(fasta_path, gene_name):
    """Return dict of {header: sequence} filtered by gene_name/fusion."""
    gene_name = gene_name.upper()
    all_seqs = parse_fasta(fasta_path)
    return {h: s for h, s in all_seqs.items() if h.split(".")[0].upper() == gene_name}

def get_all_translation_frames(dna_seq):
    """Return all 3 translation frames as (AA_seq, DNA_index_list) tuples."""
    frames = []
    for frame in range(3):
        seq = dna_seq[frame:]
        aa_seq = translate_dna(seq)
        frames.append((aa_seq.rstrip("*"), list(range(frame, len(seq), 3))))
    return frames

def compute_coverage(classification):
    """Compute fraction of query covered from classification dict."""
    covered_indices = set()
    for ex in classification.get('details', {}).get('exon_status', []):
        covered_indices.update(ex.get('matches', []))
    return covered_indices

def make_peff_header(var_id, gene_name, seq_len, extra_info="unknown"):
    """Return a standard PEFF header string."""
    return f">{var_id} {extra_info} \\PName={gene_name} \\GName={gene_name} \\Length={seq_len}"