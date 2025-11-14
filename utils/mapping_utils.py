from .sequence_utils import reverse_complement, translate_dna
from .ucsc_utils import connect_ucsc, fetch_all_transcripts, fetch_genomic_sequence


# ---------------- Transcript mapping ----------------
def map_transcript_and_gene(transcript: dict):
    exon_starts = transcript['exonStarts']
    exon_ends = transcript['exonEnds']
    if isinstance(exon_starts, bytes): exon_starts = exon_starts.decode()
    if isinstance(exon_ends, bytes): exon_ends = exon_ends.decode()
    exon_starts = list(map(int, exon_starts.strip(',').split(',')))
    exon_ends = list(map(int, exon_ends.strip(',').split(',')))

    chrom = transcript['chrom']
    strand = transcript['strand']
    cds_start, cds_end = transcript['cdsStart'], transcript['cdsEnd']
    tx_start, tx_end = transcript['txStart'], transcript['txEnd']

    full_gene_seq = fetch_genomic_sequence(chrom, tx_start, tx_end)
    full_transcript = ""
    coding_dna = ""
    aa_to_exon = {}
    codon_buffer = ""
    aa_pos = 0
    exon_gene_positions = []

    for exon_idx, (s, e) in enumerate(zip(exon_starts, exon_ends)):
        seq = fetch_genomic_sequence(chrom, s, e)
        full_transcript += seq
        exon_gene_positions.append((s - tx_start, e - tx_start))
        cds_exon_start = max(s, cds_start)
        cds_exon_end = min(e, cds_end)
        if cds_exon_start < cds_exon_end:
            cds_seq = fetch_genomic_sequence(chrom, cds_exon_start, cds_exon_end)
            codon_buffer += cds_seq
            while len(codon_buffer) >= 3:
                codon = codon_buffer[:3]
                codon_buffer = codon_buffer[3:]
                coding_dna += codon
                aa_to_exon[aa_pos] = exon_idx
                aa_pos += 1

    if strand == '-':
        full_gene_seq = reverse_complement(full_gene_seq)
        full_transcript = reverse_complement(full_transcript)
        coding_dna = reverse_complement(coding_dna)
        total_aa = len(aa_to_exon)
        aa_to_exon = {total_aa - 1 - k: v for k,v in aa_to_exon.items()}
        exon_gene_positions = [(len(full_gene_seq)-e, len(full_gene_seq)-s) for s,e in exon_gene_positions]

    protein = translate_dna(coding_dna).rstrip('*')

    # Map each exon sequence in protein
    exon_aa_list = []
    sorted_exons = sorted(set(aa_to_exon.values()))
    for ex_idx in sorted_exons:
        indices = [i for i, e in aa_to_exon.items() if e == ex_idx and i < len(protein)]
        exon_seq = ''.join(protein[i] for i in indices)
        exon_aa_list.append(exon_seq)

    # -------------------- POST-HOC REVERSAL CHECK --------------------
    forward_concat = ''.join(exon_aa_list)
    if forward_concat != protein:
        reversed_exons = [ex[::-1] for ex in exon_aa_list[::-1]]
        if ''.join(reversed_exons) == protein:
            exon_aa_list = reversed_exons

    # Only accept exon_aa_list if one of the concatenations matches the protein
    if ''.join(exon_aa_list) != protein:
        exon_aa_list = []  # discard, as it doesn't match canonical

    return {
        "full_gene_seq": full_gene_seq,
        "full_transcript": full_transcript,
        "coding_dna": coding_dna,
        "protein": protein,
        "aa_to_exon": aa_to_exon,
        "exon_gene_positions": exon_gene_positions,
        "exon_aa_list": exon_aa_list,
        "canonical_exon_aa_list": exon_aa_list.copy(),
        "transcript": transcript
    }