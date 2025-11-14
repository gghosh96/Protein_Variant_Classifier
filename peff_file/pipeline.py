import os
import time
from collections import defaultdict
from helper_utils import parse_fasta, parse_fasta_for_gene, make_peff_header, get_all_translation_frames, compute_coverage
from peff_entry import generate_peff_entry, remove_overlapping_exon_skips
from utils.mapping_utils import fetch_all_transcripts, map_transcript_and_gene
from utils.sequence_utils import translate_dna
from classification.classifier import classify_query_exact

# -------------------- Per-Gene/Fusion Pipeline --------------------

def run_pipeline_for_fasta(gene_name, fasta_path):
    """Fusion-aware pipeline for all variants of a single gene or fusion."""
    start_time = time.time()
    gene_name = gene_name.upper()
    peff_entries = []

    # Determine if fusion
    is_fusion = "_" in gene_name
    fusion_parts = gene_name.split("_") if is_fusion else [gene_name]

    # Fetch canonical transcripts
    gene_maps = {}
    for g in fusion_parts:
        print(f"[INFO] Fetching transcript info for {g}...")
        transcripts = fetch_all_transcripts(g)
        if transcripts:
            mapped = map_transcript_and_gene(transcripts[0])
            gene_maps[g] = {
                "protein": mapped["protein"].rstrip("*"),
                "exon_aa_list": mapped["exon_aa_list"],
                "full_gene_seq": mapped["full_gene_seq"]
            }
        else:
            print(f"[WARNING] No transcripts found for {g}. Variants will be marked unknown.")

    if not gene_maps:
        print(f"[WARNING] No canonical sequences could be mapped for {gene_name}. Exiting.")
        return []

    # Parse variants from FASTA
    sample_proteins = parse_fasta_for_gene(fasta_path, gene_name)
    if not sample_proteins:
        print(f"[WARNING] No variants found for {gene_name}. Exiting.")
        return []

    print(f"[INFO] Found {len(sample_proteins)} variants for {gene_name}.")

    # Classify each variant
    for var_id, query_seq in sample_proteins.items():
        seq_len = len(query_seq)

        # --- Single-gene variant ---
        if not is_fusion:
            g = fusion_parts[0]
            if g not in gene_maps:
                header_line = make_peff_header(var_id, gene_name, seq_len)
                peff_entries.append(f"{header_line}\n{query_seq}")
                continue

            cdata = gene_maps[g]
            full_frames = get_all_translation_frames(cdata["full_gene_seq"])

            classification = classify_query_exact(
                query=query_seq,
                canonical=cdata["protein"],
                exon_aa_list=cdata["exon_aa_list"],
                full_frames=full_frames
            )

            peff_entry = generate_peff_entry(
                classifier_output=classification,
                variant_id=var_id,
                query_sequence=query_seq,
                canonical_sequence=cdata["protein"],
                protein_name=gene_name,
                gene_name=gene_name,
                exon_aa_list=cdata["exon_aa_list"]
            )
            peff_entry = remove_overlapping_exon_skips(peff_entry)
            peff_entries.append(peff_entry)

        # --- Fusion variant ---
        else:
            if all(g in gene_maps for g in fusion_parts):
                per_gene_results = {}
                gene_scores = {}

                for g in fusion_parts:
                    cdata = gene_maps[g]
                    full_frames = get_all_translation_frames(cdata["full_gene_seq"])
                    classification = classify_query_exact(
                        query=query_seq,
                        canonical=cdata["protein"],
                        exon_aa_list=cdata["exon_aa_list"],
                        full_frames=full_frames
                    )
                    per_gene_results[g] = classification
                    gene_scores[g] = len(compute_coverage(classification)) / seq_len

                best_gene = max(gene_scores, key=gene_scores.get)
                second_gene = min(gene_scores, key=gene_scores.get)
                fusion_call = gene_scores[best_gene] > 0.3 and gene_scores[second_gene] > 0.2

                if fusion_call:
                    complex_parts = []
                    pos_start = 0
                    for g in [best_gene, second_gene]:
                        exons = per_gene_results[g].get('details', {}).get('exon_status', [])
                        gene_length = sum(len(ex.get('alt_exon_seq', '')) for ex in exons)
                        gene_start = pos_start + 1
                        gene_end = pos_start + gene_length
                        complex_parts.append(f"(fusion_segment|{gene_start}|{gene_end}|{g})")
                        pos_start += gene_length

                    header_line = f">{var_id} {''.join(complex_parts)} \\PName={var_id} \\GName={gene_name} \\Length={seq_len}"
                    peff_entries.append(f"{header_line}\n{query_seq}")
                else:
                    cdata = gene_maps[best_gene]
                    classification = per_gene_results[best_gene]
                    peff_entry = generate_peff_entry(
                        classifier_output=classification,
                        variant_id=var_id,
                        query_sequence=query_seq,
                        canonical_sequence=cdata["protein"],
                        protein_name=best_gene,
                        gene_name=best_gene,
                        exon_aa_list=cdata["exon_aa_list"]
                    )
                    peff_entry = remove_overlapping_exon_skips(peff_entry)
                    peff_entries.append(peff_entry)
            else:
                header_line = make_peff_header(var_id, gene_name, seq_len)
                peff_entries.append(f"{header_line}\n{query_seq}")

    elapsed_time = time.time() - start_time
    print(f"[INFO] Pipeline completed in {elapsed_time:.2f}s ({len(peff_entries)} variants).")
    return peff_entries

# -------------------- Master Pipeline --------------------

def run_pipeline_for_entire_fasta(master_fasta_path, output_peff_path="combined_output.peff"):
    """Process all genes/fusions in a multi-gene FASTA and save combined PEFF."""
    if not os.path.exists(master_fasta_path):
        raise FileNotFoundError(f"FASTA not found: {master_fasta_path}")

    start_time = time.time()
    print(f"[INFO] Reading master FASTA: {master_fasta_path}")

    all_sequences = parse_fasta(master_fasta_path)

    # Group sequences by gene/fusion
    gene_to_variants = defaultdict(list)
    for header, seq in all_sequences.items():
        gene_id = header.split(".")[0].strip().upper()
        gene_to_variants[gene_id].append((header, seq))

    print(f"[INFO] Found {len(gene_to_variants)} genes/fusions in FASTA.")

    total_variants = 0
    all_peff_entries = []

    for gene_name, variants in gene_to_variants.items():
        print(f"\n[PIPELINE] Processing {gene_name} ({len(variants)} variants)...")

        tmp_fasta = f"tmp_{gene_name}.fasta"
        with open(tmp_fasta, "w") as tmp:
            for header, seq in variants:
                tmp.write(f">{header}\n{seq}\n")

        try:
            peff_entries = run_pipeline_for_fasta(gene_name, tmp_fasta)
            all_peff_entries.extend(peff_entries)
            total_variants += len(peff_entries)
        except Exception as e:
            print(f"[ERROR] Failed for {gene_name}: {e}")
        finally:
            if os.path.exists(tmp_fasta):
                os.remove(tmp_fasta)

    with open(output_peff_path, "w") as out:
        for entry in all_peff_entries:
            out.write(entry if entry.endswith("\n") else f"{entry}\n")

    elapsed = time.time() - start_time
    print(f"\n[INFO] Combined PEFF written to: {output_peff_path}")
    print(f"[INFO] Processed {total_variants} total variants in {elapsed:.2f}s.")
    return total_variants