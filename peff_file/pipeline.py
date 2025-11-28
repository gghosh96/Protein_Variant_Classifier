import os
import time
import re
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from helper_utils import parse_fasta,clean_peff_header , parse_fasta_for_gene, make_peff_header, get_all_translation_frames, compute_coverage
from peff_entry import generate_peff_entry, remove_overlapping_exon_skips
from utils.ucsc_utils import fetch_genomic_sequence, fetch_all_transcripts
from utils.mapping_utils import map_transcript_and_gene
from utils.sequence_utils import translate_dna
from classification.classifier import classify_query_exact

# -------------------- Per-Gene/Fusion Pipeline --------------------

def run_pipeline_for_fasta(gene_name, fasta_path):
    """
    Fusion-aware pipeline for all variants of a given protein or fusion.

    Parameters:
    - gene_name: str, single gene ("GFAP") or fusion ("ARL6IP1|RPS15A")
    - fasta_path: path to FASTA containing variant sequences

    Returns:
    - list of cleaned PEFF entries for all variants
    """
    start_time = time.time()
    gene_name = gene_name.upper().strip()
    peff_entries = []

    # Determine if this is a fusion
    is_fusion = "_" in gene_name
    fusion_parts = gene_name.split("_") if is_fusion else [gene_name]

    # ---------------- Step 1: Fetch canonical transcripts ----------------
    gene_maps = {}

    for g in fusion_parts:
        transcripts = fetch_all_transcripts(g)
        if not transcripts:
            print(f"[WARNING] No transcripts found for {g}. Variants will be marked unknown.")
            continue

        # Pick the first protein-coding transcript
        protein_coding_transcript = None
        for t in transcripts:
            if t['cdsStart'] < t['cdsEnd']:  # valid coding sequence
                protein_coding_transcript = t
                break

        if not protein_coding_transcript:
            print(f"[WARNING] No protein-coding transcript found for {g}. Variants will be marked unknown.")
            continue

        mapped = map_transcript_and_gene(protein_coding_transcript)
        gene_maps[g] = {
            "protein": mapped["protein"].rstrip("*"),
            "exon_aa_list": mapped["exon_aa_list"],
            "full_gene_seq": mapped["full_gene_seq"]
        }

    if not gene_maps:
        print(f"[WARNING] No canonical sequences could be mapped for {gene_name}. Exiting.")
        return []

    # ---------------- Step 2: Parse FASTA for variants ----------------
    sample_proteins = {}
    gene_variant_counter = {}
    
    if fasta_path and os.path.exists(fasta_path):
        print(f"[INFO] Reading variants from {fasta_path} for gene/fusion {gene_name}...")
        with open(fasta_path, "r") as f:
            current_header, current_seq = None, []
            for line in f:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if current_header and current_seq:
                        full_header = current_header[1:]
                        header_base = full_header.split(".", 1)[0].upper()

                        # --- Auto-generate unique suffix if no dot-ID is present ---
                        if header_base not in gene_variant_counter:
                            gene_variant_counter[header_base] = 1
                        else:
                            gene_variant_counter[header_base] += 1

                        # Only add temporary dot-ID if header has no dot
                        if "." not in full_header:
                            full_header = f"{header_base}.{gene_variant_counter[header_base]}"

                        # Store sequence under the full header
                        if header_base.upper() == gene_name.upper():
                            sample_proteins[full_header] = "".join(current_seq)

                    current_header, current_seq = line, []
                else:
                    current_seq.append(line)

            # Handle last entry
            if current_header and current_seq:
                full_header = current_header[1:]
                header_base = full_header.split(".", 1)[0].upper()

                if header_base not in gene_variant_counter:
                    gene_variant_counter[header_base] = 1
                else:
                    gene_variant_counter[header_base] += 1

                if "." not in full_header:
                    full_header = f"{header_base}.{gene_variant_counter[header_base]}"

                if header_base.upper() == gene_name.upper():
                    sample_proteins[full_header] = "".join(current_seq)

    if not sample_proteins:
        print(f"[WARNING] No variants found for {gene_name}. Exiting.")
        return []

    print(f"[INFO] Found {len(sample_proteins)} variants for {gene_name}.")

    # ---------------- Helper: clean var_id ----------------
    def clean_var_id(var_id):
        """Remove temporary dot-ID suffix."""
        return var_id.split(".", 1)[0]

    # ---------------- Step 3: Classify each variant ----------------
    for var_id, query_seq in sample_proteins.items():
        seq_len = len(query_seq)
        var_clean = clean_var_id(var_id)
    
        # --- Single-gene variant ---
        if not is_fusion:
            g = fusion_parts[0]
            if g not in gene_maps:
                header_line = f">{var_clean}|unknown \\PName={gene_name} \\GName={gene_name} \\Length={seq_len}"
                entry = header_line + "\n" + query_seq
                peff_entries.append(clean_peff_header(entry))
                continue
    
            cdata = gene_maps[g]
            full_gene_seq = cdata["full_gene_seq"]
            full_frames = []
            for frame in range(3):
                seq = full_gene_seq[frame:]
                aa_seq = translate_dna(seq)
                full_frames.append((aa_seq.rstrip("*"), list(range(frame, len(seq), 3))))
    
            classification = classify_query_exact(
                query=query_seq,
                canonical=cdata["protein"],
                exon_aa_list=cdata["exon_aa_list"],
                full_frames=full_frames
            )
    
            peff_entry = generate_peff_entry(
                classifier_output=classification,
                variant_id=var_clean,
                query_sequence=query_seq,
                canonical_sequence=cdata["protein"],
                protein_name=gene_name,
                gene_name=gene_name,
                exon_aa_list=cdata["exon_aa_list"]
            )
            peff_entry = remove_overlapping_exon_skips(peff_entry)
    
            # --- Clean PEFF entry BEFORE appending ---
            peff_entries.append(clean_peff_header(peff_entry))
    
        # --- Fusion variant ---
        else:
            if all(g in gene_maps for g in fusion_parts):
                per_gene_results = {}
                gene_scores = {}
                for g in fusion_parts:
                    cdata = gene_maps[g]
                    full_gene_seq = cdata["full_gene_seq"]
                    full_frames = []
                    for frame in range(3):
                        seq = full_gene_seq[frame:]
                        aa_seq = translate_dna(seq)
                        full_frames.append((aa_seq.rstrip("*"), list(range(frame, len(seq), 3))))
    
                    classification = classify_query_exact(
                        query=query_seq,
                        canonical=cdata["protein"],
                        exon_aa_list=cdata["exon_aa_list"],
                        full_frames=full_frames
                    )
                    per_gene_results[g] = classification
    
                    covered_indices = set()
                    for ex in classification.get('details', {}).get('exon_status', []):
                        covered_indices.update(ex.get('matches', []))
                    gene_scores[g] = len(covered_indices) / len(query_seq)
    
                best_gene = max(gene_scores, key=gene_scores.get)
                second_gene = min(gene_scores, key=gene_scores.get)
                fusion_call = gene_scores[best_gene] > 0.3 and gene_scores[second_gene] > 0.2
    
                if fusion_call:
                    complex_parts = []
                    pos_start = 0
                    for g in [best_gene, second_gene]:
                        try:
                            exons = per_gene_results[g]['details']['exon_status']
                            gene_length = sum(len(ex.get('alt_exon_seq', '')) for ex in exons)
                        except KeyError:
                            gene_length = 0
                        gene_start = pos_start + 1
                        gene_end = pos_start + gene_length
                        complex_parts.append(f"(fusion_segment|{gene_start}|{gene_end}|{g})")
                        pos_start += gene_length
    
                    header_line = f">{var_clean} {''.join(complex_parts)} \\PName={var_clean} \\GName={gene_name} \\Length={seq_len}"
                    entry = header_line + "\n" + query_seq
                    peff_entries.append(clean_peff_header(entry))
                else:
                    cdata = gene_maps[best_gene]
                    classification = per_gene_results[best_gene]
                    peff_entry = generate_peff_entry(
                        classifier_output=classification,
                        variant_id=var_clean,
                        query_sequence=query_seq,
                        canonical_sequence=cdata["protein"],
                        protein_name=best_gene,
                        gene_name=best_gene,
                        exon_aa_list=cdata["exon_aa_list"]
                    )
                    peff_entry = remove_overlapping_exon_skips(peff_entry)
                    peff_entries.append(clean_peff_header(peff_entry))
    
            else:
                header_line = f">{var_clean} unknown \\PName={gene_name} \\GName={gene_name} \\Length={seq_len}"
                entry = header_line + "\n" + query_seq
                peff_entries.append(clean_peff_header(entry))

    elapsed_time = time.time() - start_time
    print(f"[INFO] Pipeline completed in {elapsed_time:.2f} seconds ({len(peff_entries)} variants).")
    return peff_entries

# -------------------- Master Pipeline --------------------

def load_uniprot_tsv_dict(tsv_path):
    """
    Loads a tab-separated dictionary mapping:
        gene_name → UniProtID
    """
    mapping = {}
    with open(tsv_path, "r") as f:
        for line in f:
            if not line.strip():
                continue
            key, val = line.rstrip("\n").split("\t")
            mapping[key.upper()] = val
    return mapping


def replace_peff_pname(peff_entry, gene_name, uniprot_dict):
    gene_key = gene_name.upper()

    if gene_key not in uniprot_dict:
        return peff_entry

    uniprot_id = uniprot_dict[gene_key]

    replacement = f"\\PName={uniprot_id}"

    return re.sub(
        r"\\PName=[^\\\s]*",
        replacement.replace("\\", r"\\"),
        peff_entry
    )


def process_gene(gene_name, variants, uniprot_dict):
    tmp_fasta = f"tmp_{gene_name}.fasta"
    try:
        with open(tmp_fasta, "w") as tmp:
            for header, seq in variants:
                tmp.write(f">{header}\n{seq}\n")

        # Your existing function:
        peff_entries = run_pipeline_for_fasta(gene_name, tmp_fasta)

        # Apply UniProt correction
        updated_entries = [
            replace_peff_pname(entry, gene_name, uniprot_dict)
            for entry in peff_entries
        ]

        return gene_name, updated_entries, None

    except Exception as e:
        return gene_name, [], e

    finally:
        if os.path.exists(tmp_fasta):
            os.remove(tmp_fasta)


def run_pipeline_for_entire_fasta_parallel(
        master_fasta_path,
        uniprot_tsv="Peff_File_Creation/human_uniprot_dict.tsv",
        output_peff_path="combined_output.peff",
        max_workers=4):

    if not os.path.exists(master_fasta_path):
        raise FileNotFoundError(f"FASTA not found: {master_fasta_path}")

    # Load UniProt dictionary
    uniprot_dict = load_uniprot_tsv_dict(uniprot_tsv)
    print(f"[INFO] Loaded {len(uniprot_dict)} UniProt mappings from {uniprot_tsv}")

    start_time = time.time()
    print(f"[INFO] Reading master FASTA: {master_fasta_path}")

    # ---------- Step 1: Group sequences ----------
    from collections import defaultdict
    gene_to_variants = defaultdict(list)
    current_header, current_seq = None, []

    with open(master_fasta_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_header and current_seq:
                    seq = "".join(current_seq)
                    header = current_header[1:]
                    gene_id = header.split(".")[0].strip().upper()
                    gene_to_variants[gene_id].append((header, seq))
                current_header, current_seq = line, []
            else:
                current_seq.append(line)

        # last entry
        if current_header and current_seq:
            seq = "".join(current_seq)
            header = current_header[1:]
            gene_id = header.split(".")[0].strip().upper()
            gene_to_variants[gene_id].append((header, seq))

    print(f"[INFO] Found {len(gene_to_variants)} genes/fusions in FASTA.")

    # ---------- Step 2: Parallel execution ----------
    total_variants = 0
    all_peff_entries = []

    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        future_to_gene = {
            executor.submit(process_gene, gene, variants, uniprot_dict): gene
            for gene, variants in gene_to_variants.items()
        }

        for future in as_completed(future_to_gene):
            gene_name = future_to_gene[future]
            gene_name, peff_entries, error = future.result()

            if error:
                print(f"[ERROR] Failed for {gene_name}: {error}")
            else:
                total_variants += len(peff_entries)
                all_peff_entries.extend(peff_entries)
                print(f"[PIPELINE] Finished {gene_name} ({len(peff_entries)} variants)")

    # ---------- Step 3: Write PEFF ----------
    with open(output_peff_path, "w") as out:
        for entry in all_peff_entries:
            out.write(entry if entry.endswith("\n") else entry + "\n")

    elapsed = time.time() - start_time
    print(f"\n[INFO] Combined PEFF written to: {output_peff_path}")
    print(f"[INFO] Processed {total_variants} variants in {elapsed:.2f} seconds.")
    return total_variants
