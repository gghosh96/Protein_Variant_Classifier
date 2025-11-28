import os
import re
from collections import defaultdict

def assign_consistent_ids(input_folder, output_folder):
    """
    Assign consistent, unique IDs for entries within each PEFF file.
    - IDs are stable per gene and per structural signature.
    - Canonical variants use signature 'canonical'.
    - SAV-only variants inherit the canonical ID.
    - Unknown entries always get NEW IDs.
    """
    os.makedirs(output_folder, exist_ok=True)

    id_map = {}        # (gene, structural_signature) -> ID
    gene_counters = {} # gene -> int counter for new IDs

    for filename in sorted(os.listdir(input_folder)):
        if not filename.endswith(".peff"):
            continue

        in_path  = os.path.join(input_folder, filename)
        out_path = os.path.join(output_folder, filename)

        with open(in_path) as f_in, open(out_path, "w") as f_out:

            for line in f_in:
                if not line.startswith(">"):
                    f_out.write(line)
                    continue

                # ----- Extract gene -----
                g = re.search(r'\\GName=([A-Za-z0-9_-]+)', line)
                gene = g.group(1) if g else None

                # ----- Remove metadata -----
                header_main = re.split(r'\\PName=|\\GName=|\\Length=', line)[0].strip()

                # ----- Determine flags -----
                has_sav = "\\VariantSimple=" in line
                has_unknown = "unknown|" in header_main

                # ----- Structural signature -----
                signature = header_main

                if "canonical" in signature:
                    signature = "canonical"

                # ----- Assign ID -----
                if has_unknown:
                    # Unknown ALWAYS gets a new ID
                    gene_counters[gene] = gene_counters.get(gene, 0) + 1
                    new_id = f"{gene}.{gene_counters[gene]}"
                    id_map[(gene, signature)] = new_id

                else:
                    key = (gene, signature)

                    if key not in id_map:
                        # new structural variant
                        gene_counters[gene] = gene_counters.get(gene, 0) + 1
                        new_id = f"{gene}.{gene_counters[gene]}"
                        id_map[key] = new_id
                    else:
                        new_id = id_map[key]

                    # SAV inherits canonical ID
                    if has_sav:
                        canonical_key = (gene, "canonical")
                        if canonical_key in id_map:
                            new_id = id_map[canonical_key]

                # Replace the ID at the start of the header
                updated = re.sub(r"^>[A-Za-z0-9_.-]+", f">{new_id}", line)
                f_out.write(updated)

    print("✔ Step 1 complete: Written cleaned files to:", output_folder)
    return id_map

def harmonize_ids_across_folder(input_folder, output_folder):
    """
    Unifies IDs between files:
    - Identical structural signatures resolve to identical IDs.
    - Canonical ID dominates across files.
    - Unknowns remain unique.
    """
    os.makedirs(output_folder, exist_ok=True)

    variant_groups = defaultdict(list)  # signature → list of (file, header)
    file_contents = {}

    # ----- First pass: load headers and signatures -----
    for fname in sorted(os.listdir(input_folder)):
        if not fname.endswith(".peff"):
            continue

        path = os.path.join(input_folder, fname)

        headers = []
        seqs = []
        current_header = None

        with open(path) as f:
            for l in f:
                if l.startswith(">"):
                    current_header = l.rstrip("\n")
                    headers.append(current_header)
                else:
                    seqs.append(l)

                # Extract signature same as step 1
                sig = re.split(r'\\PName=|\\GName=|\\Length=', current_header)[0]

                variant_groups[sig].append((fname, current_header))

        file_contents[fname] = (headers, seqs)

    # ----- Assign unified IDs -----
    unified_id_map = {}
    gene_counters = defaultdict(int)

    for signature, items in variant_groups.items():

        # pick first representative
        fname, header = items[0]

        # extract gene
        g = re.search(r'\\GName=([A-Za-z0-9_-]+)', header)
        gene = g.group(1) if g else "UNKNOWN"

        # assign ID if not assigned
        if signature not in unified_id_map:
            gene_counters[gene] += 1
            unified_id_map[signature] = f"{gene}.{gene_counters[gene]}"

    # ----- Second pass: rewrite files with unified IDs -----
    for fname, (headers, seqs) in file_contents.items():

        out_path = os.path.join(output_folder, fname)
        with open(out_path, "w") as f_out:

            h_index = 0

            for line in open(os.path.join(input_folder, fname)):
                if line.startswith(">"):
                    sig = re.split(r'\\PName=|\\GName=|\\Length=', line)[0]

                    new_id = unified_id_map[sig]
                    updated = re.sub(r"^>[A-Za-z0-9_.-]+", f">{new_id}", line)
                    f_out.write(updated)
                    h_index += 1

                else:
                    f_out.write(line)

    print("✔ Step 2 complete: Harmonized IDs across all files →", output_folder)
    return unified_id_map
