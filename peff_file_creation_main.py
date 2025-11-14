import os
from peff_file import run_pipeline_for_entire_fasta  # or run_pipeline_for_fasta if per-gene

def main():
    # ---------- User sets the FASTA file path ----------
    fasta_path = "data/all_variants.fasta"  # <-- replace with your FASTA
    if not os.path.exists(fasta_path):
        raise FileNotFoundError(f"FASTA not found: {fasta_path}")

    # ---------- Generate output PEFF path ----------
    base, _ = os.path.splitext(fasta_path)
    output_peff_path = base + ".peff"

    # ---------- Run the pipeline ----------
    total_variants = run_pipeline_for_entire_fasta(fasta_path, output_peff_path)

    print(f"[INFO] PEFF file created: {output_peff_path}")
    print(f"[INFO] Total variants processed: {total_variants}")

if __name__ == "__main__":
    main()
