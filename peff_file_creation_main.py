import sys
from pathlib import Path
import tempfile
import shutil

from peff_file.pipeline import run_pipeline_for_entire_fasta_parallel
from variant_identifier.identifier_tools import assign_consistent_ids, harmonize_ids_across_folder

def main():
    # ---------------- REQUIRE input folder ----------------
    if len(sys.argv) < 2:
        print("Usage: python main.py <input_fasta_folder>")
        sys.exit(1)

    input_folder = Path(sys.argv[1])
    if not input_folder.exists() or not input_folder.is_dir():
        raise NotADirectoryError(f"Invalid folder: {input_folder}")

    # ---------------- Final output folder ----------------
    final_output = input_folder / "final_peff"
    final_output.mkdir(exist_ok=True)

    # ---------------- Temp folder for intermediates ----------------
    temp_root = Path(tempfile.mkdtemp())
    temp_raw       = temp_root / "raw"
    temp_assigned  = temp_root / "assigned"

    temp_raw.mkdir()
    temp_assigned.mkdir()

    print(f"[INFO] Using temporary workspace: {temp_root}\n")

    # ---------------- Find all .fasta files ----------------
    fasta_files = sorted(input_folder.glob("*.fasta"))
    if not fasta_files:
        raise FileNotFoundError(f"No FASTA files found in {input_folder}")

    print(f"[INFO] Found {len(fasta_files)} FASTA files.\n")

    # ---------------- Step 1: Generate PEFFs in temp folder ----------------
    for fasta_path in fasta_files:
        print(f"[INFO] Processing FASTA → {fasta_path.name}")

        out_peff = temp_raw / (fasta_path.stem + ".peff")

        total_variants = run_pipeline_for_entire_fasta_parallel(
            str(fasta_path),
            str(out_peff)
        )

        print(f"[INFO] Temp PEFF created: {out_peff.name}")
        print(f"[INFO] Variants processed: {total_variants}\n")

    # ---------------- Step 2: Assign consistent IDs (still temp) ----------------
    print("[INFO] Assigning consistent IDs inside each file...\n")
    assign_consistent_ids(
        input_folder=str(temp_raw),
        output_folder=str(temp_assigned)
    )

    # ---------------- Step 3: Harmonize IDs across files → FINAL folder ----------------
    print("[INFO] Harmonizing IDs across folder...\n")
    harmonize_ids_across_folder(
        input_folder=str(temp_assigned),
        output_folder=str(final_output)
    )

    # ---------------- Clean up temporary folder ----------------
    print(f"\n[INFO] Removing temporary folder: {temp_root}")
    shutil.rmtree(temp_root)

    print("\n✔ All done!")
    print("Final harmonized PEFFs located in:", final_output)


if __name__ == "__main__":
    main()
