import re

def resolve_overlaps(all_classifications):
    """
    Resolve overlapping classifications by priority for PEFF export,
    keeping the longest terminal alternate start/stop event if multiples exist,
    and allowing SAVs to coexist with all other variants.
    """

    if not all_classifications:
        return []

    priority_order = {
        "frameshift": 1,
        "intron_retention": 1,
        "intron_retention_with_premature_stop": 1,
        "exclusive_exon": 1,
        "SAV": 2,
        "terminal_alternate_start": 3,
        "terminal_alternate_stop": 3,
        "exon_skipping": 3,
        "internal_alternate_start": 4,
        "internal_alternate_stop": 4,
        "internal_alternate_both": 4,
        "unknown": 4
    }

    def get_region_bounds(c):
        """Extract start and end coordinates for overlap comparison."""
        r = c.get("region")
        ctype = c.get("type", "")
        if isinstance(r, (list, tuple)) and len(r) >= 2:
            if r[0] is not None and r[1] is not None:
                # Allow same-start-stop for exon_skipping and terminal_alternate_stop/start
                if ctype not in ["exon_skipping", "terminal_alternate_stop", "terminal_alternate_start"] and r[1] <= r[0]:
                    return None
                return r[0], r[1]
        elif isinstance(r, dict):
            inner = r.get("region")
            if isinstance(inner, (list, tuple)) and len(inner) >= 2:
                if inner[0] is not None and inner[1] is not None:
                    if ctype not in ["exon_skipping", "terminal_alternate_stop", "terminal_alternate_start"] and inner[1] <= inner[0]:
                        return None
                    return inner[0], inner[1]
        return None

    # Filter valid classifications
    valid_classifications = [c for c in all_classifications if get_region_bounds(c) is not None]

    # --- Keep only the longest terminal ALT events ---
    def keep_longest_terminal(terminals):
        """Keep only the longest terminal event; if ties, keep the first."""
        if not terminals:
            return []
        # Prefer nonzero-length events, fallback to first if all zero-length
        nonzero = [c for c in terminals if get_region_bounds(c)[1] > get_region_bounds(c)[0]]
        if nonzero:
            longest = max(nonzero, key=lambda c: get_region_bounds(c)[1] - get_region_bounds(c)[0])
        else:
            longest = terminals[0]
        return [longest]

    # Collect and filter terminal variants
    terminal_start = keep_longest_terminal(
        [c for c in valid_classifications if c.get("type") == "terminal_alternate_start"]
    )
    terminal_stop = keep_longest_terminal(
        [c for c in valid_classifications if c.get("type") == "terminal_alternate_stop"]
    )

    # Remove all other terminal entries
    valid_classifications = [
        c for c in valid_classifications
        if c.get("type") not in ["terminal_alternate_start", "terminal_alternate_stop"]
    ]
    # Add back the longest ones
    valid_classifications.extend(terminal_start + terminal_stop)

    # Sort by start position
    valid_classifications.sort(key=lambda x: get_region_bounds(x)[0])

    resolved = []
    while valid_classifications:
        current = valid_classifications.pop(0)
        cur_bounds = get_region_bounds(current)
        if not cur_bounds:
            continue
        cur_start, cur_end = cur_bounds
        cur_type = current["type"]
        cur_priority = priority_order.get(cur_type, 5)

        to_remove = []
        for other in valid_classifications:
            oth_bounds = get_region_bounds(other)
            if oth_bounds is None:
                continue
            oth_start, oth_end = oth_bounds
            oth_type = other["type"]
            oth_priority = priority_order.get(oth_type, 5)

            # --- SAVs coexist with everything ---
            if cur_type == "SAV" or oth_type == "SAV":
                continue

            # --- Standard overlap removal by priority ---
            overlap = not (cur_end < oth_start or cur_start > oth_end)
            if overlap:
                if cur_priority <= oth_priority:
                    to_remove.append(other)
                else:
                    current = None
                    break

        if current:
            resolved.append(current)
        for r in to_remove:
            if r in valid_classifications:
                valid_classifications.remove(r)

    return resolved


def generate_peff_entry(
    classifier_output,
    variant_id,
    query_sequence,
    canonical_sequence,
    protein_name,
    gene_name,
    exon_aa_list
):
    """
    Generate a PEFF entry where:
    - Longest terminal alternate start/stop events are kept.
    - All SAVs are always included, even if overlapping terminal ALTs.
    - Other complex variants are included as before.
    """

    seq_len = len(query_sequence)
    filtered_classifications = resolve_overlaps(classifier_output.get("all_classifications", []))
    variant_annotations = {}

    # Types where sequence is omitted
    seqless_types = {
        "exon_skipping",
        "terminal_alternate_start",
        "terminal_alternate_stop",
        "internal_alternate_start",
        "internal_alternate_stop",
        "internal_alternate_both",
        "unknown"
    }

    added_exon_skipping = set()

    for c in filtered_classifications:
        ctype = c.get("type")
        region = c.get("region")

        if not region:
            continue

        # Extract start/end coordinates
        if isinstance(region, dict):
            if "region" in region and isinstance(region["region"], (tuple, list)):
                start, end = region["region"]
            else:
                start = region.get("start", 0)
                end = region.get("end", start)
        elif isinstance(region, (tuple, list)):
            start, end = region
        else:
            continue

        start_1b = start + 1
        end_1b = end

        seq = "" if ctype in seqless_types else query_sequence[start:end]

        # ---------------- SAVs (always included) ----------------
        if ctype == "SAV":
            alt_aa = seq if seq else "-"
            variant_annotations.setdefault("Simple", []).append(f"({start_1b}|{alt_aa})")
        else:
            exon_info = ""
            # Exon skipping handling
            if ctype == "exon_skipping":
                if isinstance(region, dict) and "exon" in region:
                    exon_info = str(region["exon"])
                key = (start_1b, exon_info)
                if key in added_exon_skipping:
                    continue
                added_exon_skipping.add(key)
                variant_annotations.setdefault("Complex", []).append(f"{ctype}|{start_1b}||{exon_info}")
            else:
                variant_annotations.setdefault("Complex", []).append(
                    f"{ctype}|{start_1b}|{end_1b}" +
                    (f"|{seq}|{exon_info}" if seq else (f"||{exon_info}" if exon_info else ""))
                )

    # Deduplicate SAVs by query position
    variant_simple_raw = variant_annotations.get("Simple", [])
    seen_positions = set()
    variant_simple = []
    for v in variant_simple_raw:
        # Parse the position safely from "(pos|AA)"
        if v.startswith("(") and "|" in v:
            try:
                pos = int(v.split("|")[0].strip("("))
            except ValueError:
                pos = None
            if pos and pos not in seen_positions:
                seen_positions.add(pos)
                variant_simple.append(v)
        else:
            variant_simple.append(v)

    variant_complex = variant_annotations.get("Complex", [])

    # Determine canonical status (strict match)
    is_canonical = query_sequence == canonical_sequence

    if is_canonical:
        header = f">{variant_id} canonical \\PName={protein_name} \\GName={gene_name} \\Length={seq_len}"
    else:
        if variant_complex:
            complex_text = "".join([f"({v})" for v in variant_complex])
            header = f">{variant_id} {complex_text} \\PName={protein_name} \\GName={gene_name} \\Length={seq_len}"
        else:
            header = f">{variant_id} canonical \\PName={protein_name} \\GName={gene_name} \\Length={seq_len}"

    # Append all SAVs together in one string
    if variant_simple:
        simple_text = "".join(variant_simple)
        header += f" \\VariantSimple={simple_text}"

    return f"{header}\n{query_sequence}"



def remove_overlapping_exon_skips(peff_entry: str) -> str:
    """
    Remove exon_skipping VariantComplex tuples that overlap an exclusive_exon tuple.
    Transfer the exon number from the skipped exon to the exclusive_exon.
    Reconstructs VariantComplex preserving sequence and exon fields.
    """
    import re

    # Quick checks
    if "\\VariantComplex=" not in peff_entry:
        return peff_entry

    header, rest = peff_entry.split("\n", 1) if "\n" in peff_entry else (peff_entry, "")
    prefix = header.split("\\VariantComplex=")[0]
    variant_complex_raw = header.split("\\VariantComplex=")[1]

    # Extract tuples inside parentheses
    tuples = re.findall(r"\(([^()]*)\)", variant_complex_raw)
    if not tuples:
        return peff_entry

    parsed = []
    for t in tuples:
        fields = t.split("|")
        vtype = fields[0] if len(fields) > 0 else ""
        try:
            start = int(fields[1]) if len(fields) > 1 and fields[1] != "" else 0
        except ValueError:
            start = 0
        try:
            end = int(fields[2]) if len(fields) > 2 and fields[2] != "" else 0
        except ValueError:
            end = 0

        seq = ""
        exon = ""
        if len(fields) >= 5:
            seq = fields[3]
            exon = fields[4]
        elif len(fields) == 4:
            if fields[3].startswith("exon:"):
                exon = fields[3]
                seq = ""
            else:
                seq = fields[3]
                exon = ""
        parsed.append({
            "raw": t,
            "type": vtype,
            "start": start,
            "end": end,
            "sequence": seq,
            "exon": exon
        })

    # Build exclusive exon list with indexes
    exclusive_indexes = [i for i, p in enumerate(parsed) if p["type"] == "exclusive_exon"]

    # Track exon_skipping tuples to remove, but save their exon numbers
    to_remove = set()
    for i, p in enumerate(parsed):
        if p["type"] == "exon_skipping":
            for ex_i in exclusive_indexes:
                ex = parsed[ex_i]
                # Check for overlap
                if not (p["end"] < ex["start"] or p["start"] > ex["end"]):
                    # Transfer exon number if exclusive exon does not already have it
                    if not ex["exon"]:
                        ex["exon"] = p["exon"]
                    to_remove.add(i)
                    break

    # Build new list excluding removed exon_skipping
    filtered = [p for i, p in enumerate(parsed) if i not in to_remove]

    # Reconstruct VariantComplex string
    new_parts = []
    for p in filtered:
        seq_field = p["sequence"] if p["sequence"] is not None else ""
        exon_field = p["exon"] if p["exon"] is not None else ""
        new_parts.append(f"({p['type']}|{p['start']}|{p['end']}|{seq_field}|{exon_field})")

    new_variant_complex = "".join(new_parts)
    new_header = f"{prefix}\\VariantComplex={new_variant_complex}"

    if rest:
        return new_header + "\n" + rest
    else:
        return new_header