from typing import List, Tuple, Dict, Any
from helper_utils import map_query_to_exons_bulk, get_flanking_query_positions, find_discontinuous_segments

# ---------------- Classification function with detailed mapping ----------------
def classify_query_exact(
    query: str,
    canonical: str,
    exon_aa_list: List[str],
    full_frames: List[Tuple[str, List[Any]]],
    min_contig_len: int = 5,
) -> Dict[str, Any]:
    """
    Exon-aware protein variant classifier that records all classification types
    occurring in the query, including SAVs, terminal/internal alterations,
    exon skipping, frameshifts, intron retention, readthroughs, exclusive exons,
    and unknown regions.
    """

    out: Dict[str, Any] = {
        'query': query,
        'primary_classification': None,
        'all_classifications': [],  # list of {'type':..., 'region':...}
        'details': {}
    }

    def record_classification(cls_type: str, region: tuple):
        out['all_classifications'].append({'type': cls_type, 'region': region})
        if out['primary_classification'] is None:
            out['primary_classification'] = cls_type

    # -------------------- Bulk mapping to exons --------------------
    exon_status = map_query_to_exons_bulk(query, exon_aa_list)
    out['details']['exon_status'] = exon_status
    
    # -------------------- Check canonical --------------------
    covered_query_indices = set()
    for ex in exon_status:
        covered_query_indices.update(ex['matches'])

    # -------------------- EARLY THRESHOLD CHECK --------------------
    mapped_fraction = len(covered_query_indices) / len(query)
    min_mapped_fraction = 0.2  # 20%
    if mapped_fraction < min_mapped_fraction:
        record_classification('unknown', (0, len(query)))
        return out

    if all(ex['status'] == 'full' for ex in exon_status) and len(covered_query_indices) == len(query):
        record_classification('canonical', (0, len(query)))
        return out

    # Initialize discontinuous_matches to an empty list
    discontinuous_matches = []

    # -------------------- Terminal vs internal skipped exons --------------------
    full_exons = [ex['exon'] for ex in exon_status if ex['status'] == 'full']
    absent_exons = [ex['exon'] for ex in exon_status if ex['status'] == 'absent']
    partial_exons = [ex for ex in exon_status if ex['status'] == 'partial']

    internal_skipped, terminal_nterm, terminal_cterm = [], [], []

    if full_exons:
        first_full, last_full = min(full_exons), max(full_exons)
        for ex in absent_exons:
            if ex < first_full:
                terminal_nterm.append(ex)
            elif ex > last_full:
                terminal_cterm.append(ex)
            else:
                internal_skipped.append(ex)
    else:
        terminal_nterm = absent_exons[:]

    # -------------------- Record exon skipping / terminal events (query positions + exon number) --------------------
    all_matched_indices = sorted(idx for ex in exon_status for idx in ex['matches'])
    
    # Internal skipped exons
    for ex in internal_skipped:
        ex_matches = [idx for e in exon_status if e['exon'] == ex for idx in e['matches']]
        if ex_matches:
            region = (min(ex_matches), max(ex_matches)+1)
        else:
            # Use flanking query positions
            left, right = get_flanking_query_positions(ex, exon_status, len(query))
            region = (left, right)
        record_classification('exon_skipping', {'region': region, 'exon': ex})
    
    # N-terminal skipped exons
    for ex in terminal_nterm:
        ex_matches = [idx for e in exon_status if e['exon'] == ex for idx in e['matches']]
        if ex_matches:
            region = (min(ex_matches), max(ex_matches)+1)
        else:
            # Query-relative: everything before first matched query position
            first_matched = min(all_matched_indices) if all_matched_indices else len(query)
            region = (0, first_matched)
        record_classification('terminal_alternate_start', {'region': region, 'exon': ex})
    
    # C-terminal skipped exons
    for ex in terminal_cterm:
        ex_matches = [idx for e in exon_status if e['exon'] == ex for idx in e['matches']]
        if ex_matches:
            region = (min(ex_matches), max(ex_matches)+1)
        else:
            # Query-relative: everything after last matched query position
            last_matched = max(all_matched_indices) if all_matched_indices else 0
            region = (last_matched+1, len(query))
        record_classification('terminal_alternate_stop', {'region': region, 'exon': ex})

    # -------------------- Partial exon handling & SAVs (query-relative) --------------------
    if partial_exons:
        internal_alternatives = []
        sav_events = []
    
        for ex in partial_exons:
            ex_i = ex['exon']
            exon_seq_ref = exon_aa_list[ex_i - 1]
            exon_len_ref = len(exon_seq_ref)
            matched_relative = sorted(set(ex['matches_relative']))
            matched_query_indices = sorted(set(ex['matches']))  # query positions
    
            missing_n_term = matched_relative and matched_relative[0] > 0
            missing_c_term = matched_relative and matched_relative[-1] < exon_len_ref - 1
    
            # Terminal exons
            if ex_i == 1 and missing_n_term:
                record_classification('terminal_alternate_start', (matched_query_indices[0], matched_query_indices[-1] + 1))
                continue
            elif ex_i == len(exon_aa_list) and missing_c_term:
                record_classification('terminal_alternate_stop', (matched_query_indices[0], matched_query_indices[-1] + 1))
                continue
    
            # Internal truncations
            if missing_n_term and not missing_c_term:
                internal_alternatives.append({'exon': ex_i, 'type': 'internal_alternate_start'})
            elif missing_c_term and not missing_n_term:
                internal_alternatives.append({'exon': ex_i, 'type': 'internal_alternate_stop'})
            elif missing_n_term and missing_c_term:
                internal_alternatives.append({'exon': ex_i, 'type': 'internal_alternate_both'})
    
        # -------------------- Unified SAV / indel detection --------------------
        ref_to_query = {idx: ex['matches'][matched_relative.index(idx)] for idx in matched_relative}
        query_to_ref = {v: k for k, v in ref_to_query.items()}
        
        ref_indices_set = set(range(len(exon_seq_ref)))
        query_indices_set = set(range(min(ex['matches']), max(ex['matches']) + 1))
        
        # Track query positions already used for any variant
        used_positions = set()
        
        # Handle substitutions and deletions
        for ref_idx in ref_indices_set:
            query_pos = ref_to_query.get(ref_idx)
            ref_aa = exon_seq_ref[ref_idx]
        
            # --- Substitution check ---
            if query_pos is not None:
                query_aa = query[query_pos]
                if ref_aa != query_aa and query_pos not in used_positions:
                    sav_event = {
                        "exon": ex_i,
                        "query_pos": query_pos,
                        "SAV": f"{ref_aa}→{query_aa}"
                    }
                    sav_events.append(sav_event)
                    record_classification('SAV', (query_pos, query_pos + 1))
                    used_positions.add(query_pos)
        
            # --- Deletion check ---
            elif ref_idx not in used_positions:  # skip if substitution already used this position
                # Deletion — infer position relative to previous match
                if matched_relative:
                    prev_idx = max((i for i in matched_relative if i < ref_idx), default=None)
                    if prev_idx is not None:
                        query_pos = ref_to_query[prev_idx] + 1
                    else:
                        query_pos = min(ex['matches'])
                else:
                    query_pos = min(ex['matches'])
        
                # Skip deletion if position is already used or adjacent to a substitution
                if any(abs(query_pos - u) <= 1 for u in used_positions):
                    continue
        
                sav_event = {
                    "exon": ex_i,
                    "query_pos": query_pos,
                    "SAV": f"{ref_aa}→*"
                }
                sav_events.append(sav_event)
                record_classification('SAV', (query_pos, query_pos + 1))
                used_positions.add(query_pos)
        
        # Handle insertions
        for query_idx in query_indices_set:
            if query_idx not in query_to_ref and query_idx not in used_positions:
                ins_aa = query[query_idx]
                sav_event = {
                    "exon": ex_i,
                    "query_pos": query_idx,
                    "SAV": f"*→{ins_aa}"
                }
                sav_events.append(sav_event)
                record_classification('SAV', (query_idx, query_idx + 1))
                used_positions.add(query_idx)
   
        # ---------------- Correct internal -> terminal (N- and C-terminal) ----------------
        if internal_alternatives:
            # N-terminal upgrade
            first_query_idx = min(idx for ex in exon_status for idx in ex['matches'])
            for alt in internal_alternatives:
                exon_matches = [ex for ex in exon_status if ex['exon'] == alt['exon']][0]['matches']
                if alt['type'] == 'internal_alternate_start' and first_query_idx in exon_matches:
                    alt['type'] = 'terminal_alternate_start'
        
            # C-terminal upgrade
            full_or_partial_exons = [ex for ex in exon_status if ex['status'] in ('full', 'partial')]
            if full_or_partial_exons:
                last_query_idx = max(idx for ex in full_or_partial_exons for idx in ex['matches'])
                last_exon_in_query = max(full_or_partial_exons, key=lambda e: max(e['matches']))
        
                # Upgrade internal_alternate_stop if exon contains last AA of query
                for alt in internal_alternatives:
                    if alt['type'] == 'internal_alternate_stop':
                        exon_matches = [ex for ex in exon_status if ex['exon'] == alt['exon']][0]['matches']
                        if last_query_idx in exon_matches:
                            alt['type'] = 'terminal_alternate_stop'
        
                # If last exon in query is not the canonical last exon, mark as terminal_alternate_stop
                if last_exon_in_query['exon'] != len(exon_aa_list):
                    region = (min(last_exon_in_query['matches']), max(last_exon_in_query['matches']) + 1)
                    record_classification('terminal_alternate_stop', region)

    
        # ---------------- Record internal alternative events ----------------
        for alt in internal_alternatives:
            ex_matches = [idx for e in exon_status if e['exon'] == alt['exon'] for idx in e['matches']]
            region = (min(ex_matches), max(ex_matches) + 1) if ex_matches else None
            record_classification(alt['type'], region)
    
        # ---------------- Save SAV details ----------------
        if sav_events:
            out.setdefault('details', {})['SAVs'] = sav_events

    # -------------------- Novel regions: intron retention / exclusive exon / frameshift / readthrough / unknown --------------------

    novel_regions_details = []
    current_region = []

    # Identify contiguous stretches of query not covered by exons
    for i in range(len(query)):
        if i not in covered_query_indices:
            current_region.append(i)
        elif current_region:
            novel_regions_details.append((current_region[0], current_region[-1] + 1))
            current_region = []
    if current_region:
        novel_regions_details.append((current_region[0], current_region[-1] + 1))

    # --- Main loop over all novel regions ---
    for start, end in novel_regions_details:
        sub = query[start:end]
        region_len = len(sub)
        if region_len == 0:
            continue

        # ---------------- Step 0: Short regions treated as SAV (subs/indels) ----------------
        if region_len <= 3:
            for idx, aa in enumerate(sub):
                query_pos = start + idx  # Map query position to exon
                # Find which exon this query position belongs to
                for ex_idx, ex_seq in enumerate(exon_aa_list):
                    exon_start = sum(len(e) for e in exon_aa_list[:ex_idx])
                    exon_end = exon_start + len(ex_seq)
                    if exon_start <= query_pos < exon_end:
                        ref_idx = query_pos - exon_start
                        ref_aa = ex_seq[ref_idx]
        
                        # Substitution
                        if aa != ref_aa:
                            sav_event = {
                                "exon": ex_idx + 1,
                                "query_pos": query_pos,
                                "SAV": f"{ref_aa}→{aa}"
                            }
                            out.setdefault('details', {}).setdefault('SAVs', []).append(sav_event)
                            record_classification('SAV', (query_pos, query_pos + 1))
        
                        # Check for deletion at this position (if reference AA is missing in query)
                        # For short regions, this is rare, but we can mark as DEL if needed
                        # Optional: can check if query[query_pos] does not exist (outside region) to call DEL
        
                        # Insertions (query AA not in reference)
                        # For short regions, if idx exceeds reference length, treat as insertion
                        if ref_idx >= len(ex_seq):
                            sav_event = {
                                "exon": ex_idx + 1,
                                "query_pos": query_pos,
                                "SAV": f"*→{aa}"
                            }
                            out.setdefault('details', {}).setdefault('SAVs', []).append(sav_event)
                            record_classification('SAV', (query_pos, query_pos + 1))
                        break
        
            # Still keep novel_regions entry if needed
            out.setdefault('details', {}).setdefault('novel_regions', []).append({
                'type': 'SAV',
                'region': (start, end),
                'sequence': sub
            })
            continue

        # ---------------- Step 1: Internal novel region flanked by canonical ----------------
        if (start - 1) in covered_query_indices and end in covered_query_indices:
            # Step 1a — Continuous search of novel region alone
            novel_match_frames = []
            for frame_idx, (aa_seq, _) in enumerate(full_frames):
                for i in range(len(aa_seq) - region_len + 1):
                    window = aa_seq[i:i + region_len]
                    mismatches = sum(1 for a, b in zip(window, sub) if a != b)
                    if mismatches <= min(3, region_len):
                        novel_match_frames.append(frame_idx)
                        break
        
            # --- Proceed only if the novel region aligns somewhere ---
            if novel_match_frames:
                # Step 1b — Test concatenation with upstream exon (4 AA before region)
                prev_aa_start = max(0, start - 4)
                concat_up = query[prev_aa_start:end]
                concat_up_frames = []
                for frame_idx, (aa_seq, _) in enumerate(full_frames):
                    for i in range(len(aa_seq) - len(concat_up) + 1):
                        window = aa_seq[i:i + len(concat_up)]
                        mismatches = sum(1 for a, b in zip(window, concat_up) if a != b)
                        if mismatches <= min(1, len(concat_up)):
                            concat_up_frames.append(frame_idx)
                            break
        
                # Step 1c — Test concatenation with downstream exon (4 AA after region)
                next_aa_end = min(len(query), end + 4)
                concat_down = query[start:next_aa_end]
                concat_down_frames = []
                for frame_idx, (aa_seq, _) in enumerate(full_frames):
                    for i in range(len(aa_seq) - len(concat_down) + 1):
                        window = aa_seq[i:i + len(concat_down)]
                        mismatches = sum(1 for a, b in zip(window, concat_down) if a != b)
                        if mismatches <= min(1, len(concat_down)):
                            concat_down_frames.append(frame_idx)
                            break
        
                # Step 1d — Combined classification logic
                if concat_up_frames and concat_down_frames:
                    novel_type = 'intron_retention'
                elif concat_up_frames and not concat_down_frames:
                    novel_type = 'internal_alternate_stop'
                elif concat_down_frames and not concat_up_frames:
                    novel_type = 'internal_alternate_start'
                else:
                    novel_type = 'exclusive_exon'
        
                # Record classification
                record_classification(novel_type, (start, end))
                out.setdefault('details', {}).setdefault('novel_regions', []).append({
                    'type': novel_type,
                    'region': (start, end),
                    'frame': (
                        concat_up_frames[0] if concat_up_frames
                        else concat_down_frames[0] if concat_down_frames
                        else novel_match_frames[0]
                    ),
                })
                continue

            # Step 1c — Optimized discontinuous search
            discontinuous_matches = find_discontinuous_segments(sub, start, full_frames)

            # Step 1d — Classify based on discontinuous coverage
            all_indices = set()
            for d in discontinuous_matches:
                all_indices.update(range(d['segment'][0], d['segment'][1]))
            if all(idx in all_indices for idx in range(start, end)):
                novel_type = 'exclusive_exon'
            else:
                novel_type = 'unknown'

            record_classification(novel_type, (start, end))
            out.setdefault('details', {}).setdefault('novel_regions', []).append({
                'type': novel_type,
                'region': (start, end),
                'frame': discontinuous_matches[0]['frame'] if discontinuous_matches else None,
                'discontinuous_matches': discontinuous_matches
            })
            continue  # Skip Step 2/3 for this region

        # ---------------- Step 2: Continuous novel region match ----------------
        matched_frame_idx = None
        max_mismatch = min(3, region_len)
        for frame_idx, (aa_seq, _) in enumerate(full_frames):
            for i in range(len(aa_seq) - region_len + 1):
                window = aa_seq[i:i + region_len]
                mismatches = sum(1 for a, b in zip(window, sub) if a != b)
                if mismatches <= max_mismatch:
                    matched_frame_idx = frame_idx
                    break
            if matched_frame_idx is not None:
                break

        discontinuous_matches = []
        if matched_frame_idx is None:
            # Step 2a: optimized discontinuous segment search
            discontinuous_matches = find_discontinuous_segments(sub, start, full_frames)

            # If fully covered → exclusive_exon
            all_indices = set()
            for d in discontinuous_matches:
                all_indices.update(range(d['segment'][0], d['segment'][1]))
            if all(idx in all_indices for idx in range(start, end)):
                record_classification('exclusive_exon', (start, end))
                out.setdefault('details', {}).setdefault('novel_regions', []).append({
                    'type': 'exclusive_exon',
                    'region': (start, end),
                    'frame': discontinuous_matches[0]['frame'] if discontinuous_matches else None,
                    'discontinuous_matches': discontinuous_matches
                })
                continue
            else:
                record_classification('unknown', (start, end))
                out.setdefault('details', {}).setdefault('novel_regions', []).append({
                    'type': 'unknown',
                    'region': (start, end)
                })
                continue

        # ---------------- Step 3: Concatenated region check ----------------
        if start == 0:
            continue

        prev_aa_start = max(0, start - 4)
        concatenated_seq = query[prev_aa_start:end]
        concatenated_match_frames = []

        for frame_idx, (aa_seq, _) in enumerate(full_frames):
            for i in range(len(aa_seq) - len(concatenated_seq) + 1):
                window = aa_seq[i:i + len(concatenated_seq)]
                mismatches = sum(1 for a, b in zip(window, concatenated_seq) if a != b)
                if mismatches <= min(3, len(concatenated_seq)):
                    concatenated_match_frames.append(frame_idx)
                    break

        if concatenated_match_frames:
            novel_type = 'intron_retention_with_premature_stop'
        else:
            preceding_exon_status = None
            for ex in reversed(exon_status):
                if ex['status'] == 'absent':
                    continue
                if ex.get('matches') and max(ex['matches']) >= start:
                    continue
                if ex['status'] in ('full', 'partial'):
                    preceding_exon_status = ex['status']
                    break

            if preceding_exon_status == 'full':
                novel_type = 'exclusive_exon'
            elif preceding_exon_status == 'partial':
                novel_type = 'frameshift'
            else:
                novel_type = 'frameshift'

        record_classification(novel_type, (start, end))
        out.setdefault('details', {}).setdefault('novel_regions', []).append({
            'type': novel_type,
            'region': (start, end),
            'frame': matched_frame_idx,
            'discontinuous_matches': discontinuous_matches
        })
    
    # -------------------- Special handling: novel region at the start of the query --------------------
    if novel_regions_details and novel_regions_details[0][0] == 0:
        start, end = novel_regions_details[0]
        sub = query[start:end]
        region_len = len(sub)
    
        # ✅ Step 0: Skip if this region is already classified (e.g. SAV)
        already_classified = any(
            (
                (det.get('region') == (start, end))
                for det_list in out.get('details', {}).values()
                for det in det_list if isinstance(det, dict)
            )
        )
        if already_classified:
            # Do not reclassify this region (prevents double-counting SAV + intron_retention)
            return out
    
        # Step 1: Try continuous mapping of novel start region
        continuous_match_frames = []
        for frame_idx, (aa_seq, _) in enumerate(full_frames):
            for i in range(len(aa_seq) - region_len + 1):
                window = aa_seq[i:i+region_len]
                mismatches = sum(1 for a, b in zip(window, sub) if a != b)
                if mismatches <= min(3, region_len):
                    continuous_match_frames.append(frame_idx)
                    break
    
        if continuous_match_frames:
            # Step 2: Concatenation test with first 4 AAs of first canonical exon
            first_exon_seq = exon_aa_list[0] if exon_aa_list else ""
            concat_seq = sub + first_exon_seq[:4]  # prepend 4 canonical AAs
            concatenated_maps = []
            for frame_idx, (aa_seq, _) in enumerate(full_frames):
                for i in range(len(aa_seq) - len(concat_seq) + 1):
                    window = aa_seq[i:i+len(concat_seq)]
                    mismatches = sum(1 for a, b in zip(window, concat_seq) if a != b)
                    if mismatches <= min(3, len(concat_seq)):
                        concatenated_maps.append(frame_idx)
                        break
    
            special_type = 'terminal_alternate_start' if concatenated_maps else 'exclusive_exon'
    
        else:
            # Step 3: If no continuous match, try optimized discontinuous mapping
            discontinuous_matches = find_discontinuous_segments(sub, start, full_frames)
            special_type = 'exclusive_exon'
    
        # Record the classification (if necessary)
        record_classification(special_type, (start, end))
        out.setdefault('details', {}).setdefault('novel_regions', []).append({
            'type': special_type,
            'region': (start, end),
            'discontinuous_matches': discontinuous_matches if not continuous_match_frames else []
        })
    
    # Fallback
    if not out['all_classifications']:
        record_classification('unknown', (0, len(query)))

    return out