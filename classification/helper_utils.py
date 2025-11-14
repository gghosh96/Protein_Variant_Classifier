from typing import List, Tuple, Dict, Any

# -------------------- Helper: bulk mapping to exons --------------------
def map_query_to_exons_bulk(query: str, exon_aa_list: List[str], min_contig_len: int = 5):
    exon_status = [
        {'exon': i + 1, 'status': 'absent', 'matches': [], 'matches_relative': [], 'alt_exon_seq': ''}
        for i in range(len(exon_aa_list))
        ]
    assigned_query_indices = set()
    
    for qstart in range(len(query)):
        if qstart in assigned_query_indices:
            continue
        best_exon = None
        best_match_len = 0
        best_exon_start = None
    
        for ex_idx, exon_seq in enumerate(exon_aa_list):
            e_len = len(exon_seq)
            max_contig = 0
            exon_match_start = None
            for offset in range(e_len):
                q_pos = qstart
                e_pos = offset
                contig_len = 0
                while q_pos < len(query) and e_pos < e_len and query[q_pos] == exon_seq[e_pos]:
                    contig_len += 1
                    q_pos += 1
                    e_pos += 1
                if contig_len > max_contig:
                    max_contig = contig_len
                    exon_match_start = offset
            if max_contig > best_match_len:
                best_match_len = max_contig
                best_exon = ex_idx
                best_exon_start = exon_match_start
    
        if best_match_len >= min_contig_len:
            matched_indices = list(range(qstart, qstart + best_match_len))
            matched_relative = list(range(best_exon_start, best_exon_start + best_match_len))
            exon_status[best_exon]['matches'].extend(matched_indices)
            exon_status[best_exon]['matches_relative'].extend(matched_relative)
            for qi in matched_indices:
                assigned_query_indices.add(qi)
    
    for i, ex in enumerate(exon_status):
        exon_seq_ref = exon_aa_list[i]
        matched_set = set(ex['matches_relative'])
        exon_len = len(exon_seq_ref)
        matched_len = len(matched_set)
        ex['alt_exon_seq'] = ''.join(exon_seq_ref[j] if j in matched_set else '-' for j in range(exon_len))
        if matched_len == exon_len:
            ex['status'] = 'full'
        elif matched_len >= min_contig_len:
            ex['status'] = 'partial'
        else:
            ex['status'] = 'absent'
    
    return exon_status


# -------------------- Helper to get flanking query positions for absent exons --------------------
def get_flanking_query_positions(exon_num: int, exon_status: List[Dict], query_len: int) -> Tuple[int, int]:

# Given an exon number, return the start/end indices in the query that flank this exon (based on matched positions of other exons)

# Previous matched exon: get all query positions
    prev_matches = [idx for e in exon_status if e['exon'] < exon_num for idx in e['matches']]
    left = max(prev_matches) + 1 if prev_matches else 0

    # Next matched exon: get all query positions
    next_matches = [idx for e in exon_status if e['exon'] > exon_num for idx in e['matches']]
    right = min(next_matches) if next_matches else query_len

    return left, right

# --- Optimized discontinuous segment matcher ---
def find_discontinuous_segments(subseq, start_offset, full_frames, mismatch_thresh=3, min_seg_len=4):
    """Optimized discontinuous segment finder with regex-style prefiltering."""
    region_len = len(subseq)
    candidate_matches = []

    # Precache all k-mer locations for each frame for faster matching
    k = min_seg_len
    frame_kmers = []
    for frame_idx, (aa_seq, _) in enumerate(full_frames):
        kmer_map = {}
        for i in range(len(aa_seq) - k + 1):
            kmer = aa_seq[i:i + k]
            kmer_map.setdefault(kmer, []).append(i)
        frame_kmers.append((frame_idx, aa_seq, kmer_map))

    # Scan all subsegments of the region
    for seg_start in range(0, region_len):
        for seg_end in range(seg_start + k, region_len + 1):
            segment = subseq[seg_start:seg_end]
            prefix = segment[:k]

            # Check each frame
            for frame_idx, aa_seq, kmer_map in frame_kmers:
                if prefix not in kmer_map:
                    continue  # skip if no approximate prefix match

                for pos in kmer_map[prefix]:
                    if pos + len(segment) > len(aa_seq):
                        continue
                    window = aa_seq[pos:pos + len(segment)]
                    mismatches = sum(1 for a, b in zip(window, segment) if a != b)
                    if mismatches <= min(mismatch_thresh, len(segment)):
                        candidate_matches.append({
                            'frame': frame_idx,
                            'segment': (start_offset + seg_start, start_offset + seg_end)
                        })
                        break  # one hit per frame per segment
    # Filter overlapping segments
    covered_indices = set()
    filtered_matches = []
    for cand in sorted(candidate_matches, key=lambda x: (x['segment'][1] - x['segment'][0], -x['segment'][0]), reverse=True):
        seg_range = set(range(cand['segment'][0], cand['segment'][1]))
        if not seg_range.issubset(covered_indices):
            filtered_matches.append(cand)
            covered_indices.update(seg_range)
    return filtered_matches
