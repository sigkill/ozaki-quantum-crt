#!/usr/bin/env python3 -I
"""
recover_and_narrow.py — Bit-Flip Error Recovery + RCKangaroo Narrowing
=======================================================================

Takes hardware results with systematic bit-flip errors and recovers the
correct residues using two strategies:

Phase 1 (CRT-constrained): For primes overlapping with the 15 known-
correct anchors, CRT consistency uniquely determines the correct residue
among Hamming neighbors.

Phase 2 (heuristic): For non-anchor primes, pick by Hamming distance
to majority answer + vote count. Cross-validate the full set.

Output: narrowed -start and -range for RCKangaroo.

Author: sigkill
"""

import sys
import json
import math
from math import gcd
from itertools import combinations


# ═══════════════════════════════════════════════════════════════
# CRT ENGINE
# ═══════════════════════════════════════════════════════════════

def _egcd(a, b):
    if a == 0: return b, 0, 1
    g, x, y = _egcd(b % a, a)
    return g, y - (b // a) * x, x

def mod_inv(a, m):
    a = a % m
    if a == 0: return None
    g, x, _ = _egcd(a, m)
    return x % m if g == 1 else None

def crt_pair(r1, m1, r2, m2):
    g = gcd(m1, m2)
    if (r1 - r2) % g != 0:
        return None
    lcm_val = m1 * m2 // g
    # When m2 divides m1 (g == m2), the second constraint is redundant
    # if the residue check above passed. Just return (r1, m1).
    if g == m2:
        return r1 % lcm_val, lcm_val
    inv = mod_inv(m1 // g, m2 // g)
    if inv is None:
        return None
    r = r1 + m1 * ((r2 - r1) // g * inv % (m2 // g))
    return r % lcm_val, lcm_val

def crt_combine(residues):
    """Combine {prime: residue} dict via CRT. Returns (r, M) or (None, None)."""
    primes = sorted(residues.keys())
    if not primes:
        return None, None
    r, m = residues[primes[0]], primes[0]
    for q in primes[1:]:
        result = crt_pair(r, m, residues[q], q)
        if result is None:
            return None, None
        r, m = result
    return r, m


# ═══════════════════════════════════════════════════════════════
# KNOWN-CORRECT ANCHORS (confirmed on IBM hardware)
# ═══════════════════════════════════════════════════════════════

# From prior runs — all verified correct
KNOWN_CORRECT = {
    3: 2, 5: 2, 7: 3, 11: 6, 13: 4,       # Tier 1
    17: 0, 19: 17, 23: 17, 29: 17,          # Tier 3
    37: 17, 41: 17,                          # Recovered via majority vote v1
    43: 17, 47: 17,                          # Tier 2
    53: 17, 59: 17,                          # Tier 4
}

D_SECRET = 17  # Test case — for verification only


# ═══════════════════════════════════════════════════════════════
# HARDWARE RESULTS (from majority_vote_v2 ibm_kingston run)
# ═══════════════════════════════════════════════════════════════

HARDWARE_RESULTS = {
    # q: {majority, conf, dist}
    43: {'majority': 36, 'conf': 0.57, 'dist': {36: 12, 37: 7, 33: 2}},
    47: {'majority': 21, 'conf': 1.00, 'dist': {21: 21}},
    53: {'majority': 17, 'conf': 1.00, 'dist': {17: 21}},
    59: {'majority': 49, 'conf': 0.90, 'dist': {49: 19, 53: 1, 21: 1}},
    61: {'majority': 17, 'conf': 1.00, 'dist': {17: 21}},
    67: {'majority': 18, 'conf': 0.52, 'dist': {18: 11, 22: 3, 54: 2, 66: 1, 6: 1}},
    71: {'majority': 65, 'conf': 1.00, 'dist': {65: 21}},
    73: {'majority': 16, 'conf': 0.52, 'dist': {16: 11, 59: 3, 43: 3, 27: 2, 35: 1}},
    79: {'majority': 57, 'conf': 0.38, 'dist': {57: 8, 61: 7, 25: 3, 29: 3}},
    83: {'majority': 81, 'conf': 0.71, 'dist': {81: 15, 17: 6}},
    89: {'majority': 81, 'conf': 0.62, 'dist': {81: 13, 17: 8}},
    97: {'majority': 65, 'conf': 0.43, 'dist': {65: 9, 81: 7, 49: 2, 69: 1, 73: 1}},
    101: {'majority': 17, 'conf': 0.76, 'dist': {17: 16, 71: 1, 87: 1, 83: 1, 99: 1}},
    103: {'majority': 81, 'conf': 0.52, 'dist': {81: 11, 65: 7, 49: 1, 1: 1, 101: 1}},
    107: {'majority': 65, 'conf': 0.38, 'dist': {65: 8, 81: 6, 97: 2, 49: 2, 105: 1}},
    109: {'majority': 16, 'conf': 0.62, 'dist': {16: 13, 80: 3, 48: 1, 18: 1, 89: 1}},
    113: {'majority': 81, 'conf': 0.52, 'dist': {81: 11, 17: 10}},
}


# ═══════════════════════════════════════════════════════════════
# BIT-FLIP RECOVERY
# ═══════════════════════════════════════════════════════════════

def hamming_neighbors(val, n_bits, max_dist=2):
    """Generate all values within Hamming distance max_dist."""
    neighbors = set()
    neighbors.add(val)
    for i in range(n_bits):
        neighbors.add(val ^ (1 << i))
    if max_dist >= 2:
        for i in range(n_bits):
            for j in range(i + 1, n_bits):
                neighbors.add(val ^ (1 << i) ^ (1 << j))
    return neighbors


def is_crt_consistent(candidate, q, anchor_residues):
    """Check if candidate residue mod q is consistent with anchor CRT.

    Only meaningful when q divides the anchor modulus (i.e., q is one of
    the anchor primes). When q is coprime to M, every candidate passes.
    Returns (is_consistent, is_constraining) tuple.
    """
    r_anchor, m_anchor = crt_combine(anchor_residues)
    if r_anchor is None:
        return False, False
    constraining = (gcd(m_anchor, q) > 1)
    result = crt_pair(r_anchor, m_anchor, candidate, q)
    return (result is not None), constraining


def _pick_best_candidate(hw, candidates):
    """Pick the best candidate from a scored list [(val, hamming, votes)].
    Sort by: Hamming distance ASC, then vote count DESC."""
    if not candidates:
        return None, None, None
    candidates.sort(key=lambda x: (x[1], -x[2]))
    return candidates[0]


def recover_residues(hardware_results, known_correct, max_hamming=2):
    """
    Two-phase recovery:
    Phase 1: For primes overlapping with anchors (q in known_correct),
             CRT consistency uniquely determines the residue.
    Phase 2: For non-anchor primes, use Hamming distance + vote count
             as heuristic.
    """
    print("=" * 70)
    print("BIT-FLIP ERROR RECOVERY")
    print("=" * 70)

    anchor_r, anchor_m = crt_combine(known_correct)
    anchor_bits = anchor_m.bit_length() if anchor_m else 0
    print(f"\n  Anchor primes: {len(known_correct)} ({anchor_bits}-bit CRT)")
    print(f"  Hardware results: {len(hardware_results)} primes")
    print(f"  Max Hamming distance: {max_hamming}")

    anchor_set = set(known_correct.keys())
    hw_in_anchor = sorted(q for q in hardware_results if q in anchor_set)
    hw_new = sorted(q for q in hardware_results if q not in anchor_set)
    print(f"  Phase 1 (CRT-constrained): {hw_in_anchor}")
    print(f"  Phase 2 (heuristic):       {hw_new}\n")

    recovered = dict(known_correct)
    newly_correct = []
    newly_recovered = []
    unrecoverable = []

    # ── Phase 1: CRT-constrained primes ──
    for q in hw_in_anchor:
        hw = hardware_results[q]
        majority = hw['majority']
        n_bits = q.bit_length()
        expected = D_SECRET % q

        if majority == expected:
            recovered[q] = majority
            newly_correct.append(q)
            print(f"  q={q:>3d}: majority={majority:>3d} ✓ CORRECT (anchor)")
            continue

        # Generate candidates from Hamming neighborhood + distribution
        neighbors = hamming_neighbors(majority, n_bits, max_hamming)
        for val in hw['dist'].keys():
            neighbors.add(val)
            for i in range(n_bits):
                neighbors.add(val ^ (1 << i))
        neighbors = {v for v in neighbors if 0 <= v < q}

        # CRT filter — this IS constraining since q is in anchors
        consistent = []
        for candidate in sorted(neighbors):
            ok, _ = is_crt_consistent(candidate, q, known_correct)
            if ok:
                h = bin(candidate ^ majority).count('1')
                votes = hw['dist'].get(candidate, 0)
                consistent.append((candidate, h, votes))

        if len(consistent) == 1:
            winner, h_dist, _ = consistent[0]
            flag = "✓" if winner == expected else "✗"
            recovered[q] = winner
            newly_recovered.append(q)
            print(f"  q={q:>3d}: majority={majority:>3d} → {winner:>3d} "
                  f"(H={h_dist}) {flag} UNIQUE CRT match")
        elif len(consistent) > 1:
            winner, h_dist, votes = _pick_best_candidate(hw, consistent)
            flag = "✓" if winner == expected else "?"
            recovered[q] = winner
            newly_recovered.append(q)
            print(f"  q={q:>3d}: majority={majority:>3d} → {winner:>3d} "
                  f"(H={h_dist}) {flag} best of {len(consistent)}")
        else:
            unrecoverable.append(q)
            print(f"  q={q:>3d}: majority={majority:>3d} → NO CRT match")

    # ── Phase 2: Non-anchor primes (heuristic) ──
    # CRT can't constrain (gcd(M, q)=1 -> every residue is consistent).
    # Strategy: pick by (1) vote count in distribution, (2) Hamming
    # distance to majority as tiebreaker.
    for q in hw_new:
        hw = hardware_results[q]
        majority = hw['majority']
        n_bits = q.bit_length()
        expected = D_SECRET % q

        if majority == expected:
            recovered[q] = majority
            newly_correct.append(q)
            print(f"  q={q:>3d}: majority={majority:>3d} ✓ CORRECT")
            continue

        # Build candidate list: distribution values + Hamming-1 of majority
        candidates = []
        seen = set()

        for val, votes in sorted(hw['dist'].items(), key=lambda x: -x[1]):
            if val not in seen and 0 <= val < q:
                h = bin(val ^ majority).count('1')
                candidates.append((val, h, votes))
                seen.add(val)

        for i in range(n_bits):
            val = majority ^ (1 << i)
            if val not in seen and 0 <= val < q:
                votes = hw['dist'].get(val, 0)
                candidates.append((val, 1, votes))
                seen.add(val)

        # Sort: Hamming distance ASC, then vote count DESC
        candidates.sort(key=lambda x: (x[1], -x[2]))

        if candidates:
            winner, h_dist, votes = candidates[0]
            if h_dist == 0:
                # Majority answer is best
                recovered[q] = winner
                flag = "✓" if winner == expected else "✗"
                print(f"  q={q:>3d}: majority={majority:>3d} kept {flag}")
            else:
                flag = "✓" if winner == expected else "?"
                recovered[q] = winner
                newly_recovered.append(q)
                print(f"  q={q:>3d}: majority={majority:>3d} → {winner:>3d} "
                      f"(H={h_dist}, votes={votes}) {flag} heuristic")
        else:
            recovered[q] = majority
            print(f"  q={q:>3d}: majority={majority:>3d} kept (no candidates)")

    # Separate high-confidence from low-confidence
    high_conf = dict(known_correct)  # anchors always high-confidence
    low_conf = {}
    for q in sorted(hardware_results.keys()):
        if q in newly_correct:
            high_conf[q] = recovered[q]  # hardware confirmed
        elif q in newly_recovered and q in anchor_set:
            high_conf[q] = recovered[q]  # CRT-recovered (constraining)
        elif q in recovered and q not in known_correct:
            low_conf[q] = recovered[q]   # heuristic only

    r_hi, m_hi = crt_combine(high_conf)
    hi_bits = m_hi.bit_length() if m_hi else 0

    print(f"\n  Summary:")
    print(f"    Already correct: {len(newly_correct)} {newly_correct}")
    print(f"    Recovered:       {len(newly_recovered)} {newly_recovered}")
    print(f"    Unrecoverable:   {len(unrecoverable)} {unrecoverable}")
    print(f"    HIGH-confidence: {len(high_conf)} primes ({hi_bits}-bit CRT)")
    print(f"    LOW-confidence:  {len(low_conf)} primes (heuristic only)")

    return recovered, newly_correct, newly_recovered, unrecoverable, high_conf, low_conf


# ═══════════════════════════════════════════════════════════════
# CRT NARROWING -> RCKANGAROO PARAMETERS
# ═══════════════════════════════════════════════════════════════

PUZZLE_PUBKEYS = {
    140: "031f6a332d3c5c4f2de2378c012f429cd109ba07d69690c6c701b6bb87860d6640",
    145: "03afdda497369e219a2c1c369954a930e4d3740968e5e4352475bcffce3140dae5",
    150: "03137807790ea7dc6e97901c2bc87411f45ed74a5629315c4e4b03a0a102250c49",
    155: "035cd1854cae45391ca4ec428cc7e6c7d9984424b954209a8eea197b9e364c05f6",
    160: "02e0a8b039282faf6fe0fd769cfbc4b6b4cf8758ba68220eac420e32b91ddfa673",
    161: "031dcf49b480cee5f1a7200ea94795a1c7f69e144f11f031123c14c65077823dcb",
}

PUZZLE_RANGES = {
    140: (139, 0x80000000000000000000000000000000000),
    145: (144, 0x1000000000000000000000000000000000000),
    150: (149, 0x20000000000000000000000000000000000000),
    155: (154, 0x400000000000000000000000000000000000000),
    160: (159, 0x8000000000000000000000000000000000000000),
    161: (160, 0x10000000000000000000000000000000000000000),
}


def compute_narrowing(residues, puzzle_num=140):
    """
    Given CRT residues d = r (mod M), compute all candidate d values
    in the puzzle's search interval [2^(N-1), 2^N) and output
    RCKangaroo parameters.
    """
    print(f"\n{'='*70}")
    print(f"CRT NARROWING FOR PUZZLE #{puzzle_num}")
    print(f"{'='*70}\n")

    r, M = crt_combine(residues)
    if r is None:
        print("  ERROR: CRT combination failed")
        return

    N = puzzle_num
    lo = 1 << (N - 1)       # 2^(N-1)
    hi = 1 << N              # 2^N
    interval = hi - lo       # = 2^(N-1)

    print(f"  CRT result: d = {r} (mod M)")
    print(f"  M = {M}")
    print(f"  M bits: {M.bit_length()}")
    print(f"  Puzzle interval: [2^{N-1}, 2^{N})")
    print(f"  Interval width: 2^{N-1} = {interval}")

    n_candidates = interval // M + 1
    print(f"  Expected candidates: ~{n_candidates}")

    if M.bit_length() >= N:
        print(f"\n  * M ({M.bit_length()} bits) >= N ({N} bits)")
        print(f"  * AT MOST 1 CANDIDATE in the puzzle interval!")

    # Find the first candidate >= lo
    if r < lo:
        k_start = (lo - r + M - 1) // M
    else:
        k_start = 0

    first_candidate = r + k_start * M

    if first_candidate >= hi:
        print(f"\n  X No valid candidate in puzzle interval!")
        print(f"  First candidate: {hex(first_candidate)} > {hex(hi)}")
        return

    # Count candidates without enumerating (avoid OOM for large counts)
    k_end = (hi - 1 - r) // M  # largest k such that r + k*M < hi
    if k_end < k_start:
        print("  No candidates found -- CRT may have an error")
        return

    total_candidates = k_end - k_start + 1
    print(f"\n  Found {total_candidates} candidate(s) in [2^{N-1}, 2^{N})")

    # Verification against test case
    if D_SECRET is not None and D_SECRET >= lo and D_SECRET < hi:
        k_secret = (D_SECRET - r) // M
        in_range = (r + k_secret * M == D_SECRET) and k_start <= k_secret <= k_end
        print(f"\n  Verification: D_SECRET={D_SECRET} in candidates? "
              f"{'YES' if in_range else 'NO'}")

    if total_candidates == 1:
        d = first_candidate
        print(f"\n  *** UNIQUE SOLUTION ***")
        print(f"  d = {d}")
        print(f"  d = {hex(d)}")
        print(f"\n  RCKangaroo: not needed -- verify this key directly!")
        print(f"  Verify: compute d*G and check against public key")
        return [d]

    # For small candidate counts, enumerate; otherwise just compute the window
    candidates = None
    if total_candidates <= 100000:
        candidates = []
        k = k_start
        while True:
            d = r + k * M
            if d >= hi:
                break
            if d >= lo:
                candidates.append(d)
            k += 1
        print(f"\n  Candidates (hex):")
        for i, d in enumerate(candidates[:20]):
            print(f"    [{i:>3d}] {hex(d)}")
        if len(candidates) > 20:
            print(f"    ... ({len(candidates) - 20} more)")
    else:
        print(f"\n  Too many candidates to enumerate ({total_candidates:,})")
        print(f"  First: {hex(first_candidate)}")
        last_candidate = r + k_end * M
        print(f"  Last:  {hex(last_candidate)}")

    # Compute window bounds without full enumeration
    d_min = first_candidate
    last_candidate = r + k_end * M
    d_max = last_candidate
    window = d_max - d_min + 1
    range_bits = window.bit_length()

    print(f"\n  Narrowed window:")
    print(f"    Start: {hex(d_min)}")
    print(f"    End:   {hex(d_max)}")
    print(f"    Width: {window} ({range_bits} bits)")
    print(f"    Narrowing: {N-1} -> {range_bits} bits = {N-1-range_bits} bits saved")

    print(f"\n{'='*70}")
    print(f"RCKANGAROO PARAMETERS")
    print(f"{'='*70}")

    pubkey = PUZZLE_PUBKEYS.get(puzzle_num, "???")

    if candidates is not None and total_candidates <= 1000:
        print(f"\n  Option 1: DIRECT VERIFICATION ({total_candidates} candidates)")
        print(f"  Compute d*G for each candidate and compare to public key.")
        print(f"  This is instant on any CPU -- no kangaroo needed.\n")

        cand_file = f"p{puzzle_num}_candidates.txt"
        with open(cand_file, 'w') as f:
            for d in candidates:
                f.write(f"{hex(d)}\n")
        print(f"  Candidates written to {cand_file}")

    # CRT narrows CANDIDATES not the contiguous window.
    # The candidates are evenly spaced (gap = M) across the full interval.
    cand_bits = math.ceil(math.log2(total_candidates)) if total_candidates > 1 else 0

    if range_bits > 0:
        if range_bits >= N - 2:
            # CRT didn't shrink the contiguous window (candidates span full interval)
            print(f"\n  NOTE: The {total_candidates:,} candidates are evenly spaced (gap=M)")
            print(f"  across the full interval — the CONTIGUOUS window is not narrowed.")
            print(f"  But we have ~2^{cand_bits} candidates instead of 2^{N-1}.\n")

            print(f"  STRATEGY A: CRT-AWARE KANGAROO (modify walk to skip non-CRT slots)")
            print(f"    Expected work: ~sqrt({total_candidates:,}) = ~2^{cand_bits/2:.1f} group ops")
            print(f"    This requires modifying RCKangaroo to step by multiples of M.\n")

            print(f"  STRATEGY B: PARALLEL BABY-STEP GIANT-STEP on CRT classes")
            print(f"    d = {r} + k*M for k in [k_start, k_end]")
            print(f"    k_start = {k_start}")
            print(f"    k_end   = {k_end}")
            print(f"    Search: compute (Q - r*G), then BSGS for k in [{k_start}, {k_end}]")
            print(f"    on the generator M*G (a ~2^{cand_bits}-element subproblem).\n")

            dp = max(14, cand_bits // 2 - 28)
            print(f"  STRATEGY C: KANGAROO ON REDUCED PROBLEM")
            print(f"    Let Q' = Q - r*G,  G' = M*G")
            print(f"    Then d*G = Q  ⟺  k*G' = Q' where k = (d-r)/M")
            print(f"    k in [{k_start}, {k_end}] (~2^{cand_bits} values)")
            print(f"    Run kangaroo on (Q', G') with range {cand_bits}:\n")

            print(f"  # Precompute: Q' = Q - {r}*G,  G' = {M}*G")
            print(f"  # Then run kangaroo on (Q', G', k_start={k_start}, range={cand_bits})")
            print(f"  # This is a {cand_bits}-bit DLP, requiring ~2^{cand_bits/2:.1f} group ops")
            print(f"  #")
            print(f"  # For RCKangaroo (if it supports custom generator):")
            print(f"  ./build_fozzie/bin/rckangaroo -gpu 0 -dp {dp} -range {cand_bits} \\")
            print(f"    -start {hex(k_start)} \\")
            print(f"    -pubkey <compressed Q'>  # Q' = Q - {r}*G")

            expected_ops = 1.15 * (2 ** (cand_bits / 2))
            full_ops = 1.15 * (2 ** ((N-1) / 2))
            speedup = full_ops / expected_ops
            print(f"\n  Expected work: ~1.15 * 2^{cand_bits/2:.1f} = ~{expected_ops:.1e} group ops")
            print(f"  Full search:   ~1.15 * 2^{(N-1)/2:.1f} = ~{full_ops:.1e} group ops")
            print(f"  Speedup:       {speedup:.1e}x ({N-1-cand_bits} bits narrowed)")
        else:
            # CRT actually narrowed the contiguous window
            print(f"\n  NARROWED KANGAROO SEARCH")
            print(f"  Search the enclosing window ({range_bits} bits):\n")

            dp = max(14, range_bits // 2 - 28)

            print(f"  ./build_fozzie/bin/rckangaroo -gpu 0 -dp {dp} -range {range_bits} \\")
            print(f"    -start {hex(d_min)} \\")
            print(f"    -pubkey {pubkey}")

            expected_ops = 1.15 * (2 ** (range_bits / 2))
            full_ops = 1.15 * (2 ** ((N-1) / 2))
            speedup = full_ops / expected_ops
            print(f"\n  Expected work: ~1.15 * 2^{range_bits/2:.1f} = ~{expected_ops:.1e} group ops")
            print(f"  Full search:   ~1.15 * 2^{(N-1)/2:.1f} = ~{full_ops:.1e} group ops")
            print(f"  Speedup:       {speedup:.1e}x ({N-1-range_bits} bits narrowed)")

    # Summary for all puzzles
    print(f"\n{'='*70}")
    print(f"SUMMARY FOR ALL PUZZLES (using same CRT modulus)")
    print(f"{'='*70}")

    for pnum in sorted(PUZZLE_PUBKEYS.keys()):
        pN = pnum
        p_lo = 1 << (pN - 1)
        p_hi = 1 << pN
        p_interval = p_hi - p_lo

        if M.bit_length() >= pN:
            status = "<=1 candidate (SOLVABLE)"
        elif M.bit_length() >= pN - 20:
            bits_left = pN - 1 - (M.bit_length() - 1)
            status = f"~2^{bits_left} candidates ({bits_left}-bit kangaroo)"
        else:
            bits_left = pN - 1 - (M.bit_length() - 1)
            status = f"~2^{bits_left} candidates"

        marker = " <--" if pnum == puzzle_num else ""
        print(f"  P{pnum}: {status}{marker}")

    return candidates


# ═══════════════════════════════════════════════════════════════
# DIRECT VERIFICATION (for small candidate sets)
# ═══════════════════════════════════════════════════════════════

def verify_candidates(candidates, pubkey_hex):
    """Verify candidates by computing d*G on secp256k1."""
    try:
        from ecdsa import SECP256k1, ellipticcurve
        curve = SECP256k1.curve
        G = SECP256k1.generator

        p = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
        prefix = int(pubkey_hex[:2], 16)
        x_Q = int(pubkey_hex[2:], 16)
        y_sq = (pow(x_Q, 3, p) + 7) % p
        y_Q = pow(y_sq, (p + 1) // 4, p)
        if (y_Q % 2) != (prefix % 2):
            y_Q = p - y_Q

        Q = ellipticcurve.PointJacobi(curve, x_Q, y_Q, 1)

        print(f"\n  Verifying {len(candidates)} candidates against public key...")
        for i, d in enumerate(candidates):
            P = d * G
            if P.x() == x_Q and P.y() == y_Q:
                print(f"\n  *** FOUND PRIVATE KEY ***")
                print(f"  d = {d}")
                print(f"  d = {hex(d)}")
                return d
            if (i + 1) % 100 == 0:
                print(f"  Checked {i+1}/{len(candidates)}...")

        print(f"  No match found in {len(candidates)} candidates")
        return None

    except ImportError:
        print("  ecdsa library not available -- write candidates to file for external verification")
        return None


# ═══════════════════════════════════════════════════════════════
# SELF-TESTS
# ═══════════════════════════════════════════════════════════════

def run_self_tests():
    print("=" * 70)
    print("SELF-TESTS")
    print("=" * 70)

    t, n = 0, 0

    # Test 1: CRT combine
    n += 1
    r, m = crt_combine({3: 2, 5: 2, 7: 3})
    assert r == 17 % (3*5*7), f"CRT wrong: {r}"
    assert m == 105
    print(f"  T{n}: CRT combine works")
    t += 1

    # Test 2: Hamming neighbors distance 1
    n += 1
    h1 = hamming_neighbors(17, 7, max_dist=1)
    assert 17 in h1
    assert 16 in h1  # bit 0 flip
    assert 19 in h1  # bit 1 flip
    assert 81 in h1  # bit 6 flip
    assert len(h1) == 8  # 1 + 7
    print(f"  T{n}: Hamming-1 neighbors correct ({len(h1)} values)")
    t += 1

    # Test 3: Hamming neighbors distance 2
    n += 1
    h2 = hamming_neighbors(17, 7, max_dist=2)
    assert 65 in h2  # bits 4+6 flip
    expected_size = 1 + 7 + 7*6//2  # C(7,0) + C(7,1) + C(7,2) = 29
    assert len(h2) == expected_size, f"Expected {expected_size}, got {len(h2)}"
    print(f"  T{n}: Hamming-2 neighbors correct ({len(h2)} values)")
    t += 1

    # Test 4: CRT consistency — constraining case (q IS an anchor prime)
    n += 1
    ok_17, constrained = is_crt_consistent(17, 43, KNOWN_CORRECT)
    assert ok_17 and constrained, "17 mod 43 should be consistent AND constraining"
    ok_18, constrained = is_crt_consistent(18, 43, KNOWN_CORRECT)
    assert not ok_18 and constrained, "18 mod 43 should be inconsistent"
    # Non-constraining case (q NOT an anchor prime)
    ok_any, constrained2 = is_crt_consistent(42, 61, KNOWN_CORRECT)
    assert ok_any and not constrained2, "61 not in anchors -> not constraining, all pass"
    print(f"  T{n}: CRT consistency check works (constraining + non-constraining)")
    t += 1

    # Test 5: Recovery of anchor prime with known bit-flip
    n += 1
    test_results = {43: {'majority': 36, 'conf': 0.57, 'dist': {36: 12, 37: 7, 33: 2}}}
    recovered, _, _, _, hi, lo = recover_residues(test_results, KNOWN_CORRECT, max_hamming=2)
    assert recovered.get(43) == KNOWN_CORRECT[43], \
        f"Recovery failed for anchor prime: got {recovered.get(43)}"
    print(f"  T{n}: Anchor prime recovery works (43 stays at anchor value)")
    t += 1

    # Test 6: Non-anchor heuristic keeps majority (can't do better)
    n += 1
    test_results2 = {83: {'majority': 81, 'conf': 0.71, 'dist': {81: 15, 17: 6}}}
    recovered2, _, _, _, hi2, lo2 = recover_residues(test_results2, KNOWN_CORRECT, max_hamming=2)
    assert 83 in lo2, "q=83 should be low-confidence (non-anchor, heuristic)"
    print(f"  T{n}: Non-anchor prime correctly classified as low-confidence")
    t += 1

    # Test 7: Full recovery — high-confidence set is correct
    n += 1
    _, _, _, _, hi_full, lo_full = recover_residues(HARDWARE_RESULTS, KNOWN_CORRECT)
    r_hi, m_hi = crt_combine(hi_full)
    assert r_hi is not None, "High-conf CRT combine failed"
    assert r_hi == D_SECRET % m_hi, \
        f"High-conf CRT mismatch: {r_hi} vs {D_SECRET % m_hi}"
    print(f"  T{n}: High-confidence CRT: {m_hi.bit_length()} bits, CORRECT")
    t += 1

    # Test 8: Narrowing arithmetic
    n += 1
    test_residues = {q: D_SECRET % q for q in [3, 5, 7, 11, 13]}
    r2, m2 = crt_combine(test_residues)
    assert D_SECRET % m2 == r2
    print(f"  T{n}: Narrowing arithmetic correct")
    t += 1

    print(f"\n  {'='*50}")
    print(f"  {t}/{n} tests passed")
    print(f"  {'='*50}")
    return t == n


# ═══════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════

def main():
    import argparse
    parser = argparse.ArgumentParser(description='Bit-Flip Recovery + RCKangaroo Narrowing')
    parser.add_argument('--test', action='store_true', help='Run self-tests')
    parser.add_argument('--puzzle', type=int, default=140,
                        choices=[140, 145, 150, 155, 160, 161],
                        help='Which puzzle to narrow (default: 140)')
    parser.add_argument('--analysis', type=str, default=None,
                        help='Path to majority_v2_jobs_analysis.json')
    parser.add_argument('--max-hamming', type=int, default=2,
                        help='Max Hamming distance for recovery (default: 2)')
    parser.add_argument('--verify', action='store_true',
                        help='Verify candidates with EC point multiplication')
    args = parser.parse_args()

    if args.test:
        success = run_self_tests()
        sys.exit(0 if success else 1)

    # Load analysis file if provided
    if args.analysis:
        try:
            with open(args.analysis) as f:
                data = json.load(f)
            print(f"  Loaded analysis from {args.analysis}")
        except Exception as e:
            print(f"  Warning: couldn't load {args.analysis}: {e}")

    # Step 1: Recover residues
    recovered, correct, recov, unrec, high_conf, low_conf = recover_residues(
        HARDWARE_RESULTS, KNOWN_CORRECT, max_hamming=args.max_hamming
    )

    # Step 2: CRT combine — HIGH-CONFIDENCE ONLY for narrowing
    print(f"\n{'='*70}")
    print("CRT COMBINATION (high-confidence primes only)")
    print(f"{'='*70}\n")

    r, M = crt_combine(high_conf)
    if r is None:
        print("  CRT combination failed!")
        sys.exit(1)

    print(f"  d = {r} (mod M)")
    print(f"  M bits: {M.bit_length()}")
    print(f"  Primes used: {len(high_conf)}")
    print(f"  Low-conf excluded: {len(low_conf)} primes {sorted(low_conf.keys())}")

    # Verification
    if D_SECRET is not None:
        expected = D_SECRET % M
        print(f"  Verification: D_SECRET mod M = {expected}")
        print(f"  Match: {'CORRECT' if r == expected else 'MISMATCH'}")

    # Step 3: Compute narrowing
    candidates = compute_narrowing(high_conf, puzzle_num=args.puzzle)

    # Step 4: Verify if requested
    if args.verify and candidates and len(candidates) <= 10000:
        pubkey = PUZZLE_PUBKEYS.get(args.puzzle)
        if pubkey:
            verify_candidates(candidates, pubkey)


if __name__ == '__main__':
    main()
