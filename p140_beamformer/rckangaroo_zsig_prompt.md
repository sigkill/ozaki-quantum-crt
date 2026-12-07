# Claude Code Prompt: Integrate Z-Sig Catch-Radius into RCKangaroo

## Context

RCKangaroo is a CUDA-based Pollard kangaroo solver for the secp256k1 ECDLP
(Bitcoin Puzzle #140). The code is at: https://github.com/RetiredCoder/RCKangaroo

We have a "Type A z-signature" technique that detects near-miss walks
(walks passing within a catch radius of each other) using Legendre-symbol
fingerprints. This gives a birthday-corrected ~15× net speedup over
standard distinguished-point kangaroo.

## What needs to change

### 1. Add z-sig computation to the kangaroo step kernel

In the main kangaroo step kernel (where each thread does one EC addition
per step), add a z-sig computation after each step:

```cuda
// After computing the new walk point P = (x, y):
// Compute z-sig: for each of 256 small odd primes q_i,
//   zsig_bit[i] = legendre(x^3 + 7, q_i)
// Pack into 8 uint32 words (256 bits total)
```

The z-sig is cheap: no EC operations, just modular cubing + Legendre
symbol mod small primes (3, 5, 7, 11, ..., 1619). Each Legendre symbol
is computed via Euler's criterion: `a^((q-1)/2) mod q`. For primes < 2^16,
this is a few multiplications.

**Overhead estimate:** ~50% of one EC addition cost. Net: 1.5× slowdown
per step, but the catch-radius gives √(2×256) ≈ 22.6× speedup in
collision probability, for ~15× net improvement.

A reference CUDA kernel snippet is in `zsig_cuda_kernel.cu` in this
directory.

### 2. Add near-miss detection to the DP (distinguished point) check

Currently, RCKangaroo stores distinguished points (DPs) in a hash table
and checks for exact collisions. We need to add a SECOND check: compare
z-sigs of stored DPs via Hamming distance.

```
When a new DP is found:
  1. Compute its z-sig (256-bit fingerprint)
  2. Check EXACT collision in DP table (existing logic)
  3. ALSO check z-sig NEAR-MISS: for each stored DP,
     if hamming_distance(new_zsig, stored_zsig) <= THRESHOLD:
       → these walks passed within the catch radius
       → recover d from the two walk positions + their offsets
```

**Hamming threshold:** 38 (out of 256 bits). This corresponds to walks
within ±W of each other, where W = 256 (the z-sig plateau width).

**Data structure:** Each DP entry needs 32 extra bytes for the packed
z-sig (8 × uint32). The near-miss check is O(stored_DPs) per new DP,
but can be accelerated with locality-sensitive hashing (LSH) on the
z-sig bits.

### 3. Recovery from near-miss

When a near-miss is detected between tame walk at position `t` and wild
walk at position `w`, we know `|t - w| ≤ W` (approximately). The secret
key is `d = t - w + base_offset` (where base_offset is the known offset
between tame and wild starting points).

Since `W = 256`, we need a small exhaustive search over `[-W, +W]` offsets
to find the exact d. This is 512 EC multiplications — negligible.

### 4. DP spacing optimization

The optimal DP spacing with z-sig is `S ≥ 2W = 512`. Any larger spacing
gives the same catch-radius speedup (√(2W) ≈ 22.6×), and larger S means
fewer DPs stored (less memory).

**Recommended DP spacing:** S = 1024 (2^10). This balances memory and
catch probability.

### 5. Configuration

A `zsig_config.json` file in this directory has the full configuration:
- 256 small odd primes (3..1619)
- Plateau width W = 256
- Catch window = 512
- Hamming threshold = 38
- Packed target z-sig for P140

## Files in this directory

- `catch_radius.py` — Full Python implementation with 10/10 tests.
  Reference implementation of all algorithms.
- `zsig_cuda_kernel.cu` — CUDA kernel snippet (89 lines). Drop-in
  device functions for z-sig computation and near-miss checking.
- `zsig_config.json` — Configuration file with primes and thresholds.
- `legendre_oracle_note.py` — Technical reference for the Legendre
  oracle (Type B z-sig). Background theory, not needed for integration.

## Key constraints

1. **No IBM tokens or personal info.** The repo is public under username
   "sigkill". No real names, emails, addresses, or API keys.

2. **Minimal performance impact.** The z-sig computation must be < 1
   EC addition in cost. If it's too expensive, reduce to 128 primes
   (W=128, speedup ~12× net).

3. **Memory budget.** Each DP gets 32 extra bytes. At 10M DPs, that's
   320MB — well within GPU memory. Use LRU eviction if needed.

4. **Don't break existing DP logic.** The z-sig check is ADDITIONAL to
   the existing exact-collision check. Both should run.

## Expected outcome

A modified RCKangaroo that:
- Computes z-sig fingerprints during each kangaroo step
- Detects near-miss walks via Hamming distance on z-sigs
- Recovers d from near-misses with small exhaustive search
- Achieves ~15× net speedup on P140 search time
- Current estimate: ~70 years → ~4.7 years at 2^39.5 ops/sec

## Test plan

1. Run on a small puzzle (P50 or P60) to verify correctness
2. Benchmark z-sig overhead vs baseline (should be < 1.5× per step)
3. Verify near-miss detection catches collisions within ±W
4. Measure actual speedup vs theoretical 15×
