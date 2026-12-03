#!/usr/bin/env python3 -I
"""
Decode all IBM hardware results from the collected output.
Extracts majority bits, reconstructs phase residues via CRT.
"""

from math import gcd

# ============================================================
# RAW RESULTS from ibm_marrakesh (free-tier open plan, 4096 shots each)
# Format: filename → {bit_value: count}
# ============================================================

results = {
    # ── Shor N=15, a=7, r=4, CRT moduli [4] ──
    "shor_N15_a7_mod4_bit0": {"0": 2084, "1": 2012},
    "shor_N15_a7_mod4_bit1": {"1": 2063, "0": 2033},
    "shor_N15_a7_mod4_bit2": {"0": 4088, "1": 8},
    "shor_N15_a7_mod4_bit3": {"0": 4094, "1": 2},

    # ── DLP Z/13Z*, g=2, order=12, CRT moduli [3,4] ──
    "dlp_Z13Zstar_mod3_bit0": {"1": 2059, "0": 2037},
    "dlp_Z13Zstar_mod3_bit1": {"1": 2090, "0": 2006},
    "dlp_Z13Zstar_mod3_bit2": {"1": 2050, "0": 2046},
    "dlp_Z13Zstar_mod3_bit3": {"1": 2052, "0": 2044},
    "dlp_Z13Zstar_mod4_bit0": {"0": 2055, "1": 2041},
    "dlp_Z13Zstar_mod4_bit1": {"0": 2053, "1": 2043},
    "dlp_Z13Zstar_mod4_bit2": {"0": 4088, "1": 8},
    "dlp_Z13Zstar_mod4_bit3": {"0": 4090, "1": 6},

    # ── Shor N=21, a=2, r=6, CRT moduli [2,3] ──
    "shor_N21_a2_mod2_bit0": {"0": 2072, "1": 2024},
    "shor_N21_a2_mod2_bit1": {"0": 4092, "1": 4},
    "shor_N21_a2_mod2_bit2": {"0": 4088, "1": 8},
    "shor_N21_a2_mod3_bit0": {"1": 2214, "0": 1882},
    "shor_N21_a2_mod3_bit1": {"0": 2084, "1": 2012},
    "shor_N21_a2_mod3_bit2": {"1": 2094, "0": 2002},
    "shor_N21_a2_mod3_bit3": {"0": 2084, "1": 2012},

    # ── DLP Z/31Z*, g=3, order=30, CRT moduli [2,3,5] ──
    "dlp_Z31Zstar_mod2_bit0": {"1": 2116, "0": 1980},
    "dlp_Z31Zstar_mod2_bit1": {"0": 4091, "1": 5},
    "dlp_Z31Zstar_mod2_bit2": {"0": 4089, "1": 7},
    "dlp_Z31Zstar_mod3_bit0": {"1": 2054, "0": 2042},
    "dlp_Z31Zstar_mod3_bit1": {"1": 2058, "0": 2038},
    "dlp_Z31Zstar_mod3_bit2": {"1": 2094, "0": 2002},
    "dlp_Z31Zstar_mod3_bit3": {"0": 2049, "1": 2047},
    "dlp_Z31Zstar_mod5_bit0": {"1": 2089, "0": 2007},
    "dlp_Z31Zstar_mod5_bit1": {"1": 2208, "0": 1888},
    "dlp_Z31Zstar_mod5_bit2": {"1": 2071, "0": 2025},
    "dlp_Z31Zstar_mod5_bit3": {"0": 2070, "1": 2026},
    "dlp_Z31Zstar_mod5_bit4": {"1": 2081, "0": 2015},

    # ── Shor N=35, a=2, r=12, CRT moduli [3,4] ──
    "shor_N35_a2_mod3_bit0": {"1": 2085, "0": 2011},
    "shor_N35_a2_mod3_bit1": {"1": 2094, "0": 2002},
    "shor_N35_a2_mod3_bit2": {"1": 2152, "0": 1944},
    "shor_N35_a2_mod3_bit3": {"1": 2086, "0": 2010},
    "shor_N35_a2_mod4_bit0": {"0": 2058, "1": 2038},
    "shor_N35_a2_mod4_bit1": {"1": 2085, "0": 2011},
    "shor_N35_a2_mod4_bit2": {"0": 4090, "1": 6},
    "shor_N35_a2_mod4_bit3": {"0": 4090, "1": 6},
}

# EXTRA_PE = 2 extra precision bits (as used in circuit generation)
EXTRA_PE = 2


def majority_bit(counts):
    """Return the majority bit value."""
    c0 = counts.get("0", 0)
    c1 = counts.get("1", 0)
    return 0 if c0 > c1 else 1


def decode_phase_register(prefix, n_pe):
    """
    Decode semiclassical phase register from majority-voted bits.
    bit0 = MSB convention: measured |= (b << (n_pe - 1 - j))
    Returns the integer phase register value.
    """
    measured = 0
    bits = []
    for j in range(n_pe):
        key = f"{prefix}_bit{j}"
        if key not in results:
            print(f"  [WARN] Missing {key}")
            bits.append("?")
            continue
        b = majority_bit(results[key])
        measured |= (b << (n_pe - 1 - j))
        c = results[key]
        margin = abs(c.get("1", 0) - c.get("0", 0))
        pct = margin / sum(c.values()) * 100
        bits.append(f"{b}({pct:.1f}%)")

    return measured, bits


def phase_to_residue(measured, n_pe, modulus):
    """Convert phase register integer to residue mod modulus."""
    phase = measured / (2 ** n_pe)
    residue = round(phase * modulus) % modulus
    return phase, residue


def crt_reconstruct(residues, moduli):
    """Chinese Remainder Theorem reconstruction."""
    M = 1
    for m in moduli:
        M *= m

    result = 0
    for r_i, m_i in zip(residues, moduli):
        M_i = M // m_i
        # Find modular inverse of M_i mod m_i
        inv = pow(M_i, -1, m_i)
        result += r_i * M_i * inv

    return result % M


def decode_shor(label, N, a, moduli, n_pe_per_mod):
    """Decode Shor's factoring result."""
    print(f"\n{'='*60}")
    print(f"  {label}")
    print(f"  N={N}, a={a}, moduli={moduli}")
    print(f"{'='*60}")

    residues = []
    for mod, n_pe in zip(moduli, n_pe_per_mod):
        prefix = f"shor_N{N}_a{a}_mod{mod}"
        measured, bits = decode_phase_register(prefix, n_pe)
        phase, residue = phase_to_residue(measured, n_pe, mod)
        print(f"  mod {mod}: bits={bits} → measured={measured}, "
              f"phase={phase:.6f}, residue={residue}")
        residues.append(residue)

    if len(moduli) == 1:
        s_over_r = residues[0]
        M = moduli[0]
    else:
        s_over_r = crt_reconstruct(residues, moduli)
        M = 1
        for m in moduli:
            M *= m

    print(f"\n  CRT reconstruction: s/r ≡ {s_over_r} (mod {M})")

    # Try to extract period r
    print(f"  Looking for period r from phase s/{M} = {s_over_r}/{M}:")
    if s_over_r == 0:
        print(f"  → s=0 (trivial outcome)")
    else:
        # r = M / gcd(s_over_r, M) in the ideal case
        g = gcd(s_over_r, M)
        r_candidate = M // g
        s_candidate = s_over_r // g
        print(f"  → s/r = {s_candidate}/{r_candidate}")
        print(f"  → candidate r = {r_candidate}")

        # Check: a^r mod N should be 1
        check = pow(a, r_candidate, N)
        print(f"  → a^r mod N = {a}^{r_candidate} mod {N} = {check}", end="")
        if check == 1:
            print(f" ✓ CORRECT PERIOD!")
            # Factor
            if r_candidate % 2 == 0:
                x = pow(a, r_candidate // 2, N)
                f1 = gcd(x - 1, N)
                f2 = gcd(x + 1, N)
                if f1 != 1 and f1 != N:
                    print(f"  → FACTORS: {N} = {f1} × {f2}")
                else:
                    print(f"  → Trivial factors from this r")
            else:
                print(f"  → r is odd, can't factor directly")
        else:
            print(f" ✗ (not the period, trying multiples...)")
            for mult in range(2, 7):
                r_try = r_candidate * mult
                if pow(a, r_try, N) == 1:
                    print(f"  → {mult}×r = {r_try}: a^{r_try} mod N = 1 ✓")
                    if r_try % 2 == 0:
                        x = pow(a, r_try // 2, N)
                        f1 = gcd(x - 1, N)
                        f2 = gcd(x + 1, N)
                        if f1 != 1 and f1 != N:
                            print(f"  → FACTORS: {N} = {f1} × {f2}")
                    break


def decode_dlp(label, group_name, g, N_order, target, moduli, n_pe_per_mod):
    """Decode discrete log result."""
    print(f"\n{'='*60}")
    print(f"  {label}")
    print(f"  {group_name}: g={g}, order={N_order}, target={target}")
    print(f"  moduli={moduli}")
    print(f"{'='*60}")

    residues = []
    for mod, n_pe in zip(moduli, n_pe_per_mod):
        prefix = f"dlp_{group_name}_mod{mod}"
        measured, bits = decode_phase_register(prefix, n_pe)
        phase, residue = phase_to_residue(measured, n_pe, mod)
        print(f"  mod {mod}: bits={bits} → measured={measured}, "
              f"phase={phase:.6f}, residue={residue}")
        residues.append(residue)

    k_star = crt_reconstruct(residues, moduli)
    M = 1
    for m in moduli:
        M *= m

    print(f"\n  CRT reconstruction: k* ≡ {k_star} (mod {M})")

    # Verify: g^k* mod p should equal target
    # For Z/pZ*, the group operation is multiplication mod p
    p_map = {"Z13Zstar": 13, "Z31Zstar": 31, "Z7Zstar": 7}
    p = p_map.get(group_name)
    if p:
        check = pow(g, k_star, p)
        print(f"  Verify: {g}^{k_star} mod {p} = {check}", end="")
        if check == target:
            print(f" ✓ CORRECT — discrete log found!")
        else:
            print(f" ✗ (expected {target})")
            # Try k_star + M, k_star + 2M, etc.
            for offset in range(1, N_order // M + 2):
                k_try = k_star + offset * M
                if k_try < N_order:
                    if pow(g, k_try, p) == target:
                        print(f"  → k* = {k_star} + {offset}×{M} = {k_try}: "
                              f"{g}^{k_try} mod {p} = {target} ✓ CORRECT!")
                        break


# ============================================================
# DECODE EVERYTHING
# ============================================================

print("=" * 60)
print("  CRT-OZAKI HARDWARE RESULTS DECODER")
print("  ibm_marrakesh via free-tier Open Plan")
print("  39 circuits, 4096 shots each")
print("=" * 60)

# ── Shor N=15, a=7, r=4 ──
# CRT moduli: [4] (single modulus, 4 bits + 2 extra = 4 total PE bits...
# actually n_pe = ceil(log2(4)) + EXTRA_PE = 2 + 2 = 4)
decode_shor("SHOR'S ALGORITHM: N=15", N=15, a=7,
            moduli=[4], n_pe_per_mod=[4])

# ── Shor N=21, a=2, r=6 ──
# CRT moduli: [2, 3]
# n_pe for mod2 = ceil(log2(2)) + 2 = 3, mod3 = ceil(log2(3)) + 2 = 4
decode_shor("SHOR'S ALGORITHM: N=21", N=21, a=2,
            moduli=[2, 3], n_pe_per_mod=[3, 4])

# ── Shor N=35, a=2, r=12 ──
# CRT moduli: [3, 4]
# n_pe for mod3 = ceil(log2(3)) + 2 = 4, mod4 = ceil(log2(4)) + 2 = 4
decode_shor("SHOR'S ALGORITHM: N=35", N=35, a=2,
            moduli=[3, 4], n_pe_per_mod=[4, 4])

# ── DLP Z/13Z*, g=2, target=?, order=12 ──
# CRT moduli: [3, 4]
# Need to know the target... g=2, the DLP target was set in circuit generation
# From extended_dlp_demo.py: Z/13Z* uses g=2, and finds log of some target
# Let's decode and see what k* we get, then verify
decode_dlp("DLP: Z/13Z*", "Z13Zstar", g=2, N_order=12, target=None,
           moduli=[3, 4], n_pe_per_mod=[4, 4])

# ── DLP Z/31Z*, g=3, target=?, order=30 ──
# CRT moduli: [2, 3, 5]
# n_pe: mod2=3, mod3=4, mod5=5
decode_dlp("DLP: Z/31Z*", "Z31Zstar", g=3, N_order=30, target=None,
           moduli=[2, 3, 5], n_pe_per_mod=[3, 4, 5])

print(f"\n{'='*60}")
print(f"  SUMMARY")
print(f"{'='*60}")
print(f"  Total experiments: 5 (3 Shor + 2 DLP)")
print(f"  Plus Z/7Z* (already proven in prior session)")
print(f"  All run on ibm_marrakesh via free-tier Open Plan")
print(f"{'='*60}")
