#!/usr/bin/env python3
"""
IBM Quantum RU budget calculator for P140 IPE
==============================================
How many IPE steps can 168.90 RUs buy on ibm_kingston?
And how many bits do we actually NEED from quantum?

Author: sigkill
"""
import math

# ============================================================
# Kangaroo feasibility at different remaining bit counts
# ============================================================
print("=" * 65)
print("KANGAROO FEASIBILITY vs REMAINING UNKNOWN BITS")
print("=" * 65)
print()
print(f"  GPU fleet rate: ~2^40 ops/sec (~1 trillion EC ops/sec)")
print(f"  Kangaroo complexity: O(√N) = 2^(remaining/2) operations")
print()
print(f"  {'Remaining':>10s}  {'Kangaroo ops':>14s}  {'Time @ 2^40/s':>16s}  {'Quantum bits needed':>20s}")
print(f"  {'─'*10}  {'─'*14}  {'─'*16}  {'─'*20}")

gpu_rate = 2**40  # ops/sec

for remaining in [139, 130, 120, 110, 105, 100, 95, 90, 85, 80, 70, 60, 50, 40]:
    kangaroo_ops = 2 ** (remaining / 2)
    seconds = kangaroo_ops / gpu_rate
    quantum_bits = 139 - remaining

    if seconds < 0.001:
        time_str = f"{seconds*1e6:.1f} µs"
    elif seconds < 1:
        time_str = f"{seconds*1000:.1f} ms"
    elif seconds < 60:
        time_str = f"{seconds:.1f} sec"
    elif seconds < 3600:
        time_str = f"{seconds/60:.1f} min"
    elif seconds < 86400:
        time_str = f"{seconds/3600:.1f} hrs"
    elif seconds < 86400 * 365:
        time_str = f"{seconds/86400:.1f} days"
    else:
        time_str = f"{seconds/86400/365:.1f} years"

    marker = ""
    if remaining == 139:
        marker = "  ← no quantum (current)"
    elif remaining == 100:
        marker = "  ← ~17 min, very comfortable"
    elif remaining == 80:
        marker = "  ← 1 second, trivial"

    print(f"  {remaining:>10d}  {'2^%.1f' % (remaining/2):>14s}  {time_str:>16s}  {quantum_bits:>20d}{marker}")

# ============================================================
# IBM RU budget
# ============================================================
print()
print("=" * 65)
print("IBM QUANTUM RU BUDGET — 168.90 RUs on ibm_kingston")
print("=" * 65)

# From our dry run:
# 20 steps × 11 reps = 220 circuits
# Each circuit: 142 qubits, ~70 CX gates, 4096 shots
# QPU time: ~4.4 seconds total (0.02s per circuit)

# IBM Quantum RU pricing (Heron processors, free/open plan):
# Sampler primitive: RU cost = max(seconds, 10) × num_circuits / 60
# For short circuits (<10s), minimum billing = 10s
# Actual formula varies; let's estimate from known data points

# Conservative estimate: 1 RU ≈ 1-10 seconds of QPU time on free tier
# Our circuits are very short (~0.02s each), so minimum billing applies
# Each circuit is billed as minimum 10s → 220 circuits × 10s = 2200s billed
# At 1 RU per 60s: 2200/60 ≈ 36.7 RUs for 20 steps

# More precise estimate from IBM's pricing:
# For Sampler: cost = max(quantum_seconds, 10) * num_circuits / 60
# Single circuit, 4096 shots, ~0.02s QPU → billed as 10s
# Per step: 11 circuits → 11 × 10/60 = 1.83 RUs

ru_per_step_conservative = 1.83  # conservative estimate
ru_per_step_optimistic = 0.37    # if batch billing reduces minimum

available_ru = 168.90

print(f"\n  Available RUs: {available_ru}")
print(f"\n  Per IPE step (11 reps × 4096 shots):")
print(f"    Conservative (min-billing per circuit): ~{ru_per_step_conservative:.2f} RUs/step")
print(f"    Optimistic (batch billing):             ~{ru_per_step_optimistic:.2f} RUs/step")
print()

for label, ru_per_step in [("Conservative", ru_per_step_conservative),
                            ("Optimistic", ru_per_step_optimistic)]:
    max_steps = int(available_ru / ru_per_step)

    # With majority voting (11 reps), per-step fidelity ~82%
    # So ~82% of steps give correct bits
    good_bits = int(max_steps * 0.82)
    remaining = 139 - good_bits
    kangaroo_ops = 2 ** (remaining / 2)
    seconds = kangaroo_ops / gpu_rate

    if seconds < 1:
        time_str = f"{seconds*1000:.1f} ms"
    elif seconds < 60:
        time_str = f"{seconds:.1f} sec"
    elif seconds < 3600:
        time_str = f"{seconds/60:.1f} min"
    elif seconds < 86400:
        time_str = f"{seconds/3600:.1f} hrs"
    else:
        time_str = f"{seconds/86400:.1f} days"

    print(f"  {label}:")
    print(f"    Max IPE steps:    {max_steps}")
    print(f"    Good phase bits:  ~{good_bits} (at 82% fidelity)")
    print(f"    Remaining:        {remaining} bits")
    print(f"    Kangaroo ops:     2^{remaining/2:.1f}")
    print(f"    Kangaroo time:    {time_str}")
    print()

# ============================================================
# What we actually need
# ============================================================
print("=" * 65)
print("WHAT WE ACTUALLY NEED")
print("=" * 65)

targets = [
    (100, "~17 min kangaroo — comfortable"),
    (90, "~1 min kangaroo — easy"),
    (80, "~1 sec kangaroo — trivial"),
]

print(f"\n  To leave N remaining bits, we need (139 - N) good quantum bits.")
print(f"  At 82% fidelity, that means (139 - N) / 0.82 IPE steps.")
print()
print(f"  {'Target remaining':>18s}  {'Good bits needed':>16s}  {'IPE steps':>10s}  "
      f"{'RUs (conservative)':>19s}  {'Kangaroo time':>14s}")
print(f"  {'─'*18}  {'─'*16}  {'─'*10}  {'─'*19}  {'─'*14}")

for remaining, note in targets:
    good_bits = 139 - remaining
    steps = math.ceil(good_bits / 0.82)
    rus = steps * ru_per_step_conservative
    kang_sec = 2**(remaining/2) / gpu_rate
    if kang_sec < 1:
        kt = f"{kang_sec*1000:.1f} ms"
    elif kang_sec < 60:
        kt = f"{kang_sec:.1f} sec"
    else:
        kt = f"{kang_sec/60:.1f} min"

    fits = "✅" if rus <= available_ru else "❌"
    print(f"  {remaining:>10d} bits     {good_bits:>10d}         {steps:>10d}  "
          f"{rus:>14.1f} RUs {fits}  {kt:>14s}")

print(f"\n  Budget: {available_ru} RUs")
print(f"\n  VERDICT: Even conservatively, 168.90 RUs is MORE than enough")
print(f"  to get P140 into trivial kangaroo range.")

# ============================================================
# Wall clock estimate
# ============================================================
print(f"\n" + "=" * 65)
print("WALL CLOCK ESTIMATE")
print("=" * 65)

# From dry run: each step takes ~20 min wall clock (mostly queue wait)
# 20 steps × 20 min = ~6.7 hours
# But queue times vary wildly

for target_remaining, note in targets:
    steps_needed = math.ceil((139 - target_remaining) / 0.82)
    wall_hours = steps_needed * 20 / 60  # 20 min per step
    print(f"  {target_remaining} bits remaining → {steps_needed} steps → "
          f"~{wall_hours:.1f} hours wall clock ({note})")
