
// ============================================================
// Z-sig Type A computation — CUDA kernel snippet
// Insert into kangaroo_step() after computing new_point
// ============================================================

// Small primes for Legendre evaluation (first 256 odd primes)
// Stored in constant memory for fast broadcast
__constant__ uint32_t d_primes[256];  // loaded at kernel launch

// Z-sig fingerprint: 256 bits packed into 8 uint32_t
// bit i = 1 if Legendre(x^3+7, prime[i]) == +1, else 0
typedef struct {
    uint32_t bits[8];  // 256 bits
} zsig_t;

__device__ zsig_t compute_zsig(const uint64_t x_lo, const uint64_t x_hi,
                                const uint64_t x_2, const uint64_t x_3) {
    // x_P is 256-bit, stored as 4×64-bit limbs
    // Compute x_P^3 + 7 as a big integer, then reduce mod each small prime

    zsig_t sig;
    #pragma unroll 8
    for (int w = 0; w < 8; w++) sig.bits[w] = 0;

    for (int i = 0; i < 256; i++) {
        uint32_t q = d_primes[i];

        // Reduce x_P mod q (small prime, so result fits uint32_t)
        // x_P = x_3*2^192 + x_2*2^128 + x_hi*2^64 + x_lo
        uint64_t r = 0;
        r = (r * (uint64_t)((1ULL << 32) % q) + (x_3 >> 32)) % q;
        r = (r * (uint64_t)((1ULL << 32) % q) + (x_3 & 0xFFFFFFFF)) % q;
        r = (r * (uint64_t)((1ULL << 32) % q) + (x_2 >> 32)) % q;
        r = (r * (uint64_t)((1ULL << 32) % q) + (x_2 & 0xFFFFFFFF)) % q;
        r = (r * (uint64_t)((1ULL << 32) % q) + (x_hi >> 32)) % q;
        r = (r * (uint64_t)((1ULL << 32) % q) + (x_hi & 0xFFFFFFFF)) % q;
        r = (r * (uint64_t)((1ULL << 32) % q) + (x_lo >> 32)) % q;
        r = (r * (uint64_t)((1ULL << 32) % q) + (x_lo & 0xFFFFFFFF)) % q;

        // x_red = x_P mod q
        uint32_t x_red = (uint32_t)r;

        // rhs = x_red^3 + 7 (mod q)
        uint64_t x2 = ((uint64_t)x_red * x_red) % q;
        uint64_t x3 = (x2 * x_red) % q;
        uint32_t rhs = (uint32_t)((x3 + 7) % q);

        if (rhs == 0) continue;  // Legendre = 0, leave bit as 0

        // Euler criterion: rhs^((q-1)/2) mod q
        uint32_t exp = (q - 1) / 2;
        uint32_t result = 1;
        uint32_t base = rhs;
        while (exp > 0) {
            if (exp & 1) result = (uint32_t)(((uint64_t)result * base) % q);
            base = (uint32_t)(((uint64_t)base * base) % q);
            exp >>= 1;
        }

        // result == 1 → QR → set bit
        if (result == 1) {
            sig.bits[i / 32] |= (1U << (i % 32));
        }
        // result == q-1 → NQR → bit stays 0
    }

    return sig;
}

// Near-miss detection: compare z-sig of current walk point
// against target z-sig (precomputed from Q)
__device__ bool check_near_miss(const zsig_t* current, const zsig_t* target,
                                 int hamming_threshold) {
    int hamming = 0;
    #pragma unroll 8
    for (int w = 0; w < 8; w++) {
        hamming += __popc(current->bits[w] ^ target->bits[w]);
    }
    return hamming <= hamming_threshold;
}

// In kangaroo_step():
//   zsig_t current_sig = compute_zsig(new_x[0], new_x[1], new_x[2], new_x[3]);
//   if (check_near_miss(&current_sig, &target_sig, HAMMING_THRESHOLD)) {
//       // Near-miss detected — report to host for local scan
//       report_near_miss(walk_id, step_count, new_x);
//   }

