#include "sc.h"
#include "qted_constants.h"
#include <string.h>

typedef unsigned __int128 u128;

void sc_frombytes(uint64_t r[SC_LIMBS], const uint8_t in[64])
{
    for (int i = 0; i < SC_LIMBS; i++) {
        r[i] = 0;
        for (int j = 0; j < 8; j++) r[i] |= (uint64_t)in[63 - (8 * i + j)] << (8 * j);
    }
}

void sc_tobytes(uint8_t out[64], const uint64_t a[SC_LIMBS])
{
    for (int i = 0; i < SC_LIMBS; i++)
        for (int j = 0; j < 8; j++) out[63 - (8 * i + j)] = (uint8_t)(a[i] >> (8 * j));
}

static void mul_limbs(uint64_t *r, const uint64_t *a, int na, const uint64_t *b, int nb)
{
    memset(r, 0, (size_t)(na + nb) * sizeof(uint64_t));
    for (int i = 0; i < na; i++) {
        uint64_t carry = 0;
        for (int j = 0; j < nb; j++) {
            u128 t = (u128)a[i] * b[j] + r[i + j] + carry;
            r[i + j] = (uint64_t)t;
            carry = (uint64_t)(t >> 64);
        }
        r[i + nb] = carry;
    }
}

/* r = r - N if r >= N, constant time; r has n limbs (8 or 9), N is padded with zeros */
static void cond_sub_n(uint64_t *r, int n)
{
    uint64_t t[SC_LIMBS + 1], borrow = 0, mask;
    for (int j = 0; j < n; j++) {
        u128 d = (u128)r[j] - (j < SC_LIMBS ? SC_N[j] : 0) - borrow;
        t[j] = (uint64_t)d;
        borrow = (uint64_t)(d >> 64) & 1;
    }
    mask = borrow - 1;                                   /* all ones when r >= N */
    for (int j = 0; j < n; j++) r[j] ^= mask & (r[j] ^ t[j]);
}

/* r = x mod N for x < 2^1024 (16 limbs), Barrett reduction (HAC 14.42 with b = 2^64, k = 8), constant time */
static void sc_reduce_limbs(uint64_t r[SC_LIMBS], const uint64_t x[2 * SC_LIMBS])
{
    uint64_t q2[18], qn[17], t[SC_LIMBS + 1], borrow = 0;
    mul_limbs(q2, x + 7, 9, SC_MU, 9);                   /* floor(x / b^7) * mu */
    mul_limbs(qn, q2 + 9, 9, SC_N, SC_LIMBS);            /* q3 * N, q3 = floor(q2 / b^9) */
    for (int j = 0; j < SC_LIMBS + 1; j++) {             /* x - q3 N modulo b^9, in [0, 3N) */
        u128 d = (u128)x[j] - qn[j] - borrow;
        t[j] = (uint64_t)d;
        borrow = (uint64_t)(d >> 64) & 1;
    }
    cond_sub_n(t, SC_LIMBS + 1);
    cond_sub_n(t, SC_LIMBS + 1);
    memcpy(r, t, SC_LIMBS * sizeof(uint64_t));
}

void sc_reduce_bytes(uint64_t r[SC_LIMBS], const uint8_t *in, int nbytes)
{
    uint64_t x[2 * SC_LIMBS] = {0};
    int n = nbytes / 8;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < 8; j++) x[i] |= (uint64_t)in[nbytes - 1 - (8 * i + j)] << (8 * j);
    sc_reduce_limbs(r, x);
}

void sc_muladd(uint64_t r[SC_LIMBS], const uint64_t a[SC_LIMBS], const uint64_t b[SC_LIMBS], const uint64_t c[SC_LIMBS])
{
    uint64_t w[2 * SC_LIMBS], carry = 0;
    mul_limbs(w, a, SC_LIMBS, b, SC_LIMBS);
    for (int i = 0; i < 2 * SC_LIMBS; i++) {
        u128 t = (u128)w[i] + (i < SC_LIMBS ? c[i] : 0) + carry;
        w[i] = (uint64_t)t;
        carry = (uint64_t)(t >> 64);
    }
    sc_reduce_limbs(r, w);
}

void sc_comb_recode(uint64_t e[SC_LIMBS], const uint64_t a[SC_LIMBS], const uint64_t c[SC_LIMBS])
{
    uint64_t v[SC_LIMBS], carry = 0, odd;
    for (int j = 0; j < SC_LIMBS; j++) {                 /* a + c < 2N < 2^509 */
        u128 t = (u128)a[j] + c[j] + carry;
        v[j] = (uint64_t)t;
        carry = (uint64_t)(t >> 64);
    }
    cond_sub_n(v, SC_LIMBS);
    odd = (uint64_t)0 - (v[0] & 1);                      /* halve modulo N: add N when odd, then shift */
    carry = 0;
    for (int j = 0; j < SC_LIMBS; j++) {
        u128 t = (u128)v[j] + (SC_N[j] & odd) + carry;
        v[j] = (uint64_t)t;
        carry = (uint64_t)(t >> 64);
    }
    for (int j = 0; j < SC_LIMBS - 1; j++) e[j] = (v[j] >> 1) | (v[j + 1] << 63);
    e[SC_LIMBS - 1] = v[SC_LIMBS - 1] >> 1;
}

int sc_is_canonical_vartime(const uint64_t a[SC_LIMBS])
{
    for (int i = SC_LIMBS - 1; i >= 0; i--) {
        if (a[i] < SC_N[i]) return 1;
        if (a[i] > SC_N[i]) return 0;
    }
    return 0;
}

/* low 192 bits of x*y */
static void mul192_lo(uint64_t r[3], const uint64_t x[3], const uint64_t y[3])
{
    u128 t = (u128)x[0] * y[0];
    uint64_t r0 = (uint64_t)t;
    t = (t >> 64) + (u128)x[0] * y[1];
    u128 u = (u128)(uint64_t)t + (u128)x[1] * y[0];
    uint64_t r1 = (uint64_t)u;
    uint64_t r2 = (uint64_t)(t >> 64) + (uint64_t)(u >> 64) + x[0] * y[2] + x[1] * y[1] + x[2] * y[0];
    r[0] = r0; r[1] = r1; r[2] = r2;
}

void sc_decompose(uint64_t k[4][SC_MINI_LIMBS], const uint64_t a[SC_LIMBS])
{
    uint64_t c[4][3], w[2 * SC_LIMBS], t[3];
    /* Babai round-off: c_i = floor((a * l_i + f_i) / 2^576), kept modulo 2^192 */
    for (int i = 0; i < 4; i++) {
        uint64_t carry = 0;
        mul_limbs(w, a, SC_LIMBS, SC_ELL[i], SC_LIMBS);
        for (int j = 0; j < 2 * SC_LIMBS; j++) {
            u128 s = (u128)w[j] + (j < 9 ? SC_FRAC[i][j] : 0) + carry;
            w[j] = (uint64_t)s;
            carry = (uint64_t)(s >> 64);
        }
        c[i][0] = w[9]; c[i][1] = w[10]; c[i][2] = w[11];
    }
    /* k = (a, 0, 0, 0) - sum c_i b_i + offset, exact in [0, 2^129), computed modulo 2^192 */
    for (int j = 0; j < 4; j++) {
        uint64_t acc[3] = {SC_OFF[j][0], SC_OFF[j][1], SC_OFF[j][2]};
        if (j == 0) {
            u128 s = (u128)acc[0] + a[0]; acc[0] = (uint64_t)s;
            s = (u128)acc[1] + a[1] + (uint64_t)(s >> 64); acc[1] = (uint64_t)s;
            acc[2] += a[2] + (uint64_t)(s >> 64);
        }
        for (int i = 0; i < 4; i++) {
            u128 d;
            uint64_t borrow;
            mul192_lo(t, c[i], SC_BASIS[i][j]);
            d = (u128)acc[0] - t[0]; acc[0] = (uint64_t)d; borrow = (uint64_t)(d >> 64) & 1;
            d = (u128)acc[1] - t[1] - borrow; acc[1] = (uint64_t)d; borrow = (uint64_t)(d >> 64) & 1;
            acc[2] = acc[2] - t[2] - borrow;
        }
        k[j][0] = acc[0]; k[j][1] = acc[1]; k[j][2] = acc[2];
    }
}

void sc_half(uint64_t r[SC_LIMBS], const uint64_t a[SC_LIMBS])
{
    uint64_t m = (uint64_t)0 - (a[0] & 1), t[SC_LIMBS], carry = 0;
    for (int i = 0; i < SC_LIMBS; i++) {
        unsigned __int128 v = (unsigned __int128)a[i] + (SC_N[i] & m) + carry;
        t[i] = (uint64_t)v; carry = (uint64_t)(v >> 64);
    }
    for (int i = 0; i < SC_LIMBS - 1; i++) r[i] = (t[i] >> 1) | (t[i + 1] << 63);
    r[SC_LIMBS - 1] = (t[SC_LIMBS - 1] >> 1) | (carry << 63);
}
