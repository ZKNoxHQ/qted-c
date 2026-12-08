# QtEd in C: signer and verifier

C implementation of a Schnorr signature on QtEd, the four-dimensional GLV curve of O. Bernard,
R. Dubois and S. Masson, "Efficient four-dimensional GLV curve with high security" (IACR ePrint
2018/305). The group has a prime order of 508 bits, which gives 254 bits of security against classical
attacks, and two endomorphisms split every scalar into four scalars of 129 bits.

Keys and signatures are defined on the twisted Edwards model E of the paper, with a = sqrt 2. The scalar
multiplications run on a 2-isogenous curve E' with a = -1, where an addition costs one F_p2
multiplication less, and their result is mapped back to E.

The repository contains:

- `src/`: the library (field, group, scalars, Keccak, signature scheme).
- `test/`: known-answer and algebraic tests, constant-time check with valgrind.
- `tools/`: a command-line front end.
- `p521/`: NIST P-521 written with the same techniques, used as the baseline of the benchmark.
- `bench/`: the benchmark against P-521, wolfSSL and libsecp256k1.

The Python reference that derives the constants and the Solidity verifiers of the same signatures are in
the main QtEd repository.

## Curve

| | |
|---|---|
| field | F_p2 = F_p[s]/(s^2 - 2), p = 2^255 - 19 |
| Weierstrass (paper) | y^2 = x^3 + (-30 + 140/11 s) x + (56 - 560/11 s) |
| E, twisted Edwards (keys, signatures) | s x^2 + y^2 = 1 + d x^2 y^2, d = d' of the paper, section 3.2.2 |
| order | 4 N, N prime of 508 bits; E(F_p2) = Z_N x Z_2 x Z_2 |
| E', internal model (arithmetic) | -x^2 + y^2 = 1 + D x^2 y^2, 2-isogenous to E; E'(F_p2) = Z_N x Z_4 |
| endomorphisms | psi = [lambda], lambda^2 = 2; Psi = [mu], mu^2 = -11 (mod N) |
| generator | G = [4](x, 2), x the square root with sgn0(x) = 0 |

## Internal model with a = -1

The fastest twisted Edwards formulas (Hisil, Wong, Carter, Dawson, "Twisted Edwards curves revisited",
Asiacrypt 2008) need a = -1. E has no such model: -1 is a square in F_p2, a curve
a x^2 + y^2 = 1 + d x^2 y^2 with a square a contains the point (1/sqrt a, 0) of order 4, and the 2-part of
E(F_p2) is Z_2 x Z_2. The curve 2-isogenous to E through the kernel of phi below has a cyclic 2-part and
a model with a = -1:

```
rho     rho^2 = d / s,  sgn0(rho) = 0
E'      -x^2 + y^2 = 1 + D x^2 y^2,       D = (1 - rho)^2 / (4 rho)
phi     E  -> E'   (x, y) -> ( kappa x (1 - rho^2 y^2) / (1 + rho y^2) ,  (1 - rho y^2) / ((1 - rho) y) )
                   kappa^2 = 4 s rho / (1 - rho)^2,  sgn0(kappa) = 0
phihat  E' -> E    (x, y) -> ( c x / y ,  (x^2 - y^2 + 2) / (y^2 - rho x^2) ),      c = 2 / (kappa (1 - rho))
                   phihat o phi = [2] on E,  phi o phihat = [2] on E'
```

D is not a square, so the addition law of E' is complete, as on edwards25519. The constants, written
x0 + x1 s:

```
rho    0x7a3b1c7df3724137fa6d1745ea081d33484167e33c85c5c52f76cabd3cf78fa8 + 0x6997efc7ade3e5712097109fa72a5e000f0a25a24fcd441f21e7231974b0d450 s
D      0x3d1d8e3ef9b9209bfd368ba2f5040e99a420b3f19e42e2e297bb655e9e7bc7a2 + 0x34cbf7e3d6f1f2b8904b884fd3952f00078512d127e6a20f90f3918cba586a05 s
kappa  0x6cee9cdc371b71dbf596a821e05a69db468786cd9d42e162669811df5620d430 + 0x4894aa72da461acccb31e9af1b9ab934ca58211cf9561216c4e990f5d76bfb10 s
c      0x682a7941043e9481d388dce21b4210876a92fd6085186f4a3fa4135ae28ece57 + 0x71a323477a46058d52d8a9c66e806f230b78bb188e2b8d3a4e5257f536b3fe71 s
```

Costs in F_p2 multiplications (M) and squarings (S), extended coordinates (X : Y : Z : T) with T
computed, and cycles measured on the machine of the benchmark below:

| | E, a = s | E', a = -1 |
|---|---|---|
| doubling, dbl-2008-hwcd | 4M + 4S, 590 cycles | 4M + 4S, 590 cycles |
| mixed addition, affine table entry | 8M, 690 cycles | 7M, 605 cycles (madd-2008-hwcd-3) |
| addition, projective table entry | 9M, 795 cycles | 8M, 735 cycles (add-2008-hwcd-3) |
| phi, any Z | | 11M + 2S, 1110 cycles |
| phihat | | 6M + 3S, 725 cycles |

On E' a table entry is stored as (y + x, y - x, 2 D x y). The two products (Y1 - X1)(y2 - x2) and
(Y1 + X1)(y2 + x2) give both X1 y2 + Y1 x2 and Y1 y2 + X1 x2; on E the second term is Y1 y2 - s X1 x2,
and three products are needed.

Scalars, keys and signatures stay those of E. Since phihat o phi = [2], every point is halved before it
enters E':

- fixed base G: the comb and wNAF tables hold combinations of G'_j = phi([(N + 1)/2] G_j), where G_j are
  the four images of G, so that phihat(sum of k_j G'_j) = [k]G;
- variable base P (the key A in a verification, the point of `qted_point_mul`): the scalar is halved
  instead, k' = k/2 mod N = (k + (k odd) N)/2, computed in constant time by `sc_half` and below 2^512, so
  it is decomposed as any other 512-bit integer. The four images of P are computed on E and sent to E' by
  phi; phihat of the result is [2k']P = [k]P for P of order N.

A fixed-base multiplication pays one phihat, a variable-base one four phi and one phihat (about 5.2k
cycles), and every addition saves one F_p2 multiplication. Against the same code on E (v0.4.0), cycles,
best of nine alternating rounds: [k]G -11%, keygen -6%, signature -7%, [s]G - [h]A -4%, verification
-5%, constant-time [k]P -6% (-1% for `qted_point_mul`, which also runs the subgroup test of the point).

The verification compares phihat(sum of s_j G'_j - sum of h'_j phi(A_j)), h' = h/2 mod N, to R on E in
projective coordinates, as in v0.4.0. R never goes through phi, which would not separate R from R + T0,
T0 the point of order 2 in the kernel of phi.

## Signature scheme

EdDSA-style Schnorr signature with a deterministic nonce. Keccak-256 is the only hash, so that the same
signatures can be verified cheaply on the EVM.

```
secret key   seed, 32 bytes
             a      = (K(0x10||seed) || ... || K(0x13||seed)) mod N           K = keccak256
             prefix = K(0x20||seed) || K(0x21||seed)
public key   A = [a]G                       128 bytes: x || y, each x0 || x1 (32 bytes big endian), x = x0 + x1 s
signature    r = (K(0x30||prefix||M) || ... || K(0x33||prefix||M)) mod N
             R = [r]G
             h = K(0x00||R||A||M) || K(0x01||R||A||M)                          512-bit integer
             s = r + h a mod N
             sig = R || s                   192 bytes: R as a point, s on 64 bytes big endian
verify       s < N, coordinates < p, A on the curve, [s]G - [h]A == R
```

Points are encoded on E. The verifier does not reduce h: it decomposes the 512-bit integer directly.

## API

`src/qted.h`:

```c
void qted_keygen(uint8_t pk[128], const uint8_t seed[32]);
void qted_keypair_create(qted_keypair *kp, const uint8_t seed[32]);
void qted_sign_keypair(uint8_t sig[192], const uint8_t *msg, size_t mlen, const qted_keypair *kp);
void qted_sign(uint8_t sig[192], const uint8_t *msg, size_t mlen, const uint8_t seed[32]);   /* recomputes the key */
int  qted_verify(const uint8_t sig[192], const uint8_t *msg, size_t mlen, const uint8_t pk[128]);
int  qted_pk_is_valid(const uint8_t pk[128]);
int  qted_point_mul(uint8_t out[128], const uint8_t k[64], const uint8_t point[128]);       /* constant time in k */
```

`qted_verify` checks that A is on the curve; `qted_pk_is_valid` also checks that A has order N and should
be called once when a key is registered. For a key of order N the verification computes [s]G - [h]A. For
a key outside the subgroup, A = A0 + T with T of order 2, phihat o phi removes T and the C code computes
[s]G - [h]A0; the Solidity verifiers, and this code up to v0.4.0, compute another value. Keys that pass
`qted_pk_is_valid` get the same decision everywhere. `qted_point_mul` rejects points outside the
subgroup. A `qted_keypair` holds secret material: wipe it after use.

`tools/qted_cli` signs, verifies and times from the command line (`keygen`, `sign`, `verify`, `bench`).
Its other commands produce data for the tests of the Solidity verifiers.

## Build and test

Requirements: gcc or clang on a 64-bit target with `unsigned __int128`; valgrind for `make ct`; git and
cmake for `make compare`.

```
make                 # library tests and command-line tool, in build/
make test            # QtEd tests (1175 checks) and P-521 tests (52 checks)
make test-variants   # same tests with the SSE2 and portable lookups, scalar Keccak, -march=native, ASan + UBSan
make ct              # constant-time check of key generation, signatures and variable-base multiplications
make bench           # timings of the command-line tool
make compare         # benchmark against P-521, wolfSSL and libsecp256k1; BENCH_CORE=n selects the core
```

The QtEd tests include phihat(phi(P)) = [2]P and phihat(phi(P + R)) = [2]P + [2]R on random points, and
compare the three scalar multiplications on E' to a double-and-add on E, with keys of order N and, for
[s]G - [h]A, keys A + (0, -1).

The AVX2 code paths (table lookups, four-way Keccak) are selected at run time, so `-march=native` is not
needed.

## Implementation

- Field: F_p with five 51-bit limbs and lazy reduction; F_p2 multiplication by Karatsuba on uncarried
  128-bit columns (75 limb products, two carry chains); inversion by Bernstein-Yang divsteps.
- Scalars: Barrett reduction modulo N; 4-dimensional decomposition by Babai rounding into four
  non-negative scalars below 2^129; halving modulo N in constant time.
- Group: the scalar multiplications run on E' with the formulas above. E keeps the endomorphisms, the
  curve equation and the subgroup test, and the tables of the Solidity verifiers are built on E.
- Key generation and signature: signed comb on E' for [k]G, 17 blocks of 6 teeth, 85 mixed additions and
  4 doublings, constant-time lookups in a table of 102 KiB, then phihat.
- Verification: [s]G - [h]A as a sum over 8 mini-scalars in interleaved wNAF on E', static tables of
  window 10 for the four images of G (240 KiB), tables of window 5 built on the fly for phi of the four
  images of -A; 130 doublings, no inversion, phihat at the end.
- Variable-base multiplication: constant time, halved scalar, signed recoding on phi of the four images,
  table of 8 points, 129 doublings and 130 additions, then phihat.
- Hashing: the two or four Keccak calls of each derivation run on four AVX2 lanes when the processor has
  AVX2.

`make ct` runs key generation, both signature functions and `qted_point_mul` under valgrind with the
secrets marked undefined: memcheck reports no secret-dependent branch or memory index with gcc 13 and
clang 18 at -O2, and does report a deliberate branch on a secret byte.

The design choices and the options left out, with their measured or estimated effect, are in
`DECISIONS.md`.

## Performance

`make compare` builds four libraries with the same compiler and the same flags, links them in one
program and times them with the same loop on one pinned core:

- QtEd, this repository;
- P-521, this repository: NIST P-521 written with the same techniques and tables of the same size, so
  that the comparison measures the curves and not the implementation effort;
- wolfSSL 5.9.4, the fastest P-521 library measured (single-precision x86-64 assembly), built from its
  sources with `bench/wolfssl/user_settings.h`;
- libsecp256k1 v0.8.0, Release build with its x86-64 assembly and default tables.

Every operation goes from bytes to bytes. Each figure is the median over 41 batches, best of five runs.
Intel Xeon 2.10 GHz virtual machine, 2 vCPU, gcc 13.3, -O2:

| | QtEd | P-521, this repository | P-521, wolfSSL | secp256k1 |
|---|---|---|---|---|
| security (classical) | 254 bits | 260 bits | 260 bits | 128 bits |
| keygen | 36.3 us | 44.1 us | 70.1 us | 13.7 us |
| Schnorr sign, key pair | 41.2 us | 49.1 us | | 15.5 us (BIP340) |
| ECDSA sign | | 51.8 us | 151.0 us | 22.0 us |
| Schnorr verify | 112.4 us | 207.7 us | | 35.3 us (BIP340) |
| ECDSA verify | | 204.6 us | 310.8 us | 31.0 us |
| variable-base mult, constant time / ECDH | 109.5 us | 199.0 us | 275.4 us | 33.1 us |
| tables (fixed base, verification) | 102 KiB, 240 KiB | 99 KiB, 144 KiB | 702 KiB (fixed base) | 86 KiB, 1 MiB |

With -O2 -march=native the QtEd and P-521 figures move by less than 8%; wolfSSL signs in 118.3 us and
libsecp256k1 gains 2% to 8% on key generation and signature.

Ratios of the medians:

| | ratio |
|---|---|
| P-521 / QtEd, same Schnorr construction | keygen 1.22, sign 1.19, verify 1.85, variable-base mult 1.82 |
| wolfSSL / P-521 of this repository | keygen 1.59, ECDSA sign 2.91, ECDSA verify 1.52, ECDH 1.38 |
| QtEd / secp256k1 | keygen 2.64, sign 2.65 (Schnorr), verify 3.19 (Schnorr), variable-base mult 3.31 |
| P-521 / secp256k1 | keygen 3.21, sign 3.17 (Schnorr), verify 5.89 (Schnorr), ECDH 6.01 |

Reading:

- Fixed-base work is 1.2 times faster on QtEd at equal techniques. Both combs make 85 to 88 mixed
  additions; one costs about 620 cycles on E' (seven F_p2 products of 75 limb products) and 740 on P-521
  (eleven F_p products of 45). On E, before v0.5.0, it cost 700 and the two curves were level.
- Everything with a variable base is 1.8 times faster on QtEd: the 4-dimensional decomposition replaces
  the 520 doublings of P-521, about 65% of its verification, by 130.
- QtEd is 2.6 to 3.3 times slower than libsecp256k1, which runs at half the security level.

The machine is a shared virtual machine: individual runs vary by up to 5%. Run `make compare` on the
target machine for its own figures.

### The fastest P-521 library

Measured on the same machine with the tools of each library:

| library | keygen | ECDSA sign | ECDSA verify | ECDH |
|---|---|---|---|---|
| wolfSSL 5.9.4, SP x86-64 assembly (`benchmark -ecc`) | 75 us | 133 us | 318 us | 289 us |
| AWS-LC 5.15.0, s2n-bignum (`bssl speed`) | 84 us | 157 us | 326 us | 310 us |
| OpenSSL 3.0.13 (`openssl speed`) | | 268 us | 573 us | 313 us |

### The P-521 baseline

`p521/` implements P-521 with the techniques of the QtEd code: nine 58-bit limbs with lazy reduction and
the Granger-Scott multiplication (45 limb products), Jacobian coordinates with a = -3, a signed comb of
22 blocks of 6 teeth (99 KiB), signed windows of 5 bits in constant time for [k]P, interleaved wNAF with a
window of 12 for G (144 KiB), divsteps inversions modulo p and n, Barrett reduction modulo n. It provides
key generation, ECDSA, ECDH and a Schnorr signature built exactly as the QtEd one (`p521/p521.h`).

Its tests check the field and scalar arithmetic, known answers of the Python reference, and keys,
signatures and shared secrets produced by OpenSSL; `make compare` also checks at start-up that it agrees
with wolfSSL on keys and shared secrets and that each verifies the ECDSA signatures of the other. ECDSA
nonces are derived with Keccak, so the signatures verify everywhere but are not those of RFC 6979.

## Generated files

`src/qted_constants.h`, `test/qted_kat.h`, `p521/p521_constants.h` and `test/p521_kat.h` are generated by
the Python reference of the main QtEd repository (`ref/gen_sources.py`, `ref/p521.py`) and are kept here
as sources. Do not edit them by hand. `src/qted_constants.h` holds the constants of E and E', and the
tables of E'; the generator checks that phihat sends each G'_j to G_j.

## Status

- 254-bit security against classical attacks only.
- Constant time on secrets as far as valgrind can tell, in the tested builds. No blinding, no
  countermeasure against faults.
- 64-bit targets only; the AVX2 paths need gcc or clang on x86-64, the portable code is used elsewhere.
- Not audited.

## References

O. Bernard, R. Dubois, S. Masson, "Efficient four-dimensional GLV curve with high security", IACR
Cryptology ePrint Archive, report 2018/305.

H. Hisil, K. K.-H. Wong, G. Carter, E. Dawson, "Twisted Edwards curves revisited", Asiacrypt 2008.
