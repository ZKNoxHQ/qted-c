# QtEd in C: signer and verifier

C implementation of a Schnorr signature on QtEd, the four-dimensional GLV curve of O. Bernard,
R. Dubois and S. Masson, "Efficient four-dimensional GLV curve with high security" (IACR ePrint
2018/305). The group has a prime order of 508 bits, which gives 254 bits of security against classical
attacks, and two endomorphisms split every scalar into four scalars of 129 bits.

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
| twisted Edwards (used here) | s x^2 + y^2 = 1 + d x^2 y^2, d = d' of the paper, section 3.2.2 |
| order | 4 N, N prime of 508 bits; E(F_p2) = Z_N x Z_2 x Z_2 |
| endomorphisms | psi = [lambda], lambda^2 = 2; Psi = [mu], mu^2 = -11 (mod N) |
| generator | G = [4](x, 2), x the square root with sgn0(x) = 0 |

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

The verifier does not reduce h: it decomposes the 512-bit integer directly.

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
be called once when a key is registered. A `qted_keypair` holds secret material: wipe it after use.

`tools/qted_cli` signs, verifies and times from the command line (`keygen`, `sign`, `verify`, `bench`).
Its other commands produce data for the tests of the Solidity verifiers.

## Build and test

Requirements: gcc or clang on a 64-bit target with `unsigned __int128`; valgrind for `make ct`; git and
cmake for `make compare`.

```
make                 # library tests and command-line tool, in build/
make test            # QtEd tests (1171 checks) and P-521 tests (52 checks)
make test-variants   # same tests with the SSE2 and portable lookups, scalar Keccak, -march=native, ASan + UBSan
make ct              # constant-time check of key generation, signatures and variable-base multiplications
make bench           # timings of the command-line tool
make compare         # benchmark against P-521, wolfSSL and libsecp256k1; BENCH_CORE=n selects the core
```

The AVX2 code paths (table lookups, four-way Keccak) are selected at run time, so `-march=native` is not
needed.

## Implementation

- Field: F_p with five 51-bit limbs and lazy reduction; F_p2 multiplication by Karatsuba on uncarried
  128-bit columns (75 limb products, two carry chains); inversion by Bernstein-Yang divsteps.
- Scalars: Barrett reduction modulo N; 4-dimensional decomposition by Babai rounding into four
  non-negative scalars below 2^129.
- Key generation and signature: signed comb for [k]G, 17 blocks of 6 teeth, 85 mixed additions and 4
  doublings, constant-time lookups in a table of 102 KiB.
- Verification: [s]G - [h]A as a sum over 8 mini-scalars in interleaved wNAF, static tables of window 10
  for the four images of G (240 KiB), tables of window 5 built on the fly for the four images of -A;
  130 doublings, no inversion.
- Variable-base multiplication: constant time, signed recoding on the four images, table of 8 points,
  129 doublings and 130 additions.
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

Every operation goes from bytes to bytes. Each figure is the median over 41 batches, best of three runs.
Intel Xeon 2.10 GHz virtual machine, 2 vCPU, gcc 13.3, -O2:

| | QtEd | P-521, this repository | P-521, wolfSSL | secp256k1 |
|---|---|---|---|---|
| security (classical) | 254 bits | 260 bits | 260 bits | 128 bits |
| keygen | 42.4 us | 45.6 us | 71.0 us | 15.3 us |
| Schnorr sign, key pair | 45.1 us | 49.7 us | | 17.1 us (BIP340) |
| ECDSA sign | | 53.7 us | 153.8 us | 24.4 us |
| Schnorr verify | 117.0 us | 205.1 us | | 35.3 us (BIP340) |
| ECDSA verify | | 210.6 us | 318.0 us | 30.8 us |
| variable-base mult, constant time / ECDH | 114.3 us | 203.0 us | 286.6 us | 33.1 us |
| tables (fixed base, verification) | 102 KiB, 240 KiB | 99 KiB, 144 KiB | 702 KiB (fixed base) | 86 KiB, 1 MiB |

With -O2 -march=native the QtEd and P-521 figures move by less than 4%; wolfSSL signs in 123.2 us and
libsecp256k1 gains 10% to 17% on key generation and signature.

Ratios of the medians:

| | ratio |
|---|---|
| P-521 / QtEd, same Schnorr construction | keygen 1.08, sign 1.10, verify 1.75, variable-base mult 1.78 |
| wolfSSL / P-521 of this repository | keygen 1.56, ECDSA sign 2.87, ECDSA verify 1.51, ECDH 1.41 |
| QtEd / secp256k1 | keygen 2.77, sign 2.63 (Schnorr), verify 3.31 (Schnorr), variable-base mult 3.46 |
| P-521 / secp256k1 | keygen 2.98, sign 2.90 (Schnorr), verify 5.81 (Schnorr), ECDH 6.14 |

Reading:

- At equal techniques and comparable security, QtEd and P-521 cost about the same for fixed-base work:
  the combs make 85 and 88 mixed additions, and a mixed addition costs about 750 cycles on both curves.
- Everything with a variable base is 1.75 to 1.8 times faster on QtEd: the 4-dimensional decomposition
  replaces the 520 doublings of P-521, about 65% of its verification, by 130.
- QtEd is 2.6 to 3.5 times slower than libsecp256k1, which runs at half the security level.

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
as sources. Do not edit them by hand.

## Status

- 254-bit security against classical attacks only.
- Constant time on secrets as far as valgrind can tell, in the tested builds. No blinding, no
  countermeasure against faults.
- 64-bit targets only; the AVX2 paths need gcc or clang on x86-64, the portable code is used elsewhere.
- Not audited.

## Reference

O. Bernard, R. Dubois, S. Masson, "Efficient four-dimensional GLV curve with high security", IACR
Cryptology ePrint Archive, report 2018/305.
