# Design decisions

Extracted from the main QtEd repository. The numbering is kept; the decisions about the Solidity
verifiers (ADR-008, ADR-010 to ADR-014) are not reproduced here.

## ADR-001: signature scheme

The request names the curve, a C signer and a Solidity verifier, and leaves the scheme open.

Decision: EdDSA-style Schnorr signature with key prefixing, (R, s) with R a full point, cofactorless
verification [s]G - [h]A == R, deterministic nonce.

- Hash: Keccak-256 only, because it is the cheap hash on the EVM. 512 bits are obtained from two calls
  with a domain-separation byte. Nonce and secret scalar use four calls (1024 bits) before reduction
  modulo N, so that the bias is negligible. The challenge is used as a 512-bit integer, without reduction.
- The message is hashed in full (no pre-hash): a 256-bit pre-hash would cap collision resistance at 128 bits.
- s must be < N and all field elements < p, so a signature has a single valid encoding.

## ADR-002: curve model and completeness

Decision: twisted Edwards model of section 3.2.2 (a = sqrt 2, d = d'), extended coordinates,
`add-2008-hwcd` and `dbl-2008-hwcd`. Multiplication by a is a swap and a doubling.
Since v0.5.0 the C scalar multiplications run on a 2-isogenous model with a = -1 (ADR-030); keys,
signatures and the contracts stay on this model.

a and d are non-squares, so the unified addition law is not complete on the whole curve: its exceptional
cases involve the points at infinity, which have order 2 (E(F_p2) = Z_N x Z_2 x Z_2). Inside the subgroup
of order N the law has no exceptional case (the difference of two points of odd order cannot be a point
of even order), which `derive_params.py` also checks numerically, together with the fact that exceptional
cases do occur outside the subgroup.

Consequences:
- Every point handled by the signer is in the subgroup of order N.
- The verifier assumes a key of order N. `verify` checks canonical encoding, x != 0, y != 0 and the
  curve equation. The subgroup test is a separate function, to be called once per key, so that its cost
  is not paid at each verification.
- R is not checked separately: the final comparison X == x_R Z, Y == y_R Z, Z != 0 is exact.

## ADR-003: subgroup test by 2-descent

Since the 2-torsion is fully rational, a point has order N iff it is the double of a point, iff u and
u - rho are non-zero squares, with u = BM (1 + y) / (1 - y) (Weierstrass abscissa minus 4) and rho a root
of u^2 + 12u + 2C. Two Legendre symbols in F_p2, each one a norm and one exponentiation in F_p.
Checked against [N]P = O on points of the four cosets.

## ADR-004: endomorphisms in Edwards coordinates

The paper gives psi and Psi on the Weierstrass model (Psi with 1 inversion, 42 multiplications).
Converting each point back and forth costs inversions, which are expensive on the EVM.

Decision: express both maps on the Edwards model.
- psi has a closed form with two constants K, K1 (derivation: the Montgomery abscissa of psi(P) is a
  constant times 1 / x^2).
- Psi is x' = cx xb U(t)/V(t), y' = cy E(t)/(yb F(t)) with t = yb^2 and four monic quintics.
  The shape follows from the action of Psi on the points of order 2 and 4 (it fixes (0, -1) and exchanges
  the y = 0 and y = infinity classes). The coefficients are computed by linear interpolation over F_p2
  from the paper's formulas, then validated on fresh points and against [mu]P.

Both maps output extended coordinates without inversion.

## ADR-005: decomposition

Decision: Babai round-off, c_i = floor((k l_i + f_i) / 2^576), k_j = [j = 1] k - sum c_i b_ij + off_j.

- The basis is the LLL basis improved by a small search minimising the bounding box of the fundamental
  parallelepiped (2^128.06). The lattice is unbalanced in these coordinates (weights 1, 2, 11, 22), so
  127-bit mini-scalars are out of reach with integer coordinates on (1, lambda, mu, lambda mu): 129 bits.
- The translation (f_i, off_j) centres the parallelepiped in [0, 2^129)^4, which removes signs: table
  indices are plain bits, and the constant table of G needs no sign variants.
- Inputs up to 2^512 are accepted, so the challenge is not reduced modulo N on-chain.
- Outputs are computed modulo 2^256 in the contract and modulo 2^192 in C: the exact values are below
  2^129, so only the low limbs of c_i and b_ij matter.

## ADR-006: generator

The paper does not fix a base point. Decision: the first point (x, y) with y = 2, 3, ... in F_p and
sgn0(x) = 0 (RFC 9380 convention), multiplied by the cofactor: G = [4](x, 2).

## ADR-007: encodings

Uncompressed affine points, 32-byte big-endian words (the EVM word order). Compression would save
64 bytes of calldata per point and cost a square root in F_p2 on-chain (several modexp calls).

## ADR-009: C signer

- Fixed-base multiplication with a 16-entry table including the identity: one doubling and one addition
  per bit, whatever the scalar, with a constant-time scan of the table.
- F_p with five 51-bit limbs and `unsigned __int128`; every operation returns a weakly reduced value.
- Reduction modulo N by constant-time binary long division: slower than Barrett or Montgomery, short,
  and called four times per signature.
- `qted_sign` takes the seed and recomputes the public key (two fixed-base multiplications).

Replaced in v0.3.0 by ADR-015 to ADR-021. The formats and the scheme did not change.

## ADR-015: field arithmetic of the C code (v0.3.0)

F_p keeps five 51-bit limbs. A product accepts limbs up to 2^55, so additions and subtractions inside
the point formulas skip the carry ("_nc" functions, subtraction adds 4p). Every bound is written next
to the operation in `ed.c`.

F_p2 multiplication: the three Karatsuba products are accumulated as uncarried 128-bit columns, combined
(a0 b0 + 2 a1 b1, and the middle term), then carried twice. 75 limb products and two carry chains, against
three full F_p multiplications and four additions. Squaring: (a + b s)^2 with a b and (a + b)(a + 2b),
50 limb products.

Measured (Xeon 2.3 GHz, gcc 13 -O2): F_p mul 30 cycles, F_p2 mul 85, F_p2 sqr 61, doubling 607 with T,
mixed addition 697. libsecp256k1 measures 31 cycles for its field multiplication on the same machine
(5x52 limbs, assembly): the base field costs the same, the factor comes from F_p2 and from the group.

Tried and dropped: saturated 4x64 limbs written in C (`unsigned __int128`, same Karatsuba). 111 cycles
per F_p2 multiplication with gcc 13 -O2, 120 with -march=native: the carry chains are not compiled well.
It would need assembly with mulx/adcx/adox, see the options left out.

## ADR-016: fixed-base multiplication, signed comb (v0.3.0)

[k]G for k < N uses the recoding e = (k + 2^n - 1)/2 mod N, so that k = sum of (2 e_i - 1) 2^i: every
digit is +1 or -1, the table needs no identity and no conditional addition. Comb of 17 blocks, 6 teeth,
spacing 5 (n = 510): 85 mixed additions and 4 doublings. A block holds the 32 signed combinations of its
teeth with the top tooth positive; the entry is negated with a mask when the top digit is -1.

The table has 17 x 32 entries of 192 bytes (102 KiB): x, y, d x y as 4x64-bit words, unpacked to 51-bit
limbs after the lookup. The packed form shortens the constant-time scan (24 words instead of 30).

Measured on the comb (cycles for [k]G, SSE2 scan then AVX2 scan): 8x5x13 (24 KiB) 104k / 94k;
13x5x8 101k / 93k; 26x5x4 99k / 89k; 17x6x5 (102 KiB) 94k / 85k; 43x6x2 (258 KiB) 95k / 84k;
15x7x5 115k / 100k. Seven teeth lose: the scan of 64 entries costs more than the additions it saves.
17x6x5 is kept; libsecp256k1 uses a comb of 43 blocks of 6 teeth (86 KiB) for 256-bit scalars.

The lookup keeps its accumulators in registers (6 ymm or 12 xmm for an entry of 24 words). With the
generic loop the accumulators lived on the stack: 73k cycles against 85k for [k]G. The AVX2 variant is
selected at run time (`__builtin_cpu_supports`), so the default build uses it.

## ADR-017: variable-base multiplication in constant time (v0.3.0)

`ed_mul` computes [k]P for a secret k: decomposition into four mini-scalars, then the signed recoding of
Faz-Hernandez, Longa and Sanchez. k_0 is made odd (k_0 + 1 when even, P subtracted at the end under a
mask), written with 130 digits +-1, and the digits of k_1, k_2, k_3 are 0 or the digit of k_0. A column
selects one of 8 points P + (sum of images) and a sign: 129 doublings, 130 additions, 7 additions for
the table. 195k cycles.

## ADR-018: verification by interleaved wNAF (v0.3.0)

[s]G - [h]A is a sum over 8 mini-scalars of 129 bits. Each is recoded in wNAF. The four images of G use
static affine tables of the odd multiples up to 2^9 - 1 (window 10, 4 x 256 entries, 240 KiB); the four
images of -A use tables of 8 points built at each verification (window 5). 130 doublings, about 47
mixed additions for G and 86 for A.

- Window of G: 8, 9, 10, 11 give 221k, 218k, 213k, 211k cycles for the double multiplication. 10 is kept
  (libsecp256k1 uses window 15 and 1 MiB of tables for G).
- Window of A: 4 and 6 are not better than 5 (the tables cost what the additions save).
- T is computed by a doubling only when an addition follows, and by an addition only when another
  addition follows.
- The result is compared to R in projective form (X = x_R Z, Y = y_R Z): no inversion in a verification.

## ADR-019: Barrett reduction and divsteps inversion (v0.3.0)

Reduction modulo N: Barrett with mu = floor(2^1024 / N), constant time, 711 cycles for a 1024-bit input.
It replaces the bit-serial division of v0.1.0.

Inversion in F_p: Bernstein-Yang divsteps in the half-delta variant, 10 batches of 59 steps on signed
62-bit limbs, the structure used by libsecp256k1. 3.6k cycles against 7.2k for the addition chain of
a^(p-2). The exponentiation stays in the code as the reference of the tests (20000 random values, small
values, their opposites, powers of two, zero) and for the Legendre symbol.

## ADR-020: four hashes at a time (v0.3.0)

A signature absorbs 10 Keccak blocks (4 for r, 6 for h), 11% of its time with a scalar permutation.
Every derivation of the scheme hashes the same message under 2 or 4 consecutive tags, so
`keccak256_tagged` runs four sponges in the lanes of AVX2 vectors when the processor has AVX2: 1.4k
cycles for the four hashes of r against 3.7k, 3.5k for the two hashes of h against 5.2k. Without AVX2
the hashes are computed one after the other. The outputs are those of the scalar code (tested on every
length from 0 to 699 bytes).

## ADR-021: key pair API and point multiplication (v0.3.0)

`qted_keypair_create` computes (a, prefix, A) once; `qted_sign_keypair` then costs one fixed-base
multiplication. `qted_sign` (seed only) is kept and costs two. `qted_point_mul` exposes the constant-time
variable-base multiplication on a validated point (subgroup test included), as the counterpart of ECDH
for the comparison.

## ADR-022: constant-time check (v0.3.0)

`make -C c ct` builds the library with `QTED_CT_TEST` and runs key generation, both signature functions
and `qted_point_mul` under valgrind with the seed and the scalar marked undefined (the method of
ctgrind, also used by libsecp256k1). Public values computed from secrets (public key, R, s) are declared
public where they are produced. Memcheck reports no secret-dependent branch or index with gcc 13 and
clang 18 at -O2; a deliberate branch on a secret byte is reported. This checks the compiled code of one
build, on the paths taken by the test; it says nothing about instruction timing (division, variable-time
multipliers) or about other compilers.

## ADR-023: comparison with libsecp256k1 (v0.3.0)

`make compare` clones libsecp256k1 v0.8.0, builds it with its CMake files in Release mode (-O2, x86-64
assembly, default tables) and builds QtEd with the same compiler and the same flags, once with -O2 and
once with -O2 -march=native. One program links both libraries and times them with the same loop on one
pinned core: 41 batches of at least 4 ms, median and minimum, inputs cycling through 64 keys, messages
and signatures.

- Operations go from bytes to bytes (parsing of an uncompressed key and of the signature included), since
  QtEd has no parsed form. The parsed variants of libsecp256k1 are listed as well.
- Both ECDSA and BIP340 Schnorr are listed: QtEd is a Schnorr scheme, ECDSA is what the EVM uses.
- Not equal by construction, and stated with the results: 254-bit against 128-bit security, Keccak
  against SHA-256, 240 + 102 KiB of tables against 1 MiB + 86 KiB, and libsecp256k1 blinds its fixed-base
  multiplication, which QtEd does not.

## ADR-024: P-521 for the comparison, written rather than taken (v0.4.0)

The question is how QtEd compares with a standard curve of the same security level. P-521 (260 bits) is
the NIST curve at that level. Measured on the comparison machine with their own tools, wolfSSL 5.9.4 (SP
x86-64 assembly) is the fastest library on P-521; AWS-LC 5.15.0 (s2n-bignum) is 3% to 18% behind,
OpenSSL 3.0.13 twice slower on ECDSA.

Comparing QtEd with wolfSSL would mix the curve with the implementation. wolfSSL computes [k]G with a
precomputed table of 4875 points (702 KiB, additions only), computes the two products of a verification
one after the other, and its field code is generated Montgomery assembly that cannot take the QtEd
techniques without being rewritten. So P-521 is written in C with the same techniques as QtEd (lazy reduction, comb, wNAF
with a large table for G, divsteps, Barrett, constant-time lookups in registers with AVX2, four-way
Keccak), with tables of the same size, and wolfSSL stays in the benchmark as the reference of the state
of the art. The result is 1.4 to 2.9 times faster than wolfSSL, so the curve comparison is made against a
P-521 that is not handicapped.

## ADR-025: P-521 field arithmetic (v0.4.0)

Nine limbs of 58 bits (the top one of 57); 2^522 = 2 folds the high columns with a doubling. Bounds are
counted in units (a unit is a value whose limbs are below 2^58 + 2^14): products return 1 unit, additions
do not carry, subtraction adds 2^k p. The bounds are written next to each operation of the group law.

Multiplication: Granger and Scott, a_i b_j + a_j b_i = a_i b_i + a_j b_j - (a_i - a_j)(b_i - b_j), with
signed 64-bit differences and 128-bit sums that may wrap while the column itself does not: 45 limb
products instead of 81. Squaring: 45 products directly.

| measure (cycles) | Granger-Scott | schoolbook |
|---|---|---|
| doubling | 473 to 493 | 521 |
| mixed addition | 724 to 759 | 783 |
| [k]G | 79.2k | 81.3k |

Granger-Scott is kept, the schoolbook form stays under `P521_MUL_SCHOOLBOOK` and is tested. Tried and
dropped: carrying the nine columns in two parallel rounds instead of one chain (doubling 551 to 563
cycles). clang 18 is 6% to 12% slower than gcc 13 on this code.

## ADR-026: P-521 group law and exceptional cases (v0.4.0)

Jacobian coordinates, a = -3: doubling dbl-2001-b (3M + 5S), mixed addition madd-2007-bl (7M + 4S). The
addition is incomplete: for P = +-Q or P at infinity it returns Z = 0, and Z = 0 stays 0 through every
later doubling and addition. The constant-time multiplications use it as is, test Z = 0 once at the end
(constant time), and when Z = 0 redo the multiplication with a variable-time double-and-add. The result
is correct for every scalar; the time reveals only that the scalar is exceptional.

- [k]P (signed windows): the partial values are positive integers below n until the last step, so the
  only exceptional scalar is k = 0.
- [k]G (comb): exceptional scalars exist. `ref/p521.py` finds them for the last pass and the last two
  blocks by exhaustive search (one for 22x6x4), the C tests run it through the fallback. Heuristically,
  each addition of a random scalar meets +-Q with probability about 2/n, so about 2^-513 for the 88
  additions.
- [u]G + [v]Q is variable time anyway: its accumulator handles doubling and opposite points.

Complete formulas (Renes, Costello and Batina) would cost 13 field multiplications per mixed addition
(11 here) and 13 per doubling (8 here, with the two multiplications by b): about +18% on [k]G and +50% on
the variable-base multiplications.

## ADR-027: P-521 scalar multiplications (v0.4.0)

[k]G: e = (k + 2^L - 1)/2 mod n gives digits +-1 as in ADR-016. Measured (cycles for [k]G):

| comb | table | [k]G |
|---|---|---|
| 22x6x4 | 99 KiB | 79.7k |
| 29x6x3 | 130 KiB | 78.4k |
| 15x7x5 | 135 KiB | 76.9k |
| 19x7x4 | 171 KiB | 77.6k |
| 25x7x3 | 225 KiB | 73.4k |
| 11x8x6 | 198 KiB | 86.2k |
| 17x8x4 | 306 KiB | 87.3k |

22x6x4 is kept: the table has the size of the QtEd one (102 KiB), the comparison is then made at equal
memory. 25x7x3 would save 8%.

[k]P in constant time: k is made odd (n - k and a final negation otherwise) and written with 105 odd
digits of signed 5-bit windows; 520 doublings, 104 additions from a table of 16 odd multiples. The table
is built on the curve isomorphic by (x, y) -> (x Z^2, y Z^3) where 2P is affine, so that its additions are
mixed, then made affine with one inversion. Costs: doublings 265k, table 35k, lookups and additions 100k.

[u]G + [v]Q: wNAF of window 12 for G (1024 affine odd multiples, 144 KiB) and 5 for Q (8 points made
affine with one inversion). Costs: setup 25k, 520 doublings 268k, additions of G 40k, additions of Q 83k.
Windows 11 to 14 for G and 4 to 6 for Q measure within the noise of the machine (+-5%); the expected
differences are below 1%. Window 12 keeps the table below the QtEd verification tables (240 KiB).

Inversions: divsteps on nine signed 62-bit limbs, 25 batches of 62 steps (bound 1505 of Bernstein and
Yang for 521-bit inputs), constant time, modulo p and modulo n: 12.3k cycles against 29.8k for a^(p-2).
Barrett reduction modulo n with mu = floor(2^1152 / n).

## ADR-028: P-521 schemes (v0.4.0)

- ECDSA over a 64-byte digest computed by the caller (SHA-512 for the standard). The nonce is
  k = (K(tag || sk || digest) || ... four Keccak blocks) mod n, deterministic but not RFC 6979: the
  signatures verify with any implementation (tested with OpenSSL and wolfSSL), they are not the ones of
  RFC 6979. The verification compares X with r Z^2 (and (r + n) Z^2 when r + n < p) without inversion.
- Schnorr signature with exactly the derivations of QtEd (same tags, same Keccak calls, 4-way hashing),
  R = [r]G, s = r + h a mod n with the 512-bit h; this is the operation compared with QtEd.
- ECDH returns the x coordinate of [sk]P after checking that P is on the curve (the group has prime order,
  there is no subgroup check).

## ADR-029: four-library comparison (v0.4.0)

`make compare` now links QtEd, the P-521 of this project, wolfSSL and libsecp256k1 in one program.

- wolfSSL is built from its sources (tag v5.9.4-stable) with `c/bench/wolfssl/user_settings.h`, the
  options of `./configure --enable-sp=yes,p521,asm --enable-sp-asm --enable-intelasm`, so neither
  autotools nor its CMake (which has no option for the P-521 assembly) is needed. Its figures match those
  of its own benchmark tool on the same machine.
- Bytes to bytes on every side: the wolfSSL keygen imports the secret, computes and exports the public
  key; its verification and ECDH import the public key from raw coordinates. wolfSSL draws its ECDSA nonce
  from its DRBG. Its import does not check that the point is on the curve; the P-521 of this project does
  (a few hundred cycles).
- The setup checks that both P-521 implementations produce the same public keys and shared secrets and
  verify each other's ECDSA signatures, so the two sides compute the same thing.
- The comparison machine changed between v0.3.0 (Xeon 2.30 GHz) and v0.4.0 (Xeon 2.10 GHz, AVX-512 and
  IFMA present but unused): QtEd verification is 223k cycles on the first and 246k on the second.

## ADR-030: scalar multiplications on a 2-isogenous curve with a = -1 (v0.5.0)

On E (a = sqrt 2) a mixed addition costs 8M and an addition with a projective entry 9M, T included: the
term Y1 y2 - a X1 x2 needs a product of its own. With a = -1, add-2008-hwcd-3 gets X1 y2 + Y1 x2 and
Y1 y2 + X1 x2 from the two products (Y1 - X1)(y2 - x2) and (Y1 + X1)(y2 + x2): 7M and 8M. The doubling
is 4M + 4S on both.

E has no model with a = -1 or a = 1. Both are squares in F_p2, a square a puts the point (1/sqrt a, 0) of
order 4 on the curve, and E(F_p2) = Z_N x Z_2 x Z_2 has no point of order 4. The curve E' reached from E
by the 2-isogeny phi has E'(F_p2) = Z_N x Z_4 and the model

    E' : -x^2 + y^2 = 1 + D x^2 y^2,   D = (1 - rho)^2 / (4 rho),   rho^2 = d / a,

with D not a square, so its addition law is complete. phi and its dual phihat (formulas in the README)
were found by solving for the rational maps of degree 2 over F_p2; the generator checks
phihat o phi = [2] and phi o phihat = [2] on random points, and the C tests check phihat o phi = [2] and
the homomorphism property. rho and kappa are the square roots with sgn0 = 0.

Decision: keys, signatures, encodings, known answers and the contracts stay on E. The C scalar
multiplications run on E' and end with phihat (3S + 6M):

- [k]G: the comb and wNAF tables hold combinations of G'_j = phi([(N + 1)/2] G_j) as (y + x, y - x,
  2 D x y), same sizes as before (102 KiB, 240 KiB), so phihat(sum k_j G'_j) = [k]G with the scalars of E.
- [k]P and [s]G - [h]A: the scalar is halved modulo N (`sc_half`: N added under a mask when it is odd,
  then a shift, the carry becoming bit 511; constant time, result below 2^512). The four images of the
  point are computed on E (ADR-004) and mapped by phi (2S + 11M each); the tables hold
  (Y + X, Y - X, Z, 2 D T).
- T is computed only when the next operation reads it, as in ADR-018.

Measured, cycles: phi 1.1k, phihat 0.73k, mixed addition 690 on E and 605 on E', addition 795 and 735,
doubling 590 on both. Whole operations, best of nine alternating rounds of v0.4.0 and v0.5.0 on one core
(Xeon 2.10 GHz, gcc 13.3, -O2):

| | v0.4.0, E | v0.5.0, E' | best | median |
|---|---|---|---|---|
| `ed_base_mul` | 72.8k | 64.9k | -10.9% | -8.4% |
| `ed_mul` | 195.4k | 183.9k | -5.9% | -2.7% |
| `ed_double_mul_vartime` | 218.3k | 210.0k | -3.8% | -9.5% |
| `qted_keygen` | 79.6k | 75.1k | -5.7% | -8.5% |
| `qted_sign_keypair` | 83.9k | 78.1k | -6.9% | -4.9% |
| `qted_verify` | 214.3k | 203.7k | -4.9% | -4.3% |
| `qted_point_mul` (subgroup test included) | 209.9k | 208.0k | -0.9% | -2.8% |

A variable-base operation pays four phi and one phihat (5.2k cycles) against about 85 cycles saved per
addition, which is why it gains less than the comb.

Consequence for keys outside the subgroup. phihat o phi = [2] removes a component of order 2: for
A = A0 + T, T of order 2, the C verification computes [s]G - [h]A0, where v0.4.0 and the contracts
compute [s]G minus the sum of h_j psi_j(A) (psi and Psi do not act as [lambda] and [mu] on T). The
decisions coincide on keys of order N, which ADR-002 already requires through `qted_pk_is_valid`; the C
test covers the key A + (0, -1). R stays on E and is compared exactly: mapping R by phi and comparing on
E' would also accept R + T0, T0 the point of order 2 in the kernel of phi, a second encoding of the same
signature.

## ADR-031: Ed448 baseline taken from libdecaf (v0.6.0)

The request: take the fastest Ed448 implementation, optimize it as the QtEd and P-521 code, add it to the
comparison.

Candidates, measured with the same harness (gcc 13.3, -O2): libdecaf (M. Hamburg, as maintained by
libgoldilocks, MIT licence) with its x86-64 field and with its portable 64-bit field; wolfSSL 5.9.4
(`fe_448.c` with 128-bit arithmetic, `ge_448.c`); OpenSSL 3.0.13 (distribution build, `openssl speed`).
libdecaf with its portable field is the fastest on signatures, wolfSSL on X448 (README). libdecaf is
taken; unlike P-521 (ADR-024), the code starts from the library.

Decision: `ed448/` keeps the field representation of libdecaf (eight 56-bit limbs, Karatsuba on the
halves of p = phi^2 - phi - 1), its internal model (the 4-isogenous twisted curve E' with a = -1, the
idea of ADR-030), its EdDSA logic and its verification semantics, and replaces the rest:

- Field multiplication: libdecaf issues each 64x64 product as a `volatile` asm block (x86-64 code) or
  carries from one column to the next while it accumulates (portable code). Here the three 4x4 products
  are 21 independent 128-bit columns, combined as c_k = L_k + H_k + M_(k+4) - L_(k+4) and
  c_(k+4) = M_k - L_k + H_(k+4) + M_(k+4), then carried in two parallel chains. Inputs below 2^60, so
  that sums and 4p-biased differences of products need no carry. Cycles, mul / sqr: 48 / 39 here,
  56 / 44 libdecaf portable, 68 / 63 libdecaf x86-64, 54 / 41 wolfSSL.
- Inversion for the encodings: divsteps of the P-521 code with eight limbs, 21 batches: 9.9k cycles
  against 19k for an exponentiation.
- [k]B: signed comb of ADR-016 on E'. Cycles of [k]B for blocks x teeth x spacing: 15x6x5 (90 KiB) 43k,
  18x5x5 (54 KiB) 49k, 19x6x4 (114 KiB) 43k to 46k, 25x6x3 (150 KiB) 40k to 45k, 13x7x5 (156 KiB) 46k to
  49k. 15x6x5 is kept, the size of the other combs of the comparison. Clearing the looked-up entry after
  each addition cost 10k cycles: the buffer is cleared once at the end.
- Verification: wNAF window 12 for B' (1024 entries, 168 KiB) and 5 for theta(A). R is not decoded: the
  y-coordinate of theta(R) is a rational function of y_R, so theta(W) is compared to it first, then the
  x of R is recovered from x_W with one inversion and its parity checked, about 10k cycles against 20k
  for a decoding (R with y = 0, of order 4, takes the full decoding). The wNAF recoding works by bit
  position as in libsecp256k1: 0.24k cycles, against 11k for a first version that shifted the scalar.
- X448: the ladder of RFC 7748 on this field, divsteps inversion at the end.

Semantics. The verification computes theta([S]B - [k]A) as [4S]B' - [k]theta(A) on E' and compares it
to theta(R): theta kills the rational 4-torsion, so this is [4][S]B = [4]R + [4][k]A, the check of
libdecaf and of RFC 8032 (5.2.7). A and R with x = 0 (the identity and the point of order 2) are refused:
libdecaf and OpenSSL 4.0.2 both refused the identity as key when the torsion vectors of the tests were
run against them. On the 22 vectors built around torsion points the three implementations give the same
decisions.

Measured, `make compare` (median of the per-round ratios, ADR-032): libdecaf / this code keygen 1.61,
sign 1.60, verify 1.17, X448 1.24; wolfSSL / this code 1.70, 1.64, 1.26, 1.04. Cycles of this code: key
generation 61k ([k]B 44k, encoding 11k, SHAKE256 and scalars), verification 247k (double multiplication
220k, decoding of A 20k, check of R 10k). libdecaf's signature takes the secret and public keys and
expands the secret key again (one SHAKE256, about 2% of its time); its API has no expanded key pair.

## ADR-032: interleaved rounds in `make compare` (v0.6.0)

In five runs of `make compare` before this change, the QtEd verification median ranged from 89 to 198
us: the shared machine changes speed during a run, and the 41 batches of one operation, timed one after
the other, fell into one phase or another. Ratios between operations measured seconds apart were
meaningless.

Decision: round b times one batch of every operation in turn; the figure of an operation is the median
over the 41 rounds, and a ratio is the median of the per-round ratios (the ratio of the minima is printed
next to it). Over three runs the ratios agree within a few percent and the medians within about 3%.

## Options left out

C code (v0.3.0), with the costs measured in ADR-015 to ADR-020:

| option | expected effect | cost |
|---|---|---|
| F_p2 multiplication and squaring in assembly, 4x64 limbs with mulx/adcx/adox | about -10% to -15% on every operation (58 products instead of 75, slower additions) | assembly, BMI2 and ADX required, a second field backend |
| point arithmetic on four AVX2 lanes (radix 2^25.5) | estimated -20% to -30% on additions and doublings | a second complete field and group implementation |
| AVX-512 IFMA field | not estimated | the target machine of v0.3.0 has no AVX-512 |
| window 12 for the wNAF tables of G | about -2% on verify | 960 KiB of tables |
| Jacobi symbol by divsteps for the subgroup test | the 16k cycles of `qted_pk_is_valid` roughly halved (estimate) | not on the signing or verifying path |
| per-key wNAF tables for a known public key (as the Solidity T8/T16 verifiers) | about -25% on verify | per-key state, different API |
| scalar blinding of the fixed-base multiplication (as libsecp256k1) | side-channel hardening, no speed gain | a context object and randomness at its creation |


P-521 code (v0.4.0), with the costs measured in ADR-025 to ADR-027:

| option | expected effect | cost |
|---|---|---|
| half-length verification (Antipa et al., Pornin 2020): v = w h mod n with v, w of 261 bits, then [w s]G - [v]A - [w]R = O | about -30% to -40% on P-521 verification (260 doublings instead of 520); the same method gives 65 doublings instead of 130 to QtEd | a 2-dimensional lattice reduction per verification; for ECDSA, R recovered from r with a square root |
| comb 25x7x3 | -8% on keygen and signature | table of 225 KiB, twice the QtEd one |
| variable-time inversion for public values (s^-1 of the ECDSA verification) | about -1.5% on ECDSA verification | a second inversion routine |
| RFC 6979 nonces | deterministic signatures identical to other implementations | HMAC-SHA-512, a few microseconds per signature |
| complete formulas | no fallback path | +18% on [k]G, +50% on the variable-base multiplications |

Internal model (v0.5.0), see ADR-030:

| option | expected effect | cost |
|---|---|---|
| endomorphisms of E' acting as lambda and mu, so that the point goes through phi once | three phi less, about 3.3k cycles, -1.5% on verify and [k]P | formulas on E' (degree 2 and 11) to find, if E' has them; not worked out |
| keys and signatures encoded on E' | no phi or phihat, 0.7k to 5.2k cycles per operation | a different scheme: new known answers, new contracts |
| contracts on E' | one F_p2 product out of eight or nine per addition | new table format and checker, tables of registered keys rebuilt; gas not measured |

Ed448 (v0.6.0), see ADR-031:

| option | expected effect | cost |
|---|---|---|
| half-length verification (Pornin 2020), as for P-521 above | about -30% on the verification (223 doublings instead of 446) | a 2-dimensional lattice reduction per verification |
| variable-time inversion for the check of R (public data) | about -2% on the verification | a second inversion routine |
| comb 25x6x3 | about -3% on keygen and signature (2k cycles on [k]B) | 150 KiB of table |
| field multiplication in assembly (mulx, adcx, adox), or a 4-way AVX2 ladder (Nath and Sarkar) | not measured; X448 is the operation that would gain most | assembly, a second field implementation |
| Ed448ph (prehashed variant of RFC 8032) | API completeness | SHAKE256 of the message before signing |
