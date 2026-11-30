Code of the Suggested Generators
================================

The code in this directory implements the generators suggested in the
paper, which are also available at <https://prng.di.unimi.it/>.

This is the branch `portable`: unlike the code of the branch
[`main`](https://github.com/vigna/MWCPRNG/tree/main), which needs a C
compiler supporting 128-bit integers (`__uint128_t`), the code of this
branch is written in C99 and needs no 128-bit integer type, and thus
compiles everywhere (e.g., with MSVC, or on 32-bit platforms): 128-bit
products are computed by the function `mul_add()` of `mul_add.h` (see
below).

All generators are scrambled by X: each step computes
*t* = *a* *x*ₙ₋ₖ + *c*ₙ₋₁ (for GMWC generators, *a* = *a*₁), from which the new
digit *x*ₙ and the new carry *c*ₙ are derived, and X returns
*x*ₙ ⊕ ⌊*t* / *b*⌋, the new digit xored with the upper half of *t*. For MWC
generators ⌊*t* / *b*⌋ = *c*ₙ, so X reduces to the scrambler of David
Thomas's MWC64X generator, and the output can be computed on the current
state.

| Generator | *b* | *k* | Constants | Jump | Long jump |
|---|---|---|---|---|---|
| `MWC128X.c` | 2⁶⁴ | 1 | `MWC_A1 = 0xff6da236274e252e` | 2⁶⁴ | 2⁹⁶ |
| `MWC192X.c` | 2⁶⁴ | 2 | `MWC_A2 = 0xff4e24dd418f5433` | 2⁹⁶ | 2¹⁴⁴ |
| `MWC256X.c` | 2⁶⁴ | 3 | `MWC_A3 = 0xff32e7e2bdcb0a33` | 2¹²⁸ | 2¹⁹² |
| `GMWC128X.c` | 2⁶⁴ | 1 | `GMWC_MINUSA0 = 0x68935f57`, `GMWC_A1 = 0xfff0cfb4ed6366fa` | 2⁶⁴ | 2⁹⁶ |
| `GMWC256X.c` | 2⁶⁴ | 3 | `GMWC_MINUSA0 = 0x34dabaf938e45b`, `GMWC_A3 = 0xff76e600f25ae046` | 2¹²⁸ | 2¹⁹² |
| `MWC64X_32.c` | 2³² | 1 | `MWC_A1 = 0xfff145f8` | 2³² | 2⁴⁸ |
| `MWC128X_32.c` | 2³² | 3 | `MWC_A3 = 0xffcccc66` | 2⁶⁴ | 2⁹⁶ |

Besides `jump()` and `long_jump()`, every generator provides `jump_ce(c, e)`,
which is equivalent to *c* · 2ᵉ calls to `next()`, and `jump_n()`, which
jumps ahead by an arbitrary number of steps. The jump functions use the
minimal multiprecision library `mp.c`, which needs only 64-bit arithmetic.

Since 30 November 2026, the jump functions use Montgomery multiplication:
the code was inspired by the CUDA implementation of these generators in
[NVIDIA's CCCL](https://github.com/NVIDIA/cccl), for which Rory Mitchell
suggested the method. Previous versions used shift-and-add multiplication
and kept the jump multipliers in ordinary form, whereas now they are in
Montgomery form. The results of the jump functions are unchanged.

The step of the generators with 64-bit digits needs the 128-bit result of
*a* *x* + *c*, which they compute with the function `mul_add()` of
`mul_add.h`, using the fastest method available on each platform:
128-bit integers (`__uint128_t`) if the compiler provides them, compiler
intrinsics (e.g., with MSVC or in CUDA device code), or, as a last resort,
a schoolbook multiplication on 32-bit halves, which is several times
slower (see the comments in the code).

To seed a generator, fill the whole state, carry included, with the output
of a SplitMix generator, mapping the carry into the allowed range by
fixed-point multiplication (see the comments in the code). Do not fix the
carry: states with the same carry can be arithmetically related, and then
they generate correlated sequences. To obtain many streams from
`MWC64X_32.c`, whose period is approximately 2⁶³, use the jump functions.

`test/check.sh` compiles `test/test.c` with each generator at `-O0` and
`-O3`, and at `-O3` with the schoolbook multiplication of `mul_add.h`, checks that `jump_ce(1, 16)` is equivalent to 2¹⁶ calls to `next()` and
that `jump()` and `long_jump()` are equivalent to the corresponding calls to
`jump_ce()`, and compares the outputs and the results of all jump functions
with an independent Python model (`test/check.py`), which also checks that
the modulus *m* and (*m* − 1) / 2 are prime. It also tests `mul_add.h`
with each implementation available on the host (`test/mul_add.c`);
`test/mul_add.cu` tests it on CUDA devices. The GitHub workflow runs the
tests on Linux, on macOS, on 32-bit x86, and with MSVC on x64 and ARM64.
