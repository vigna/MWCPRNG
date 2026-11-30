/*  Written in 2023-2026 by Sebastiano Vigna (vigna@acm.org)

To the extent possible under law, the author has dedicated all copyright
and related and neighboring rights to this software to the public domain
worldwide.

Permission to use, copy, modify, and/or distribute this software for any
purpose with or without fee is hereby granted.

THE SOFTWARE IS PROVIDED "AS IS" AND THE AUTHOR DISCLAIMS ALL WARRANTIES
WITH REGARD TO THIS SOFTWARE INCLUDING ALL IMPLIED WARRANTIES OF
MERCHANTABILITY AND FITNESS. IN NO EVENT SHALL THE AUTHOR BE LIABLE FOR
ANY SPECIAL, DIRECT, INDIRECT, OR CONSEQUENTIAL DAMAGES OR ANY DAMAGES
WHATSOEVER RESULTING FROM LOSS OF USE, DATA OR PROFITS, WHETHER IN AN
ACTION OF CONTRACT, NEGLIGENCE OR OTHER TORTIOUS ACTION, ARISING OUT OF OR
IN CONNECTION WITH THE USE OR PERFORMANCE OF THIS SOFTWARE. */

#include <stdint.h>
#include <string.h>

/* This is MWC128X 1.0, a Marsaglia multiply-with-carry generator with period
   approximately 2^127 whose output is scrambled by X: the result is the digit
   xored with the carry, as in David Thomas's MWC64X generator. It is very fast,
   as its only 128-bit operations are a multiplication and a sum; since the lag
   is one, however, each multiplication depends on the result of the previous
   step (in MWC192X and MWC256X, instead, the multiplications of consecutive
   steps are independent, which makes them even faster). It is an excellent
   generator based on congruential arithmetic.

   As all MWC generators, the underlying generator simulates a multiplicative
   LCG with prime modulus m = 0xff6da236274e252dffffffffffffffff and multiplier
   given by the inverse of 2^64 modulo m. The modulus has a particular form,
   which forces a defect in the lattice structure: triples of consecutive digits
   lie on planes at distance about 2^-32. The defect is detected only by very
   large birthday-spacings tests in three dimensions, and it is unlikely to have
   any impact in practice. Nonetheless, the scrambler X, which costs a single
   xor, hides it: such a test fails both on the upper and on the lower bits of
   the unscrambled generator, but passes on MWC128X; in our tests on generators
   of the same kind with 32-bit digits, X removed all the lattice structure
   detectable by birthday-spacings tests.

   MWC_A1 maximizes, among about 11 million random multipliers in
   [2^64 - 2^56 .. 2^64) for which m is a safe prime, a weighted geometric mean
   of the figures of merit of the spectral test of the underlying generator in
   dimensions 2 to 8.

   Goresky-Klapper generalized multiply-with-carry (GMWC) generators, such as
   GMWC128X, have a modulus that does not force such a defect. However, X
   already hides the defect, and GMWC generators are about twice as slow, so we
   do not suggest them for general use.

   MWC128X 1.0 replaces MWC128 1.0: it has a different MWC_A1 and scrambles the
   output with X.
*/

#define MWC_A1 0xff6da236274e252e

/* The state must be initialized so that 0 < c < MWC_A1 - 1. If you have a
   64-bit seed, we suggest to seed a SplitMix generator and use its output
   to fill x and c. For c, take a random real number u in [0..1) and compute
   floor(1 + u * (MWC_A1 - 2)), which in fixed-point arithmetic is just
   c = 1 + (r * (MWC_A1 - 2) >> 64), with r a 64-bit value read from
   SplitMix. Do not use related seeds (e.g., consecutive integers) directly,
   and do not fix the carry (e.g., c = 1): states obtained in this way can
   be arithmetically related, and then they generate correlated sequences.
   To obtain different streams, you can also use the jump functions. (The
   seeding advice above was revised on 7 November 2026: previous versions of
   this file suggested to fix the carry, setting c = 1.) */
uint64_t x, c;

uint64_t next(void) {
	const uint64_t result = x ^ c;
	const __uint128_t t = MWC_A1 * (__uint128_t)x + c;
	x = t;
	c = t >> 64;
	return result;
}


/* The following jump functions use a minimal multiprecision library. They
   read the state as the integer x + c * b, where b = 2^64: since each call
   to next() multiplies it modulo m by A = b^-1 mod m = MWC_A1 (as
   MWC_A1 * b = m + 1), jumping ahead by n steps multiplies it by
   A^n mod m.

   Multiplications modulo m use Montgomery's method: mp_montmul() computes
   the product divided by b^2 = 2^128 modulo m, so the multipliers are in
   Montgomery form, that is, multiplied by 2^128 modulo m. */

#define MP_SIZE 3
#include "mp.c"

static uint64_t mod[MP_SIZE] = { 0xffffffffffffffff, MWC_A1 - 1 };


/* This is the jump function for the generator. It is equivalent
   to 2^64 calls to next(); it can be used to generate 2^63
   non-overlapping subsequences for parallel computations.

   Equivalent C++ Boost multiprecision code:

   cpp_int b = cpp_int(1) << 64;
   cpp_int m = MWC_A1 * b - 1;
   cpp_int r = cpp_int("0xfcf4edde2b624961e059ea8b904c9106");
   cpp_int s = ((x + c * b) * r) % m;
   x = uint64_t(s);
   c = uint64_t(s >> 64);
*/

void jump(void) {
	static uint64_t jump[MP_SIZE] = { 0x44facfc8caddc924, 0xcdf1b6e3ccda829b };   // r in Montgomery form
	uint64_t state[MP_SIZE] = { x, c };
	mp_montmul(state, jump, mod);
	x = state[0];
	c = state[1];
}


/* This is the long-jump function for the generator. It is equivalent to
   2^96 calls to next(); it can be used to generate 2^31 starting points,
   from each of which jump() will generate 2^32 non-overlapping
   subsequences for parallel distributed computations.

   Equivalent C++ Boost multiprecision code:

   cpp_int b = cpp_int(1) << 64;
   cpp_int m = MWC_A1 * b - 1;
   cpp_int r = cpp_int("0x4fc2c97ce5369e74989e457a74d91207");
   cpp_int s = ((x + c * b) * r) % m;
   x = uint64_t(s);
   c = uint64_t(s >> 64);
*/

void long_jump(void) {
	static uint64_t long_jump[MP_SIZE] = { 0xa33a3784e2fd7f42, 0x2f47ebb2db3226eb };   // r in Montgomery form
	uint64_t state[MP_SIZE] = { x, c };
	mp_montmul(state, long_jump, mod);
	x = state[0];
	c = state[1];
}


/* The following arbitrary-jump functions compute A^n mod m by modular
   exponentiation. */

static uint64_t base[MP_SIZE] = { 0, 1 };   // A in Montgomery form: A * b^2 mod m = b

static void jumpmul(const uint64_t * const r) {
	uint64_t state[MP_SIZE] = { x, c };
	mp_montmul(state, r, mod);
	x = state[0];
	c = state[1];
}

/* This is the arbitrary-jump function for the generator expressed as c * 2^e.
   It is equivalent to c * 2^e calls to next(); for example, jump_ce(1, 64) is
   equivalent to jump() and jump_ce(1, 96) is equivalent to long_jump().
   Expressing the distance as c * 2^e makes it possible to request both ordinary
   counts (jump_ce(k, 0)) and multiples of power-of-two jumps without handling
   multiple-precision integers.

   Equivalent C++ Boost multiprecision code (carry is the generator's c):

   cpp_int b = cpp_int(1) << 64;
   cpp_int m = MWC_A1 * b - 1;
   cpp_int A = MWC_A1;                          // = b^-1 mod m
   cpp_int r = powm(A, cpp_int(c) << e, m);     // A^(c * 2^e) mod m
   cpp_int s = ((x + carry * b) * r) % m;
   x = uint64_t(s);
   carry = uint64_t(s >> 64);
*/

void jump_ce(uint64_t c, uint32_t e) {
	uint64_t r[MP_SIZE];
	mp_montpow(r, base, &c, 1, mod);
	while (e--) mp_montmul(r, r, mod);   // r = (base^c)^(2^e) = base^(c * 2^e) mod m
	jumpmul(r);
}

/* This is the general arbitrary-jump function for the generator. It is
   equivalent to n calls to next(), where n = jump[0] + jump[1] * 2^64 is the
   little-endian integer held in the MP_SIZE - 1 words of jump. Unlike
   jump_ce(), it can express any jump distance. For the jump to be meaningful, n
   should be smaller than the period (approximately 2^127).

   Equivalent C++ Boost multiprecision code (carry is the generator's c):

   cpp_int b = cpp_int(1) << 64;
   cpp_int m = MWC_A1 * b - 1;
   cpp_int A = MWC_A1;                          // = b^-1 mod m
   cpp_int r = powm(A, n, m);                   // A^n mod m
   cpp_int s = ((x + carry * b) * r) % m;
   x = uint64_t(s);
   carry = uint64_t(s >> 64);
*/

void jump_n(const uint64_t jump[MP_SIZE - 1]) {
	uint64_t r[MP_SIZE];
	mp_montpow(r, base, jump, MP_SIZE - 1, mod);
	jumpmul(r);
}
