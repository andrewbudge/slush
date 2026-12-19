#include <stdio.h> // for debugging only
#include "ksw2.h"

/* AVX2 port of ksw_gg2_sse (deps/ksw2_gg2_sse.c): identical per-cell
 * epi8 arithmetic, 32 target cells per vector instead of 16. The
 * TU is compiled with -mavx2 on x86 only (see Makefile); elsewhere
 * this stub returns "unavailable" and callers fall back to SSE2. */
#ifdef __AVX2__
#include <immintrin.h>

#define KSW_VLEN 32

/* Shift v left by one byte across the full 256-bit vector, inserting
 * carry_in's byte 0 at position 0; *carry_out receives v's byte 31 at
 * its byte 0 (other bytes are don't-cares, masked by the blend below
 * and the caller's byte-0 use). AVX2 byte shifts are 128-bit-lane
 * local, so byte 16 must be repaired from byte 15 via permute4x64. */
static inline __m256i ksw_shiftl1_epi8(__m256i v, __m256i carry_in,
                                       __m256i *carry_out, __m256i mask16,
                                       __m256i mask01) {
	__m256i s = _mm256_slli_si256(v, 1);
	/* lane0 byte0 <- v[15], lane1 byte0 <- v[31] */
	__m256i t = _mm256_srli_si256(v, 15);
	*carry_out = _mm256_permute4x64_epi64(t, _MM_SHUFFLE(0, 1, 3, 2)); /* byte0 <- v[31] */
	__m256i fix = _mm256_permute4x64_epi64(t, _MM_SHUFFLE(0, 0, 0, 0)); /* byte16 <- v[15] */
	s = _mm256_blendv_epi8(s, fix, mask16);
	/* carry_in (a previous chunk's *carry_out) is only meaningful at
	 * byte 0; its permuted lanes hold junk at byte 24. */
	return _mm256_or_si256(s, _mm256_and_si256(carry_in, mask01));
}

int ksw_gg2_avx2(void *km, int qlen, const uint8_t *query, int tlen, const uint8_t *target, int8_t m, const int8_t *mat, int8_t q, int8_t e, int w, int *m_cigar_, int *n_cigar_, uint32_t **cigar_)
{
	int r, t, n_col, n_col_, *off, tlen_, last_st, last_en, H0 = 0, last_H0_t = 0;
	uint8_t *qr, *mem, *mem2;
	__m256i *u, *v, *x, *y, *s, *p;
	__m256i q_, qe2_, zero_, flag1_, flag2_, flag8_, flag16_, mask16_, mask01_;
	static const int8_t mask16_bytes[KSW_VLEN] = { [16] = -1 };
	static const int8_t mask01_bytes[KSW_VLEN] = { [0] = -1 };

	zero_   = _mm256_set1_epi8(0);
	q_      = _mm256_set1_epi8(q);
	qe2_    = _mm256_set1_epi8((q + e) * 2);
	flag1_  = _mm256_set1_epi8(1);
	flag2_  = _mm256_set1_epi8(2);
	flag8_  = _mm256_set1_epi8(0x08);
	flag16_ = _mm256_set1_epi8(0x10);
	mask16_ = _mm256_load_si256((const __m256i*)mask16_bytes);
	mask01_ = _mm256_load_si256((const __m256i*)mask01_bytes);

	if (w < 0) w = tlen > qlen? tlen : qlen;
	n_col = w + 1 < tlen? w + 1 : tlen; // number of columns in the backtrack matrix
	tlen_ = (tlen + KSW_VLEN - 1) / KSW_VLEN;
	n_col_ = (n_col + KSW_VLEN - 1) / KSW_VLEN + 1;
	n_col = n_col_ * KSW_VLEN;

	mem = (uint8_t*)kcalloc(km, tlen_ * 5 + 1, KSW_VLEN);
	u = (__m256i*)(((size_t)mem + KSW_VLEN - 1) >> 5 << 5); // 32-byte aligned
	v = u + tlen_, x = v + tlen_, y = x + tlen_, s = y + tlen_;
	qr = (uint8_t*)kcalloc(km, qlen, 1);
	mem2 = (uint8_t*)kmalloc(km, ((size_t)(qlen + tlen - 1) * n_col_ + 1) * KSW_VLEN);
	p = (__m256i*)(((size_t)mem2 + KSW_VLEN - 1) >> 5 << 5);
	off = (int*)kmalloc(km, (qlen + tlen - 1) * sizeof(int));

	for (t = 0; t < qlen; ++t)
		qr[t] = query[qlen - 1 - t];

	for (r = 0, last_st = last_en = -1; r < qlen + tlen - 1; ++r) {
		int st = 0, en = tlen - 1, st0, en0, st_, en_;
		int8_t x1, v1;
		__m256i x1_, v1_, *pr;
		// find the boundaries
		if (st < r - qlen + 1) st = r - qlen + 1;
		if (en > r) en = r;
		if (st < (r-w+1)>>1) st = (r-w+1)>>1; // take the ceil
		if (en > (r+w)>>1) en = (r+w)>>1; // take the floor
		st0 = st, en0 = en;
		st = st / KSW_VLEN * KSW_VLEN, en = (en + KSW_VLEN) / KSW_VLEN * KSW_VLEN - 1;
		off[r] = st;
		// set boundary conditions
		if (st > 0) {
			if (st - 1 >= last_st && st - 1 <= last_en)
				x1 = ((uint8_t*)x)[st - 1], v1 = ((uint8_t*)v)[st - 1]; // (r-1,s-1) calculated in the last round
			else x1 = v1 = 0; // not calculated; set to zeros
		} else x1 = 0, v1 = r? q : 0;
		if (en >= r) ((uint8_t*)y)[r] = 0, ((uint8_t*)u)[r] = r? q : 0;
		// loop fission: set scores first
		for (t = st0; t <= en0; ++t)
			((uint8_t*)s)[t] = mat[target[t] * m + qr[t + qlen - 1 - r]];
		// core loop
		x1_ = _mm256_setr_epi32((uint8_t)x1, 0, 0, 0, 0, 0, 0, 0);
		v1_ = _mm256_setr_epi32((uint8_t)v1, 0, 0, 0, 0, 0, 0, 0);
		st_ = st >> 5, en_ = en >> 5;
		pr = p + (size_t)r * n_col_ - st_;
		for (t = st_; t <= en_; ++t) {
			__m256i d, z, a, b, xt1, vt1, ut, tmp;

			z = _mm256_add_epi8(_mm256_load_si256(&s[t]), qe2_);

			xt1 = _mm256_load_si256(&x[t]);                // xt1 <- x[r-1][t..t+31]
			xt1 = ksw_shiftl1_epi8(xt1, x1_, &x1_, mask16_, mask01_); // xt1 <- x[r-1][t-1..t+30]
			vt1 = _mm256_load_si256(&v[t]);                // vt1 <- v[r-1][t..t+31]
			vt1 = ksw_shiftl1_epi8(vt1, v1_, &v1_, mask16_, mask01_); // vt1 <- v[r-1][t-1..t+30]
			a = _mm256_add_epi8(xt1, vt1);                 // a <- x[r-1][t-1..t+30] + v[r-1][t-1..t+30]

			ut = _mm256_load_si256(&u[t]);           // ut <- u[t..t+31]
			b = _mm256_add_epi8(_mm256_load_si256(&y[t]), ut); // b <- y[r-1][t..t+31] + u[r-1][t..t+31]

			d = _mm256_and_si256(_mm256_cmpgt_epi8(a, z), flag1_); // d = a > z? 1 : 0
#ifdef __SSE4_1__
			z = _mm256_max_epi8(z, a);                          // z = z > a? z : a (signed)
			tmp = _mm256_cmpgt_epi8(b, z);
			d = _mm256_blendv_epi8(d, flag2_, tmp);             // d = b > z? 2 : d
#else // we need to emulate SSE4.1 intrinsics _mm256_max_epi8() and _mm256_blendv_epi8()
			z = _mm256_and_si256(z, _mm256_cmpgt_epi8(z, zero_));  // z = z > 0? z : 0;
			z = _mm256_max_epu8(z, a);                          // z = max(z, a); this works because both are non-negative
			tmp = _mm256_cmpgt_epi8(b, z);
			d = _mm256_or_si256(_mm256_andnot_si256(tmp, d), _mm256_and_si256(tmp, flag2_)); // d = b > z? 2 : d; emulating blendv
#endif
			z = _mm256_max_epu8(z, b);                          // z = max(z, b); this works because both are non-negative
			_mm256_store_si256(&u[t], _mm256_sub_epi8(z, vt1)); // u[r][t..t+31] <- z - v[r-1][t-1..t+30]
			_mm256_store_si256(&v[t], _mm256_sub_epi8(z, ut));  // v[r][t..t+31] <- z - u[r-1][t..t+31]

			z = _mm256_sub_epi8(z, q_);
			a = _mm256_sub_epi8(a, z);
			b = _mm256_sub_epi8(b, z);
			tmp = _mm256_cmpgt_epi8(a, zero_);
			d = _mm256_or_si256(d, _mm256_and_si256(flag8_,  tmp));
			_mm256_store_si256(&x[t], _mm256_and_si256(a, tmp));
			tmp = _mm256_cmpgt_epi8(b, zero_);
			d = _mm256_or_si256(d, _mm256_and_si256(flag16_, tmp));
			_mm256_store_si256(&y[t], _mm256_and_si256(b, tmp));
			_mm256_store_si256(&pr[t], d);
		}
		if (r > 0) {
			if (last_H0_t >= st0 && last_H0_t <= en0)
				H0 += ((uint8_t*)v)[last_H0_t] - (q + e);
			else ++last_H0_t, H0 += ((uint8_t*)u)[last_H0_t] - (q + e);
		} else H0 = ((uint8_t*)v)[0] - 2 * (q + e), last_H0_t = 0;
		last_st = st, last_en = en;
	}
	kfree(km, mem); kfree(km, qr);
	ksw_backtrack(km, 1, 0, 0, (uint8_t*)p, off, 0, n_col, tlen-1, qlen-1, m_cigar_, n_cigar_, cigar_);
	kfree(km, mem2); kfree(km, off);
	return H0;
}

#else // !__AVX2__

int ksw_gg2_avx2(void *km, int qlen, const uint8_t *query, int tlen, const uint8_t *target, int8_t m, const int8_t *mat, int8_t q, int8_t e, int w, int *m_cigar_, int *n_cigar_, uint32_t **cigar_)
{
	(void)km; (void)qlen; (void)query; (void)tlen; (void)target; (void)m; (void)mat;
	(void)q; (void)e; (void)w; (void)m_cigar_; (void)n_cigar_;
	if (cigar_) *cigar_ = NULL;
	return 0;
}

#endif // __AVX2__
