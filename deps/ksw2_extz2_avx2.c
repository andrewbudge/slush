#include <string.h>
#include <assert.h>
#include "ksw2.h"

/* AVX2 port of ksw_extz2_sse (deps/ksw2_extz2_sse.c): identical
 * per-cell epi8 arithmetic, 32 target cells per vector instead of
 * 16. Compiled with -mavx2 on x86 only (see Makefile); elsewhere the
 * stub resets ez to "no alignment" and callers fall back to SSE2.
 * Work buffers are thread-local and grow-only (see ksw_gg2_avx2.c);
 * freed by ksw_extz2_avx2_cleanup(). */
#ifdef __AVX2__
#include <immintrin.h>

#define KSW_VLEN 32

static __thread uint8_t *ez_tls_mem, *ez_tls_mem2;
static __thread size_t ez_tls_mem_cap, ez_tls_mem2_cap;
static __thread int32_t *ez_tls_H;
static __thread size_t ez_tls_H_cap;
static __thread int *ez_tls_off;
static __thread size_t ez_tls_off_cap;
static __thread int8_t *ez_tls_matpad;
static __thread size_t ez_tls_matpad_cap;

void ksw_extz2_avx2_cleanup(void) {
	free(ez_tls_mem); ez_tls_mem = NULL; ez_tls_mem_cap = 0;
	free(ez_tls_mem2); ez_tls_mem2 = NULL; ez_tls_mem2_cap = 0;
	free(ez_tls_H); ez_tls_H = NULL; ez_tls_H_cap = 0;
	free(ez_tls_off); ez_tls_off = NULL; ez_tls_off_cap = 0;
	free(ez_tls_matpad); ez_tls_matpad = NULL; ez_tls_matpad_cap = 0;
}

static inline uint8_t *ez_tls_grow(uint8_t **buf, size_t *cap, size_t need) {
	if (need > *cap) { *buf = realloc(*buf, need); *cap = need; }
	return *buf;
}

/* Shift v left by one byte across the full 256-bit vector, inserting
 * carry_in's byte 0 at position 0; *carry_out receives v's byte 31 at
 * its byte 0. AVX2 byte shifts are 128-bit-lane local, so byte 16 is
 * repaired from byte 15 via permute4x64 (see ksw2_gg2_avx2.c). */
static inline __m256i ksw_shiftl1_epi8(__m256i v, __m256i carry_in,
                                       __m256i *carry_out, __m256i mask16,
                                       __m256i mask01) {
	__m256i s = _mm256_slli_si256(v, 1);
	__m256i t = _mm256_srli_si256(v, 15); /* lane0 byte0=v[15], lane1 byte0=v[31] */
	*carry_out = _mm256_permute4x64_epi64(t, _MM_SHUFFLE(0, 1, 3, 2)); /* byte0 <- v[31] */
	__m256i fix = _mm256_permute4x64_epi64(t, _MM_SHUFFLE(0, 0, 0, 0)); /* byte16 <- v[15] */
	s = _mm256_blendv_epi8(s, fix, mask16);
	return _mm256_or_si256(s, _mm256_and_si256(carry_in, mask01));
}

/* Gather 8 matrix bytes at epi32 indices and pack into bytes 0-7
 * (rest zero); same helper as in ksw2_gg2_avx2.c. */
static inline __m256i ksw_gather8_pack(const int8_t *mat, __m256i idx,
                                       __m256i shuf, __m256i maskA, __m256i mask07) {
	__m256i g = _mm256_i32gather_epi32((const int*)mat, idx, 1);
	__m256i sh = _mm256_shuffle_epi8(g, shuf);
	__m256i pk = _mm256_packus_epi16(sh, sh);
	pk = _mm256_and_si256(pk, maskA);
	__m256i pk2 = _mm256_permute4x64_epi64(pk, _MM_SHUFFLE(0,0,2,0));
	__m256i pg = _mm256_or_si256(pk, _mm256_srli_si256(pk2, 4));
	return _mm256_and_si256(pg, mask07);
}

void ksw_extz2_avx2(void *km, int qlen, const uint8_t *query, int tlen, const uint8_t *target, int8_t m, const int8_t *mat, int8_t q, int8_t e, int w, int zdrop, int end_bonus, int flag, ksw_extz_t *ez)
{
#define __dp_code_block1 \
	z = _mm256_add_epi8(_mm256_load_si256(&s[t]), qe2_); \
	xt1 = ksw_shiftl1_epi8(_mm256_load_si256(&x[t]), x1_, &x1_, mask16_, mask01_); \
	vt1 = ksw_shiftl1_epi8(_mm256_load_si256(&v[t]), v1_, &v1_, mask16_, mask01_); \
	a = _mm256_add_epi8(xt1, vt1); \
	ut = _mm256_load_si256(&u[t]); \
	b = _mm256_add_epi8(_mm256_load_si256(&y[t]), ut);

#define __dp_code_block2 \
	z = _mm256_max_epu8(z, b); \
	z = _mm256_min_epu8(z, max_sc_); \
	_mm256_store_si256(&u[t], _mm256_sub_epi8(z, vt1)); \
	_mm256_store_si256(&v[t], _mm256_sub_epi8(z, ut)); \
	z = _mm256_sub_epi8(z, q_); \
	a = _mm256_sub_epi8(a, z); \
	b = _mm256_sub_epi8(b, z);

	int r, t, qe = q + e, n_col_, *off = 0, *off_end = 0, tlen_, qlen_, last_st, last_en, wl, wr, max_sc, min_sc;
	int with_cigar = !(flag&KSW_EZ_SCORE_ONLY), approx_max = !!(flag&KSW_EZ_APPROX_MAX);
	int32_t *H = 0, H0 = 0, last_H0_t = 0;
	uint8_t *qr, *sf, *mem, *mem2 = 0;
	__m256i *u, *v, *x, *y, *s, *p = 0;
	__m256i q_, qe2_, zero_, flag1_, flag2_, flag8_, flag16_, sc_mch_, sc_mis_, sc_N_, m1_, max_sc_;
	__m256i mask01_, mask16_, shuf_, maskA_, mask07_, mq2_, mq3_, mvec_;
	static const int8_t mask01_bytes[KSW_VLEN] = { [0] = -1 };
	static const int8_t mask16_bytes[KSW_VLEN] = { [16] = -1 };
	static const int8_t shuf_bytes[KSW_VLEN] = {
		0,-128,4,-128,8,-128,12,-128, 0,-128,4,-128,8,-128,12,-128,
		0,-128,4,-128,8,-128,12,-128, 0,-128,4,-128,8,-128,12,-128
	};
	static const int8_t maskA_bytes[KSW_VLEN] = {
		-1,-1,-1,-1, 0,0,0,0, 0,0,0,0, 0,0,0,0,
		-1,-1,-1,-1, 0,0,0,0, 0,0,0,0, 0,0,0,0
	};
	static const int8_t mask07_bytes[KSW_VLEN] = {
		-1,-1,-1,-1,-1,-1,-1,-1, 0,0,0,0, 0,0,0,0,
		0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0
	};
	static const int8_t mq2_bytes[KSW_VLEN] = {
		0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,
		-1,-1,-1,-1,-1,-1,-1,-1, 0,0,0,0,0,0,0,0
	};
	static const int8_t mq3_bytes[KSW_VLEN] = {
		0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,
		0,0,0,0,0,0,0,0, -1,-1,-1,-1,-1,-1,-1,-1
	};

	ksw_reset_extz(ez);
	if (m <= 0 || qlen <= 0 || tlen <= 0) return;

	zero_   = _mm256_set1_epi8(0);
	q_      = _mm256_set1_epi8(q);
	qe2_    = _mm256_set1_epi8((q + e) * 2);
	flag1_  = _mm256_set1_epi8(1);
	flag2_  = _mm256_set1_epi8(2);
	flag8_  = _mm256_set1_epi8(0x08);
	flag16_ = _mm256_set1_epi8(0x10);
	sc_mch_ = _mm256_set1_epi8(mat[0]);
	sc_mis_ = _mm256_set1_epi8(mat[1]);
	sc_N_   = mat[m*m-1] == 0? _mm256_set1_epi8(-e) : _mm256_set1_epi8(mat[m*m-1]);
	m1_     = _mm256_set1_epi8(m - 1); // wildcard
	max_sc_ = _mm256_set1_epi8(mat[0] + (q + e) * 2);
	mask01_ = _mm256_load_si256((const __m256i*)mask01_bytes);
	mask16_ = _mm256_load_si256((const __m256i*)mask16_bytes);
	shuf_   = _mm256_load_si256((const __m256i*)shuf_bytes);
	maskA_  = _mm256_load_si256((const __m256i*)maskA_bytes);
	mask07_ = _mm256_load_si256((const __m256i*)mask07_bytes);
	mq2_    = _mm256_load_si256((const __m256i*)mq2_bytes);
	mq3_    = _mm256_load_si256((const __m256i*)mq3_bytes);
	mvec_   = _mm256_set1_epi32(m);
	const int gather_ok = (m <= 64);
	int8_t *matpad = NULL;
	if (gather_ok) {
		matpad = (int8_t*)ez_tls_grow((uint8_t**)&ez_tls_matpad, &ez_tls_matpad_cap,
		                              (size_t)m * (size_t)m + 4);
		memcpy(matpad, mat, (size_t)m * (size_t)m);
	}

	if (w < 0) w = tlen > qlen? tlen : qlen;
	wl = wr = w;
	tlen_ = (tlen + KSW_VLEN - 1) / KSW_VLEN;
	n_col_ = qlen < tlen? qlen : tlen;
	n_col_ = ((n_col_ < w + 1? n_col_ : w + 1) + KSW_VLEN - 1) / KSW_VLEN + 1;
	qlen_ = (qlen + KSW_VLEN - 1) / KSW_VLEN;
	for (t = 1, max_sc = mat[0], min_sc = mat[1]; t < m * m; ++t) {
		max_sc = max_sc > mat[t]? max_sc : mat[t];
		min_sc = min_sc < mat[t]? min_sc : mat[t];
	}
	if (-min_sc > 2 * (q + e)) return; // otherwise, we won't see any mismatches

	mem = ez_tls_grow(&ez_tls_mem, &ez_tls_mem_cap, (size_t)(tlen_ * 6 + qlen_ + 1) * KSW_VLEN);
	memset(mem, 0, (size_t)(tlen_ * 6 + qlen_ + 1) * KSW_VLEN); // zero-init like kcalloc
	u = (__m256i*)(((size_t)mem + KSW_VLEN - 1) >> 5 << 5); // 32-byte aligned
	v = u + tlen_, x = v + tlen_, y = x + tlen_, s = y + tlen_, sf = (uint8_t*)(s + tlen_), qr = sf + tlen_ * KSW_VLEN;
	if (!approx_max) {
		H = (int32_t*)ez_tls_grow((uint8_t**)&ez_tls_H, &ez_tls_H_cap, (size_t)tlen_ * KSW_VLEN * sizeof(int32_t));
		for (t = 0; t < tlen_ * KSW_VLEN; ++t) H[t] = KSW_NEG_INF;
	}
	if (with_cigar) {
		mem2 = ez_tls_grow(&ez_tls_mem2, &ez_tls_mem2_cap, ((size_t)(qlen + tlen - 1) * n_col_ + 1) * KSW_VLEN);
		p = (__m256i*)(((size_t)mem2 + KSW_VLEN - 1) >> 5 << 5);
		off = (int*)ez_tls_grow((uint8_t**)&ez_tls_off, &ez_tls_off_cap, (size_t)(qlen + tlen - 1) * sizeof(int) * 2);
		off_end = off + qlen + tlen - 1;
	}

	for (t = 0; t < qlen; ++t) qr[t] = query[qlen - 1 - t];
	memcpy(sf, target, tlen);

	for (r = 0, last_st = last_en = -1; r < qlen + tlen - 1; ++r) {
		int st = 0, en = tlen - 1, st0, en0, st_, en_;
		int8_t x1, v1;
		uint8_t *qrr = qr + (qlen - 1 - r), *u8 = (uint8_t*)u, *v8 = (uint8_t*)v;
		__m256i x1_, v1_;
		// find the boundaries
		if (st < r - qlen + 1) st = r - qlen + 1;
		if (en > r) en = r;
		if (st < (r-wr+1)>>1) st = (r-wr+1)>>1; // take the ceil
		if (en > (r+wl)>>1) en = (r+wl)>>1; // take the floor
		if (st > en) {
			ez->zdropped = 1;
			break;
		}
		st0 = st, en0 = en;
		st = st / KSW_VLEN * KSW_VLEN, en = (en + KSW_VLEN) / KSW_VLEN * KSW_VLEN - 1;
		// set boundary conditions
		if (st > 0) {
			if (st - 1 >= last_st && st - 1 <= last_en)
				x1 = ((uint8_t*)x)[st - 1], v1 = v8[st - 1]; // (r-1,s-1) calculated in the last round
			else x1 = v1 = 0; // not calculated; set to zeros
		} else x1 = 0, v1 = r? q : 0;
		if (en >= r) ((uint8_t*)y)[r] = 0, u8[r] = r? q : 0;
		// loop fission: set scores first
		if (!(flag & KSW_EZ_GENERIC_SC)) {
			for (t = st0; t <= en0; t += KSW_VLEN) {
				__m256i sq, stq, tmp, mask;
				sq = _mm256_loadu_si256((const __m256i*)&sf[t]);
				stq = _mm256_loadu_si256((const __m256i*)&qrr[t]);
				mask = _mm256_or_si256(_mm256_cmpeq_epi8(sq, m1_), _mm256_cmpeq_epi8(stq, m1_));
				tmp = _mm256_cmpeq_epi8(sq, stq);
#ifdef __SSE4_1__
				tmp = _mm256_blendv_epi8(sc_mis_, sc_mch_, tmp);
				tmp = _mm256_blendv_epi8(tmp,     sc_N_,   mask);
#else
				tmp = _mm256_or_si256(_mm256_andnot_si256(tmp,  sc_mis_), _mm256_and_si256(tmp,  sc_mch_));
				tmp = _mm256_or_si256(_mm256_andnot_si256(mask, tmp),     _mm256_and_si256(mask, sc_N_));
#endif
				_mm256_storeu_si256((__m256i*)((uint8_t*)s + t), tmp);
			}
		} else if (gather_ok) {
			int c0 = (st0 + KSW_VLEN - 1) / KSW_VLEN;
			int c1 = (en0 + 1) / KSW_VLEN; // exclusive
			for (t = c0; t < c1; ++t) {
				const uint8_t *tp = sf + (size_t)t * KSW_VLEN;
				const uint8_t *qp = qrr + (size_t)t * KSW_VLEN;
				__m256i acc = zero_;
				for (int g = 0; g < 4; ++g) {
					__m256i tv = _mm256_cvtepu8_epi32(_mm_loadl_epi64((const __m128i*)(tp + g * 8)));
					__m256i qv = _mm256_cvtepu8_epi32(_mm_loadl_epi64((const __m128i*)(qp + g * 8)));
					__m256i idx = _mm256_add_epi32(_mm256_mullo_epi32(tv, mvec_), qv);
					__m256i pg = ksw_gather8_pack(matpad, idx, shuf_, maskA_, mask07_);
					if (g == 0) acc = _mm256_or_si256(acc, pg);
					else if (g == 1) acc = _mm256_or_si256(acc, _mm256_slli_si256(pg, 8));
					else if (g == 2) acc = _mm256_or_si256(acc, _mm256_and_si256(_mm256_permute4x64_epi64(pg, _MM_SHUFFLE(0,0,0,0)), mq2_));
					else acc = _mm256_or_si256(acc, _mm256_and_si256(_mm256_permute4x64_epi64(pg, _MM_SHUFFLE(0,0,0,0)), mq3_));
				}
				_mm256_store_si256(&s[t], acc);
			}
			int head_end = c0 * KSW_VLEN;
			if (head_end > en0 + 1) head_end = en0 + 1;
			for (t = st0; t < head_end; ++t)
				((uint8_t*)s)[t] = mat[sf[t] * m + qrr[t]];
			int tail_st = c1 * KSW_VLEN;
			if (tail_st < st0) tail_st = st0;
			for (t = tail_st; t <= en0; ++t)
				((uint8_t*)s)[t] = mat[sf[t] * m + qrr[t]];
		} else {
			for (t = st0; t <= en0; ++t)
				((uint8_t*)s)[t] = mat[sf[t] * m + qrr[t]];
		}
		// core loop
		x1_ = _mm256_setr_epi32((uint8_t)x1, 0, 0, 0, 0, 0, 0, 0);
		v1_ = _mm256_setr_epi32((uint8_t)v1, 0, 0, 0, 0, 0, 0, 0);
		st_ = st / KSW_VLEN, en_ = en / KSW_VLEN;
		assert(en_ - st_ + 1 <= n_col_);
		if (!with_cigar) { // score only
			for (t = st_; t <= en_; ++t) {
				__m256i z, a, b, xt1, vt1, ut;
				__dp_code_block1;
#ifdef __SSE4_1__
				z = _mm256_max_epi8(z, a);
#else
				z = _mm256_and_si256(z, _mm256_cmpgt_epi8(z, zero_));
				z = _mm256_max_epu8(z, a);
#endif
				__dp_code_block2;
#ifdef __SSE4_1__
				_mm256_store_si256(&x[t], _mm256_max_epi8(a, zero_));
				_mm256_store_si256(&y[t], _mm256_max_epi8(b, zero_));
#else
				__m256i tmp;
				tmp = _mm256_cmpgt_epi8(a, zero_);
				_mm256_store_si256(&x[t], _mm256_and_si256(a, tmp));
				tmp = _mm256_cmpgt_epi8(b, zero_);
				_mm256_store_si256(&y[t], _mm256_and_si256(b, tmp));
#endif
			}
		} else if (!(flag&KSW_EZ_RIGHT)) { // gap left-alignment
			__m256i *pr = p + (size_t)r * n_col_ - st_;
			off[r] = st, off_end[r] = en;
			for (t = st_; t <= en_; ++t) {
				__m256i d, z, a, b, xt1, vt1, ut, tmp;
				__dp_code_block1;
				d = _mm256_and_si256(_mm256_cmpgt_epi8(a, z), flag1_);
#ifdef __SSE4_1__
				z = _mm256_max_epi8(z, a);
				tmp = _mm256_cmpgt_epi8(b, z);
				d = _mm256_blendv_epi8(d, flag2_, tmp);
#else
				z = _mm256_and_si256(z, _mm256_cmpgt_epi8(z, zero_));
				z = _mm256_max_epu8(z, a);
				tmp = _mm256_cmpgt_epi8(b, z);
				d = _mm256_or_si256(_mm256_andnot_si256(tmp, d), _mm256_and_si256(tmp, flag2_));
#endif
				__dp_code_block2;
				tmp = _mm256_cmpgt_epi8(a, zero_);
				_mm256_store_si256(&x[t], _mm256_and_si256(tmp, a));
				d = _mm256_or_si256(d, _mm256_and_si256(tmp, flag8_));
				tmp = _mm256_cmpgt_epi8(b, zero_);
				_mm256_store_si256(&y[t], _mm256_and_si256(tmp, b));
				d = _mm256_or_si256(d, _mm256_and_si256(tmp, flag16_));
				_mm256_store_si256(&pr[t], d);
			}
		} else { // gap right-alignment
			__m256i *pr = p + (size_t)r * n_col_ - st_;
			off[r] = st, off_end[r] = en;
			for (t = st_; t <= en_; ++t) {
				__m256i d, z, a, b, xt1, vt1, ut, tmp;
				__dp_code_block1;
				d = _mm256_andnot_si256(_mm256_cmpgt_epi8(z, a), flag1_);
#ifdef __SSE4_1__
				z = _mm256_max_epi8(z, a);
				tmp = _mm256_cmpgt_epi8(z, b);
				d = _mm256_blendv_epi8(flag2_, d, tmp);
#else
				z = _mm256_and_si256(z, _mm256_cmpgt_epi8(z, zero_));
				z = _mm256_max_epu8(z, a);
				tmp = _mm256_cmpgt_epi8(z, b);
				d = _mm256_or_si256(_mm256_andnot_si256(tmp, flag2_), _mm256_and_si256(tmp, d));
#endif
				__dp_code_block2;
				tmp = _mm256_cmpgt_epi8(zero_, a);
				_mm256_store_si256(&x[t], _mm256_andnot_si256(tmp, a));
				d = _mm256_or_si256(d, _mm256_andnot_si256(tmp, flag8_));
				tmp = _mm256_cmpgt_epi8(zero_, b);
				_mm256_store_si256(&y[t], _mm256_andnot_si256(tmp, b));
				d = _mm256_or_si256(d, _mm256_andnot_si256(tmp, flag16_));
				_mm256_store_si256(&pr[t], d);
			}
		}
		if (!approx_max) { // find the exact max with a 32-bit score array
			int32_t max_H, max_t;
			if (r > 0) {
				int32_t HH[8], tt[8], en1 = st0 + (en0 - st0) / 8 * 8, i;
				__m256i max_H_, max_t_, qe_;
				max_H = H[en0] = en0 > 0? H[en0-1] + u8[en0] - qe : H[en0] + v8[en0] - qe;
				max_t = en0;
				max_H_ = _mm256_set1_epi32(max_H);
				max_t_ = _mm256_set1_epi32(max_t);
				qe_    = _mm256_set1_epi32(q + e);
				for (t = st0; t < en1; t += 8) {
					__m256i H1, tmp, t_;
					H1 = _mm256_loadu_si256((const __m256i*)&H[t]);
					t_ = _mm256_setr_epi32(v8[t], v8[t+1], v8[t+2], v8[t+3],
					                       v8[t+4], v8[t+5], v8[t+6], v8[t+7]);
					H1 = _mm256_add_epi32(H1, t_);
					H1 = _mm256_sub_epi32(H1, qe_);
					_mm256_storeu_si256((__m256i*)&H[t], H1);
					t_ = _mm256_set1_epi32(t);
					tmp = _mm256_cmpgt_epi32(H1, max_H_);
#ifdef __SSE4_1__
					max_H_ = _mm256_blendv_epi8(max_H_, H1, tmp);
					max_t_ = _mm256_blendv_epi8(max_t_, t_, tmp);
#else
					max_H_ = _mm256_or_si256(_mm256_and_si256(tmp, H1), _mm256_andnot_si256(tmp, max_H_));
					max_t_ = _mm256_or_si256(_mm256_and_si256(tmp, t_), _mm256_andnot_si256(tmp, max_t_));
#endif
				}
				_mm256_storeu_si256((__m256i*)HH, max_H_);
				_mm256_storeu_si256((__m256i*)tt, max_t_);
				for (i = 0; i < 8; ++i)
					if (max_H < HH[i]) max_H = HH[i], max_t = tt[i] + i;
				for (; t < en0; ++t) {
					H[t] += (int32_t)v8[t] - qe;
					if (H[t] > max_H)
						max_H = H[t], max_t = t;
				}
			} else H[0] = v8[0] - qe - qe, max_H = H[0], max_t = 0;
			if (en0 == tlen - 1 && H[en0] > ez->mte)
				ez->mte = H[en0], ez->mte_q = r - en;
			if (r - st0 == qlen - 1 && H[st0] > ez->mqe)
				ez->mqe = H[st0], ez->mqe_t = st0;
			if (ksw_apply_zdrop(ez, 1, max_H, r, max_t, zdrop, e)) break;
			if (r == qlen + tlen - 2 && en0 == tlen - 1)
				ez->score = H[tlen - 1];
		} else {
			if (r > 0) {
				if (last_H0_t >= st0 && last_H0_t <= en0 && last_H0_t + 1 >= st0 && last_H0_t + 1 <= en0) {
					int32_t d0 = v8[last_H0_t] - qe;
					int32_t d1 = u8[last_H0_t + 1] - qe;
					if (d0 > d1) H0 += d0;
					else H0 += d1, ++last_H0_t;
				} else if (last_H0_t >= st0 && last_H0_t <= en0) {
					H0 += v8[last_H0_t] - qe;
				} else {
					++last_H0_t, H0 += u8[last_H0_t] - qe;
				}
				if ((flag & KSW_EZ_APPROX_DROP) && ksw_apply_zdrop(ez, 1, H0, r, last_H0_t, zdrop, e)) break;
			} else H0 = v8[0] - qe - qe, last_H0_t = 0;
			if (r == qlen + tlen - 2 && en0 == tlen - 1)
				ez->score = H0;
		}
		last_st = st, last_en = en;
	}
	if (with_cigar) { // backtrack
		int rev_cigar = !!(flag & KSW_EZ_REV_CIGAR);
		if (!ez->zdropped && !(flag&KSW_EZ_EXTZ_ONLY)) {
			ksw_backtrack(km, 1, rev_cigar, 0, (uint8_t*)p, off, off_end, n_col_*KSW_VLEN, tlen-1, qlen-1, &ez->m_cigar, &ez->n_cigar, &ez->cigar);
		} else if (!ez->zdropped && (flag&KSW_EZ_EXTZ_ONLY) && ez->mqe + end_bonus > (int)ez->max) {
			ez->reach_end = 1;
			ksw_backtrack(km, 1, rev_cigar, 0, (uint8_t*)p, off, off_end, n_col_*KSW_VLEN, ez->mqe_t, qlen-1, &ez->m_cigar, &ez->n_cigar, &ez->cigar);
		} else if (ez->max_t >= 0 && ez->max_q >= 0) {
			ksw_backtrack(km, 1, rev_cigar, 0, (uint8_t*)p, off, off_end, n_col_*KSW_VLEN, ez->max_t, ez->max_q, &ez->m_cigar, &ez->n_cigar, &ez->cigar);
		}
	}
}

#else // !__AVX2__

void ksw_extz2_avx2(void *km, int qlen, const uint8_t *query, int tlen, const uint8_t *target, int8_t m, const int8_t *mat, int8_t q, int8_t e, int w, int zdrop, int end_bonus, int flag, ksw_extz_t *ez)
{
	(void)km; (void)qlen; (void)query; (void)tlen; (void)target; (void)m; (void)mat;
	(void)q; (void)e; (void)w; (void)zdrop; (void)end_bonus; (void)flag;
	ksw_reset_extz(ez);
}

void ksw_extz2_avx2_cleanup(void) {}

#endif // __AVX2__
