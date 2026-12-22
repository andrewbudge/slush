#include <stdio.h> // for debugging only
#include "ksw2.h"

/* AVX2 port of ksw_gg2_sse (deps/ksw2_gg2_sse.c): identical per-cell
 * epi8 arithmetic, 32 target cells per vector instead of 16. The
 * TU is compiled with -mavx2 on x86 only (see Makefile); elsewhere
 * this stub returns "unavailable" and callers fall back to SSE2. */
#ifdef __AVX2__
#include <immintrin.h>
#include <string.h>

#define KSW_VLEN 32

/* Thread-local reusable work buffers (same rationale as in
 * ksw2_gg2_sse.c): grow-only, u/v/x/y/s arena re-zeroed per call,
 * p/qr/off fully overwritten. Freed by ksw_gg2_avx2_cleanup(). */
static __thread uint8_t *gg2_tls_mem, *gg2_tls_qr, *gg2_tls_mem2;
static __thread size_t gg2_tls_mem_cap, gg2_tls_qr_cap, gg2_tls_mem2_cap;
static __thread int *gg2_tls_off;
static __thread size_t gg2_tls_off_cap;
static __thread int8_t *gg2_tls_matpad;
static __thread size_t gg2_tls_matpad_cap;

void ksw_gg2_avx2_cleanup(void) {
	free(gg2_tls_mem); gg2_tls_mem = NULL; gg2_tls_mem_cap = 0;
	free(gg2_tls_qr); gg2_tls_qr = NULL; gg2_tls_qr_cap = 0;
	free(gg2_tls_mem2); gg2_tls_mem2 = NULL; gg2_tls_mem2_cap = 0;
	free(gg2_tls_off); gg2_tls_off = NULL; gg2_tls_off_cap = 0;
	free(gg2_tls_matpad); gg2_tls_matpad = NULL; gg2_tls_matpad_cap = 0;
}

static inline uint8_t *gg2_tls_grow(uint8_t **buf, size_t *cap, size_t need) {
	if (need > *cap) { *buf = realloc(*buf, need); *cap = need; }
	return *buf;
}

/* Gather 8 matrix bytes at epi32 indices and pack them into bytes
 * 0-7 of the result (rest zero): gather loads a dword per index and
 * only its low byte is used (the matrix copy is padded by 4 bytes so
 * the last index's dword stays in bounds). all-ones epi8 lanes in
 * the shuffle index zero the gaps, turning the gathered low bytes
 * into epi16 values for packus. */
static inline __m256i ksw_gather8_pack(const int8_t *mat, __m256i idx,
                                       __m256i shuf, __m256i maskA, __m256i mask07) {
	__m256i g = _mm256_i32gather_epi32((const int*)mat, idx, 1);
	__m256i sh = _mm256_shuffle_epi8(g, shuf);
	__m256i pk = _mm256_packus_epi16(sh, sh);
	/* pk: lane0 bytes0-3 = cells0-3, lane1 bytes16-19 = cells4-7 */
	pk = _mm256_and_si256(pk, maskA);
	__m256i pk2 = _mm256_permute4x64_epi64(pk, _MM_SHUFFLE(0,0,2,0)); /* q1 <- q2 */
	__m256i pg = _mm256_or_si256(pk, _mm256_srli_si256(pk2, 4)); /* bytes4-7 = cells4-7 */
	return _mm256_and_si256(pg, mask07);
}

/* The x/v "shift left by one byte" step is done with an unaligned
 * load from one byte before the chunk (see core loop): byte 0 then
 * holds the previous chunk's byte 31 for free, instead of AVX2's
 * lane-local byte shifts plus permute/blend repair. Only the first
 * chunk of each anti-diagonal needs its byte 0 replaced by the
 * boundary carry (x1_/v1_), via a mask01 blend. */

int ksw_gg2_avx2(void *km, int qlen, const uint8_t *query, int tlen, const uint8_t *target, int8_t m, const int8_t *mat, int8_t q, int8_t e, int w, int *m_cigar_, int *n_cigar_, uint32_t **cigar_)
{
	int r, t, n_col, n_col_, *off, tlen_, last_st, last_en, H0 = 0, last_H0_t = 0;
	uint8_t *qr, *mem, *mem2;
	__m256i *u, *v, *x, *y, *s, *p;
	__m256i q_, qe2_, zero_, flag1_, flag2_, flag8_, flag16_, mask01_, sc_mch_, sc_mis_;
	__m256i shuf_, maskA_, mask07_, mq2_, mq3_, mvec_;
	static const int8_t mask01_bytes[KSW_VLEN] = { [0] = -1 };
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
	/* Match/mismatch matrix (slush nucleotide): when mat is exactly
	 * this pattern the score fill is a cmpeq/blendv instead of a
	 * scalar gather. Verified byte-for-byte, so generic callers are
	 * unaffected. */
	static const int8_t nt_mat_pat[25] = {
		2,-3,-3,-3,0,  -3,2,-3,-3,0,  -3,-3,2,-3,0,  -3,-3,-3,2,0,  0,0,0,0,0
	};
	const int nt_fast = (m == 5 && memcmp(mat, nt_mat_pat, sizeof nt_mat_pat) == 0);

	zero_   = _mm256_set1_epi8(0);
	q_      = _mm256_set1_epi8(q);
	qe2_    = _mm256_set1_epi8((q + e) * 2);
	flag1_  = _mm256_set1_epi8(1);
	flag2_  = _mm256_set1_epi8(2);
	flag8_  = _mm256_set1_epi8(0x08);
	flag16_ = _mm256_set1_epi8(0x10);
	mask01_ = _mm256_load_si256((const __m256i*)mask01_bytes);
	sc_mch_ = _mm256_set1_epi8(mat[0]);
	sc_mis_ = _mm256_set1_epi8(mat[1]);
	shuf_  = _mm256_load_si256((const __m256i*)shuf_bytes);
	maskA_ = _mm256_load_si256((const __m256i*)maskA_bytes);
	mask07_ = _mm256_load_si256((const __m256i*)mask07_bytes);
	mq2_   = _mm256_load_si256((const __m256i*)mq2_bytes);
	mq3_   = _mm256_load_si256((const __m256i*)mq3_bytes);
	mvec_  = _mm256_set1_epi32(m);
	/* Padded matrix copy for gather fills (generic matrices only). */
	const int gather_ok = (!nt_fast && m > 0 && m <= 64);
	int8_t *matpad = NULL;
	if (gather_ok) {
		matpad = (int8_t*)gg2_tls_grow((uint8_t**)&gg2_tls_matpad, &gg2_tls_matpad_cap,
		                               (size_t)m * (size_t)m + 4);
		memcpy(matpad, mat, (size_t)m * (size_t)m);
	}

	if (w < 0) w = tlen > qlen? tlen : qlen;
	n_col = w + 1 < tlen? w + 1 : tlen; // number of columns in the backtrack matrix
	tlen_ = (tlen + KSW_VLEN - 1) / KSW_VLEN;
	n_col_ = (n_col + KSW_VLEN - 1) / KSW_VLEN + 1;
	n_col = n_col_ * KSW_VLEN;

	mem = gg2_tls_grow(&gg2_tls_mem, &gg2_tls_mem_cap, (size_t)(tlen_ * 5 + 1) * KSW_VLEN);
	memset(mem, 0, (size_t)(tlen_ * 5 + 1) * KSW_VLEN); // zero-init like kcalloc
	u = (__m256i*)(((size_t)mem + KSW_VLEN - 1) >> 5 << 5); // 32-byte aligned
	v = u + tlen_, x = v + tlen_, y = x + tlen_, s = y + tlen_;
	qr = gg2_tls_grow(&gg2_tls_qr, &gg2_tls_qr_cap, qlen);
	mem2 = gg2_tls_grow(&gg2_tls_mem2, &gg2_tls_mem2_cap, ((size_t)(qlen + tlen - 1) * n_col_ + 1) * KSW_VLEN);
	p = (__m256i*)(((size_t)mem2 + KSW_VLEN - 1) >> 5 << 5);
	off = (int*)gg2_tls_grow((uint8_t**)&gg2_tls_off, &gg2_tls_off_cap,
	                         (size_t)(qlen + tlen - 1) * sizeof(int));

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
		if (nt_fast) {
			/* Vector fill for full interior chunks only: chunk loads
			 * stay within [st0, en0] (hence within the target/qr
			 * allocations); the padded edges go through the scalar
			 * loop below. Chunk c covers t in [32c, 32c+31]. */
			int c0 = (st0 + KSW_VLEN - 1) / KSW_VLEN;
			int c1 = (en0 + 1) / KSW_VLEN; // exclusive
			const uint8_t *qrr = qr + (qlen - 1 - r);
			for (t = c0; t < c1; ++t) {
				__m256i tv = _mm256_loadu_si256((const __m256i*)(target + (size_t)t * KSW_VLEN));
				__m256i qv = _mm256_loadu_si256((const __m256i*)(qrr + (size_t)t * KSW_VLEN));
				__m256i eq = _mm256_cmpeq_epi8(tv, qv);
				_mm256_store_si256(&s[t], _mm256_blendv_epi8(sc_mis_, sc_mch_, eq));
			}
			int head_end = c0 * KSW_VLEN;
			if (head_end > en0 + 1) head_end = en0 + 1;
			for (t = st0; t < head_end; ++t)
				((uint8_t*)s)[t] = mat[target[t] * m + qr[t + qlen - 1 - r]];
			int tail_st = c1 * KSW_VLEN;
			if (tail_st < st0) tail_st = st0;
			for (t = tail_st; t <= en0; ++t)
				((uint8_t*)s)[t] = mat[target[t] * m + qr[t + qlen - 1 - r]];
		} else if (gather_ok) {
			/* Gather fill for full interior chunks (same bounds
			 * argument as the nt path); edges scalar. */
			int c0 = (st0 + KSW_VLEN - 1) / KSW_VLEN;
			int c1 = (en0 + 1) / KSW_VLEN; // exclusive
			const uint8_t *qrr = qr + (qlen - 1 - r);
			for (t = c0; t < c1; ++t) {
				const uint8_t *tp = target + (size_t)t * KSW_VLEN;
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
				((uint8_t*)s)[t] = mat[target[t] * m + qr[t + qlen - 1 - r]];
			int tail_st = c1 * KSW_VLEN;
			if (tail_st < st0) tail_st = st0;
			for (t = tail_st; t <= en0; ++t)
				((uint8_t*)s)[t] = mat[target[t] * m + qr[t + qlen - 1 - r]];
		} else {
			for (t = st0; t <= en0; ++t)
				((uint8_t*)s)[t] = mat[target[t] * m + qr[t + qlen - 1 - r]];
		}
		// core loop
		x1_ = _mm256_setr_epi32((uint8_t)x1, 0, 0, 0, 0, 0, 0, 0);
		v1_ = _mm256_setr_epi32((uint8_t)v1, 0, 0, 0, 0, 0, 0, 0);
		st_ = st >> 5, en_ = en >> 5;
		pr = p + (size_t)r * n_col_ - st_;
		__m256i xt1 = _mm256_loadu_si256((const __m256i*)((uint8_t*)&x[st_] - 1));
		xt1 = _mm256_blendv_epi8(xt1, x1_, mask01_);
		__m256i vt1 = _mm256_loadu_si256((const __m256i*)((uint8_t*)&v[st_] - 1));
		vt1 = _mm256_blendv_epi8(vt1, v1_, mask01_);
		for (t = st_; t <= en_; ++t) {
			__m256i d, z, a, b, ut, tmp;

			z = _mm256_add_epi8(_mm256_load_si256(&s[t]), qe2_);

			/* xt1/vt1 hold x[r-1][t-1..t+30] / v[r-1][t-1..t+30],
			 * loaded unaligned from one byte before chunk t (byte 0
			 * is the previous chunk's byte 31). The load for chunk
			 * t+1 must happen before this iteration stores x[t]/v[t]
			 * (which would overwrite its byte 0 with the new row's
			 * value), hence the pipeline: xt1/vt1 are preloaded for
			 * st_ before the loop and refreshed at the top. Only the
			 * first chunk needs byte 0 replaced by the boundary
			 * carry x1_/v1_ (for st_ == 0 the preload reads the last
			 * byte of the preceding array in the same allocation,
			 * likewise replaced). */
			__m256i nxt_x = zero_, nxt_v = zero_;
			if (t < en_) {
				nxt_x = _mm256_loadu_si256((const __m256i*)((uint8_t*)&x[t + 1] - 1));
				nxt_v = _mm256_loadu_si256((const __m256i*)((uint8_t*)&v[t + 1] - 1));
			}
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
			xt1 = nxt_x; vt1 = nxt_v;
		}
		if (r > 0) {
			if (last_H0_t >= st0 && last_H0_t <= en0)
				H0 += ((uint8_t*)v)[last_H0_t] - (q + e);
			else ++last_H0_t, H0 += ((uint8_t*)u)[last_H0_t] - (q + e);
		} else H0 = ((uint8_t*)v)[0] - 2 * (q + e), last_H0_t = 0;
		last_st = st, last_en = en;
	}
	ksw_backtrack(km, 1, 0, 0, (uint8_t*)p, off, 0, n_col, tlen-1, qlen-1, m_cigar_, n_cigar_, cigar_);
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

void ksw_gg2_avx2_cleanup(void) {}

#endif // __AVX2__
