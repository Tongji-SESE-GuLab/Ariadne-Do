// GNU vector-function ABI adapter for glibc on x86-64.
// Rust owns tiling, crystallographic operators, accumulation and derivatives.
// Built only with the optional libmvec feature. The caller checks AVX2/FMA.
#include <immintrin.h>
#include <math.h>
#include <stddef.h>
extern __m256d _ZGVdN4v_sin(__m256d);
extern __m256d _ZGVdN4v_cos(__m256d);
extern __m256d _ZGVdN4v_exp(__m256d);

void ad_exp_sincos(const double *restrict angle, const double *restrict exponent,
                   double *restrict sn, double *restrict cs, double *restrict decay, size_t n) {
    size_t i = 0;
    for (; i + 4 <= n; i += 4) {
        const __m256d phi = _mm256_loadu_pd(angle+i);
        _mm256_storeu_pd(sn+i, _ZGVdN4v_sin(phi));
        _mm256_storeu_pd(cs+i, _ZGVdN4v_cos(phi));
        _mm256_storeu_pd(decay+i, _ZGVdN4v_exp(_mm256_loadu_pd(exponent+i)));
    }
    for (; i < n; ++i) {
        sn[i] = sin(angle[i]);
        cs[i] = cos(angle[i]);
        decay[i] = exp(exponent[i]);
    }
}
