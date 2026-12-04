#include <immintrin.h>
#include <stddef.h>

typedef __m256d v4;

static inline v4 abs4(v4 x)
{
    return _mm256_andnot_pd(_mm256_set1_pd(-0.0), x);
}

static inline v4 sign4(double magnitude, v4 x)
{
    const v4 sign = _mm256_and_pd(_mm256_set1_pd(-0.0), x);
    return _mm256_or_pd(_mm256_set1_pd(magnitude), sign);
}

static inline v4 read4(const double *p, __m256i mask)
{
    if (_mm256_movemask_pd(_mm256_castsi256_pd(mask)) == 15) return _mm256_loadu_pd(p);
    return _mm256_maskload_pd(p, mask);
}

static inline void write4(double *p, __m256i mask, v4 v)
{
    if (_mm256_movemask_pd(_mm256_castsi256_pd(mask)) == 15) _mm256_storeu_pd(p, v);
    else _mm256_maskstore_pd(p, mask, v);
}

void cube_yy_pdm(int ni, int nj, int ld, int ld0, double pdmb,
                 const double *f, const double *f0, double *right, double *left)
{
    const v4 beta = _mm256_set1_pd(pdmb);
    const v4 zero = _mm256_setzero_pd();
    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i < ni; i += 4) {
            const int remaining = ni - i;
            const __m256i lanes = _mm256_set_epi64x(remaining > 3 ? -1 : 0, remaining > 2 ? -1 : 0,
                                                    remaining > 1 ? -1 : 0, -1);
            const size_t at = (size_t)j * ld + i;
            const double *row = f0 + (size_t)j * ld0 + i;
            const v4 target = read4(f + at, lanes);
            const v4 lo = read4(row + 1, lanes), hi = read4(row + 2, lanes);
            const v4 d0 = beta * (lo - read4(row, lanes));
            const v4 d1 = beta * (hi - lo);
            const v4 d2 = beta * (read4(row + 3, lanes) - hi);
            const v4 center = sign4(1., d1);
            const v4 left_limit = abs4(sign4(1., d0) + center) * abs4(d0);
            const v4 right_limit = abs4(center + sign4(1., d2)) * abs4(d2);
            write4(left + at, lanes, target - center * _mm256_max_pd(abs4(target - lo) - left_limit, zero));
            write4(right + at, lanes, target + center * _mm256_max_pd(abs4(hi - target) - right_limit, zero));
        }
    }
}
