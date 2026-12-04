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

static inline v4 limited(v4 adjacent, v4 center, v4 difference, v4 beta)
{
    const v4 neighbor_signs = abs4(sign4(1., adjacent) + sign4(1., center));
    const v4 neighbor_limit = neighbor_signs * (beta * abs4(adjacent));
    const v4 target_limit = abs4(difference *
                                 (sign4(0.5, difference) + sign4(0.5, center)));
    return _mm256_min_pd(_mm256_min_pd(abs4(center), neighbor_limit), target_limit);
}

static inline void reconstruct(v4 a, v4 b, v4 c, v4 d, v4 target,
                               v4 base_left, v4 base_right, v4 beta,
                               v4 *left, v4 *right)
{
    const v4 center = c - b;
    const v4 center_sign = sign4(1., center);
    *left = base_left + center_sign * limited(b - a, center, target - base_left, beta);
    *right = base_right - center_sign * limited(d - c, center, base_right - target, beta);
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

void cube_yy_pdm2(int ni, int nj, int ld, int ld0, double pdmb,
                  const double *f, const double *f0, double *q00,
                  double *q01, double *q10, double *q11)
{
    const v4 beta = _mm256_set1_pd(pdmb);
    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i < ni; i += 4) {
            const int remaining = ni - i;
            const __m256i lanes = _mm256_set_epi64x(remaining > 3 ? -1 : 0, remaining > 2 ? -1 : 0,
                                                    remaining > 1 ? -1 : 0, -1);
            const size_t at = (size_t)j * ld + i;
            const double *r0 = f0 + (size_t)j * ld0 + i;
            const double *r1 = r0 + ld0;
            const double *r2 = r1 + ld0;
            const double *r3 = r2 + ld0;
            const v4 target = read4(f + at, lanes);
            const v4 x11 = read4(r1 + 1, lanes), x21 = read4(r1 + 2, lanes);
            const v4 x12 = read4(r2 + 1, lanes), x22 = read4(r2 + 2, lanes);
            v4 left_low, right_low, left_high, right_high;
            reconstruct(read4(r1, lanes), x11, x21, read4(r1 + 3, lanes),
                        target, x11, x21, beta, &left_low, &right_low);
            reconstruct(read4(r2, lanes), x12, x22, read4(r2 + 3, lanes),
                        target, x12, x22, beta, &left_high, &right_high);
            v4 result00, result01, result10, result11;
            reconstruct(read4(r0 + 1, lanes), x11, x12, read4(r3 + 1, lanes),
                        target, left_low, left_high, beta, &result00, &result01);
            reconstruct(read4(r0 + 2, lanes), x21, x22, read4(r3 + 2, lanes),
                        target, right_low, right_high, beta, &result10, &result11);
            write4(q00 + at, lanes, result00);
            write4(q01 + at, lanes, result01);
            write4(q10 + at, lanes, result10);
            write4(q11 + at, lanes, result11);
        }
    }
}
