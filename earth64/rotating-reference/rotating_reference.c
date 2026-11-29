/* Store coefficients in contiguous blocks and preserve their FP64 words.
 * The paired evaluator skips positive-zero columns under its FPCR and
 * weight guards. It keeps the original FP64 order for the other terms.
 * The single-epoch evaluator retains the zero multiply and add.
 * Both evaluators use separate FP64 multiply and add operations. */
#define _POSIX_C_SOURCE 200112L
#include <arm_neon.h>
#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <fenv.h>
#include <float.h>
extern int __real_cube_yy_direct_reference_evaluate(int,const double*,const int*,const double*,double*);
_Static_assert(sizeof(double)==8&&sizeof(float)==4&&FLT_RADIX==2&&FLT_MANT_DIG==24&&DBL_MANT_DIG==53&&DBL_MAX_EXP==1024,"IEEE64/IEEE32 storage ABI");
#define ZERO_ROW UINT32_C(0x80000000)
#define ALL_COLUMNS UINT32_C(0x1fffff)
typedef struct {uint32_t small,zero;size_t offset;} block;
typedef struct {const double *key;const int *active;int count,ready,disabled;size_t blocks,bytes;block *b;unsigned char *data;} plan;
static plan cache[4];static int cleanup_registered;
static uint64_t word(double a){uint64_t x;memcpy(&x,&a,8);return x;}
/* Return an EXACT normal IEEE32 representation, or signed zero only.
 * Subnormals use FP64 so the result cannot depend on DAZ/FTZ modes. */
static int encode32(uint64_t x,uint32_t *f){
 uint64_t magnitude=x&UINT64_C(0x7fffffffffffffff);unsigned e=(unsigned)((x>>52)&2047u);
 if(!magnitude){*f=(uint32_t)(x>>32)&0x80000000u;return 1;}
 if(e<897u||e>1150u||(x&UINT64_C(0x1fffffff)))return 0;
 *f=((uint32_t)(x>>32)&0x80000000u)|((e-896u)<<23)|(uint32_t)((x&UINT64_C(0xfffffffffffff))>>29);
 uint64_t back=((uint64_t)(*f&0x80000000u)<<32)|((uint64_t)((*f>>23)&255u)+896u)<<52|((uint64_t)(*f&0x7fffffu)<<29);
 return back==x;
}
static void cleanup(void){for(int i=0;i<4;++i){free(cache[i].b);free(cache[i].data);}}
static int prepare(plan *p,int count,const double *a,const int *active){
 p->key=a;p->active=active;p->count=count;p->ready=1;p->disabled=1;
 size_t blocks=(size_t)(count+7)/8,bytes=0,old_read=0;block *bp=calloc(blocks,sizeof(*bp));
 if(!bp)return 1;
 uint64_t small_words=0,zero_words=0,large_words=0;
 for(size_t bi=0;bi<blocks;++bi){
  bp[bi].offset=bytes;
  if(!active[bi/4])continue;
  old_read+=8*21*8;
  for(int k=0;k<21;++k){int small=1,zero=1;
   for(int lane=0;lane<8;++lane){
    uint64_t w=word(a[((bi/4)*21+(size_t)k)*32+(bi%4)*8+(size_t)lane]);uint32_t f;
    if(((w>>52)&2047u)==2047u||(w&UINT64_C(0x7fffffffffffffff))>UINT64_C(0x7830000000000000)){free(bp);return 1;}
    if(w!=0)zero=0;
    if(!encode32(w,&f))small=0;
   }
   if(zero){bp[bi].zero|=1u<<k;zero_words+=8;}
   else if(small){bp[bi].small|=1u<<k;bytes+=32;small_words+=8;}
   else{bytes+=64;large_words+=8;}
  }
 }
 if(bytes+blocks*sizeof(*bp)>=old_read){
  fprintf(stdout,"CONTIGUOUS_LOSSLESS_FALLBACK count=%d source_read_B=%zu encoded_B=%zu descriptor_B=%zu reason=no_reduction\n",count,old_read,bytes,blocks*sizeof(*bp));free(bp);return 1;
 }
 unsigned char *data=NULL;if(posix_memalign((void**)&data,64,bytes)){free(bp);return 1;}
 for(size_t bi=0;bi<blocks;++bi){
  if(!active[bi/4])continue;size_t offset=bp[bi].offset;
  for(int k=0;k<21;++k){
   if(bp[bi].zero&(1u<<k))continue;
   if(bp[bi].small&(1u<<k)){
    for(int lane=0;lane<8;++lane){uint32_t f;if(!encode32(word(a[((bi/4)*21+(size_t)k)*32+(bi%4)*8+(size_t)lane]),&f)){free(bp);free(data);return 1;}memcpy(data+offset+(size_t)lane*4,&f,4);}offset+=32;
   }else{memcpy(data+offset,a+((bi/4)*21+(size_t)k)*32+(bi%4)*8,64);offset+=64;}
  }
 }
 p->b=bp;p->data=data;p->blocks=blocks;p->bytes=bytes;p->disabled=0;
 fprintf(stdout,"CONTIGUOUS_LOSSLESS_STORAGE count=%d source_read_B=%zu encoded_B=%zu descriptor_B=%zu exact_FP32_words=%llu FP64_words=%llu positive_zero_words=%llu output_order_unchanged=1 original_FP64_words_preserved=1\n",count,old_read,bytes,blocks*sizeof(*bp),(unsigned long long)small_words,(unsigned long long)large_words,(unsigned long long)zero_words);
 return 0;
}
#define ACCUMULATE(I, VALUE) s##I = vaddq_f64(s##I, vmulq_n_f64((VALUE), w))
int cube_yy_direct_reference_evaluate(int count,const double *a,const int *active,const double *weight,double *output){
 if(count<=0||!a||!active||!weight||!output||fegetround()!=FE_TONEAREST)return __real_cube_yy_direct_reference_evaluate(count,a,active,weight,output);
 for(int k=0;k<21;++k)if(!isfinite(weight[k])||fabs(weight[k])>1.)return __real_cube_yy_direct_reference_evaluate(count,a,active,weight,output);
 plan *p=NULL;
 for(int i=0;i<4;++i)if(cache[i].ready&&cache[i].key==a&&cache[i].active==active&&cache[i].count==count){p=cache+i;break;}
 if(!p){
  for(int i=0;i<4;++i)if(!cache[i].ready){p=cache+i;break;}
  if(!p)return __real_cube_yy_direct_reference_evaluate(count,a,active,weight,output);
  if(!cleanup_registered){atexit(cleanup);cleanup_registered=1;}
  if(prepare(p,count,a,active))return __real_cube_yy_direct_reference_evaluate(count,a,active,weight,output);
 }
 if(p->disabled)return __real_cube_yy_direct_reference_evaluate(count,a,active,weight,output);
 for(size_t bi=0;bi<p->blocks;++bi){
  const int n=count-(int)(bi*8)<8?count-(int)(bi*8):8;
  if(!active[bi/4]){memset(output+bi*8,0,(size_t)n*8);continue;}
  const block *b=p->b+bi;const unsigned char *v=p->data+b->offset;
  const float64x2_t zero = vdupq_n_f64(0.0);
  float64x2_t s0 = zero;
  float64x2_t s1 = zero;
  float64x2_t s2 = zero;
  float64x2_t s3 = zero;
  for (int k = 0; k < 21; ++k) {
    const double w = weight[k];
    if (b->zero & (1u << k)) {
      ACCUMULATE(0, zero);
      ACCUMULATE(1, zero);
      ACCUMULATE(2, zero);
      ACCUMULATE(3, zero);
    } else if (b->small & (1u << k)) {
      const float *f = (const float *)v;
      const float32x4_t f0 = vld1q_f32(f + 0);
      ACCUMULATE(0, vcvt_f64_f32(vget_low_f32(f0)));
      ACCUMULATE(1, vcvt_high_f64_f32(f0));
      const float32x4_t f1 = vld1q_f32(f + 4);
      ACCUMULATE(2, vcvt_f64_f32(vget_low_f32(f1)));
      ACCUMULATE(3, vcvt_high_f64_f32(f1));
      v += 32;
    } else {
      const double *d = (const double *)v;
      ACCUMULATE(0, vld1q_f64(d + 0));
      ACCUMULATE(1, vld1q_f64(d + 2));
      ACCUMULATE(2, vld1q_f64(d + 4));
      ACCUMULATE(3, vld1q_f64(d + 6));
      v += 64;
    }
  }
  double tail[8];
  double *r = n == 8 ? output + bi * 8 : tail;
  vst1q_f64(r + 0, s0);
  vst1q_f64(r + 2, s1);
  vst1q_f64(r + 4, s2);
  vst1q_f64(r + 6, s3);
  if(n!=8)memcpy(output+bi*8,tail,(size_t)n*8);
 }

 return 0;
}


static inline void evaluate_epoch_half(const block *b, const unsigned char *data,
                                       const double weights[21], const double next_weights[21],
                                       double current[8], double next[8]) {
    const float64x2_t zero = vdupq_n_f64(0.0);
    float64x2_t c0=zero, c1=zero, c2=zero, c3=zero;
    float64x2_t n0=zero, n1=zero, n2=zero, n3=zero;
#define ACCUMULATE_PAIR(I, VALUE) do { \
    const float64x2_t coefficient = (VALUE); \
    float64x2_t product; \
    __asm__("fmul %2.2d, %3.2d, %4.d[0]\n\t" \
            "fadd %0.2d, %0.2d, %2.2d\n\t" \
            "fmul %2.2d, %3.2d, %5.d[0]\n\t" \
            "fadd %1.2d, %1.2d, %2.2d" \
            : "+&w" (c##I), "+&w" (n##I), "=&w" (product) \
            : "w" (coefficient), "w" (w), "w" (next_w)); \
} while (0)
    for (int k = 0; k < 21; ++k) {
        const uint32_t bit = UINT32_C(1) << k;
        const double w = weights[k], next_w = next_weights[k];
        /* Under the default FPCR, a sum that starts at +0 cannot become -0.
         * The bounded finite products cannot overflow. Either sign of zero
         * therefore leaves each accumulator unchanged. */
        if (b->zero & bit) continue;
        if (b->small & bit) {
            const float *f = (const float *)data;
            const float32x4_t f0 = vld1q_f32(f);
            ACCUMULATE_PAIR(0, vcvt_f64_f32(vget_low_f32(f0)));
            ACCUMULATE_PAIR(1, vcvt_high_f64_f32(f0));
            const float32x4_t f1 = vld1q_f32(f+4);
            ACCUMULATE_PAIR(2, vcvt_f64_f32(vget_low_f32(f1)));
            ACCUMULATE_PAIR(3, vcvt_high_f64_f32(f1));
            data += 32;
        } else {
            const double *d = (const double *)data;
            ACCUMULATE_PAIR(0, vld1q_f64(d));
            ACCUMULATE_PAIR(1, vld1q_f64(d+2));
            ACCUMULATE_PAIR(2, vld1q_f64(d+4));
            ACCUMULATE_PAIR(3, vld1q_f64(d+6));
            data += 64;
        }
    }
#undef ACCUMULATE_PAIR
#define STORE_PAIR(I) do { \
    vst1q_f64(current + 2*(I), c##I); \
    vst1q_f64(next + 2*(I), n##I); \
} while (0)
    STORE_PAIR(0); STORE_PAIR(1); STORE_PAIR(2); STORE_PAIR(3);
#undef STORE_PAIR
}

static inline void evaluate_two_blocks(const block *b, const unsigned char *data,
                                       const block *b1, const unsigned char *data1,
                                       const double weights[21], const double next_weights[21],
                                       double current[16], double next[16]) {
    const float64x2_t zero = vdupq_n_f64(0.0);
    float64x2_t c0=zero, c1=zero, c2=zero, c3=zero, c4=zero, c5=zero, c6=zero, c7=zero;
    float64x2_t n0=zero, n1=zero, n2=zero, n3=zero, n4=zero, n5=zero, n6=zero, n7=zero;
#define ACCUMULATE_PAIR(I, VALUE) do { \
    const float64x2_t coefficient = (VALUE); \
    float64x2_t product; \
    __asm__("fmul %2.2d, %3.2d, %4.d[0]\n\t" \
            "fadd %0.2d, %0.2d, %2.2d\n\t" \
            "fmul %2.2d, %3.2d, %5.d[0]\n\t" \
            "fadd %1.2d, %1.2d, %2.2d" \
            : "+&w" (c##I), "+&w" (n##I), "=&w" (product) \
            : "w" (coefficient), "w" (w), "w" (next_w)); \
} while (0)
    for (int k = 0; k < 21; ++k) {
        const uint32_t bit = UINT32_C(1) << k;
        const double w = weights[k], next_w = next_weights[k];
        /* Under the default FPCR, a sum that starts at +0 cannot become -0.
         * The bounded finite products cannot overflow. Either sign of zero
         * therefore leaves each accumulator unchanged. */
        if (!(b->zero & bit)) {
            if (b->small & bit) {
                const float *f = (const float *)data;
                const float32x4_t f0 = vld1q_f32(f);
                ACCUMULATE_PAIR(0, vcvt_f64_f32(vget_low_f32(f0)));
                ACCUMULATE_PAIR(1, vcvt_high_f64_f32(f0));
                const float32x4_t f1 = vld1q_f32(f+4);
                ACCUMULATE_PAIR(2, vcvt_f64_f32(vget_low_f32(f1)));
                ACCUMULATE_PAIR(3, vcvt_high_f64_f32(f1));
                data += 32;
            } else {
                const double *d = (const double *)data;
                ACCUMULATE_PAIR(0, vld1q_f64(d));
                ACCUMULATE_PAIR(1, vld1q_f64(d+2));
                ACCUMULATE_PAIR(2, vld1q_f64(d+4));
                ACCUMULATE_PAIR(3, vld1q_f64(d+6));
                data += 64;
            }
        }
        if (!(b1->zero & bit)) {
            if (b1->small & bit) {
                const float *f = (const float *)data1;
                const float32x4_t f0 = vld1q_f32(f);
                ACCUMULATE_PAIR(4, vcvt_f64_f32(vget_low_f32(f0)));
                ACCUMULATE_PAIR(5, vcvt_high_f64_f32(f0));
                const float32x4_t f1 = vld1q_f32(f+4);
                ACCUMULATE_PAIR(6, vcvt_f64_f32(vget_low_f32(f1)));
                ACCUMULATE_PAIR(7, vcvt_high_f64_f32(f1));
                data1 += 32;
            } else {
                const double *d = (const double *)data1;
                ACCUMULATE_PAIR(4, vld1q_f64(d));
                ACCUMULATE_PAIR(5, vld1q_f64(d+2));
                ACCUMULATE_PAIR(6, vld1q_f64(d+4));
                ACCUMULATE_PAIR(7, vld1q_f64(d+6));
                data1 += 64;
            }
        }
    }
#undef ACCUMULATE_PAIR
#define STORE_PAIR(I) do { \
    vst1q_f64(current + 2*(I), c##I); \
    vst1q_f64(next + 2*(I), n##I); \
} while (0)
    STORE_PAIR(0); STORE_PAIR(1); STORE_PAIR(2); STORE_PAIR(3);
    STORE_PAIR(4); STORE_PAIR(5); STORE_PAIR(6); STORE_PAIR(7);
#undef STORE_PAIR
}

int cube_yy_direct_reference_evaluate_pair(int count, const double *a, const int *active,
                                           const double *weights, const double *next_weights,
                                           double *current, double *next) {
    if (!next_weights || !next) return 1;
    plan *p = NULL;
    uint64_t fpcr;
    __asm__ volatile("mrs %0, fpcr" : "=r" (fpcr));
    /* Invalid, divide-by-zero and overflow cannot occur on the paired path.
     * Permit their trap enables but require the default arithmetic modes. */
    const uint64_t allowed_traps = UINT64_C(7) << 8;
    if ((fpcr & ~allowed_traps) == 0) {
        int valid = 1;
        for (int k = 0; k < 21; ++k) {
            if (!isfinite(weights[k]) || fabs(weights[k]) > 1.0 ||
                !isfinite(next_weights[k]) || fabs(next_weights[k]) > 1.0) valid = 0;
        }
        if (valid) {
            for (int i = 0; i < 4; ++i) {
                if (cache[i].ready && !cache[i].disabled && cache[i].key == a &&
                    cache[i].active == active && cache[i].count == count) p = cache + i;
            }
        }
    }
    if (!p) return -1;
    for (size_t i = 0; i < p->blocks; ++i) {
        const size_t base = i * 8;
        const int remaining = count - (int)base;
        const int rows = remaining < 8 ? remaining : 8;
        if (!active[i/4] || p->b[i].zero == ALL_COLUMNS) {
            memset(current + base, 0, (size_t)rows * sizeof *current);
            memset(next + base, 0, (size_t)rows * sizeof *next);
            continue;
        }
        const block *b = p->b + i;
        const unsigned char *data = p->data + b->offset;
        if ((i % 2 == 0) && remaining >= 16 && p->b[i + 1].zero != ALL_COLUMNS) {
            const block *b1 = b + 1;
            evaluate_two_blocks(b, data, b1, p->data + b1->offset,
                                weights, next_weights, current + base, next + base);
            ++i;
            continue;
        }
        if (rows == 8) {
            evaluate_epoch_half(b, data, weights, next_weights, current + base, next + base);
        } else {
            double tail_current[8], tail_next[8];
            evaluate_epoch_half(b, data, weights, next_weights, tail_current, tail_next);
            memcpy(current + base, tail_current, (size_t)rows * sizeof *current);
            memcpy(next + base, tail_next, (size_t)rows * sizeof *next);
        }
    }
    return 0;
}
