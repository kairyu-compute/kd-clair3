/*
 * Portable ARM64 NEON translation of the 18 SSE2 intrinsics used by SSW
 * (preprocess/realign/ssw.c and ssw.h).
 *
 * Licensed under the BSD-3-Clause License (see LICENSE.md).
 */
#ifndef SSW_NEON_H
#define SSW_NEON_H

#include <arm_neon.h>
#include <stdint.h>

typedef int32x4_t __m128i;

static inline __m128i _mm_set1_epi32(int32_t a) {
    return vdupq_n_s32(a);
}

static inline __m128i _mm_set1_epi16(int16_t a) {
    return vreinterpretq_s32_s16(vdupq_n_s16(a));
}

static inline __m128i _mm_set1_epi8(int8_t a) {
    return vreinterpretq_s32_s8(vdupq_n_s8(a));
}

static inline __m128i _mm_load_si128(const __m128i *p) {
    return vld1q_s32((const int32_t *)p);
}

static inline void _mm_store_si128(__m128i *p, __m128i a) {
    vst1q_s32((int32_t *)p, a);
}

static inline __m128i _mm_adds_epu8(__m128i a, __m128i b) {
    return vreinterpretq_s32_u8(
        vqaddq_u8(vreinterpretq_u8_s32(a), vreinterpretq_u8_s32(b)));
}

static inline __m128i _mm_subs_epu8(__m128i a, __m128i b) {
    return vreinterpretq_s32_u8(
        vqsubq_u8(vreinterpretq_u8_s32(a), vreinterpretq_u8_s32(b)));
}

static inline __m128i _mm_max_epu8(__m128i a, __m128i b) {
    return vreinterpretq_s32_u8(
        vmaxq_u8(vreinterpretq_u8_s32(a), vreinterpretq_u8_s32(b)));
}

static inline __m128i _mm_adds_epi16(__m128i a, __m128i b) {
    return vreinterpretq_s32_s16(
        vqaddq_s16(vreinterpretq_s16_s32(a), vreinterpretq_s16_s32(b)));
}

static inline __m128i _mm_subs_epu16(__m128i a, __m128i b) {
    return vreinterpretq_s32_u16(
        vqsubq_u16(vreinterpretq_u16_s32(a), vreinterpretq_u16_s32(b)));
}

static inline __m128i _mm_max_epi16(__m128i a, __m128i b) {
    return vreinterpretq_s32_s16(
        vmaxq_s16(vreinterpretq_s16_s32(a), vreinterpretq_s16_s32(b)));
}

static inline __m128i _mm_cmpeq_epi8(__m128i a, __m128i b) {
    return vreinterpretq_s32_u8(
        vceqq_s8(vreinterpretq_s8_s32(a), vreinterpretq_s8_s32(b)));
}

static inline __m128i _mm_cmpeq_epi16(__m128i a, __m128i b) {
    return vreinterpretq_s32_u16(
        vceqq_s16(vreinterpretq_s16_s32(a), vreinterpretq_s16_s32(b)));
}

static inline __m128i _mm_cmpgt_epi16(__m128i a, __m128i b) {
    return vreinterpretq_s32_u16(
        vcgtq_s16(vreinterpretq_s16_s32(a), vreinterpretq_s16_s32(b)));
}

#define _mm_slli_si128(a, imm)                                                 \
    ((imm) <= 0                                                                \
         ? (a)                                                                 \
         : ((imm) >= 16                                                        \
                ? vdupq_n_s32(0)                                               \
                : vreinterpretq_s32_u8(vextq_u8(                               \
                      vdupq_n_u8(0), vreinterpretq_u8_s32(a), 16 - (imm)))))

#define _mm_srli_si128(a, imm)                                                 \
    ((imm) <= 0                                                                \
         ? (a)                                                                 \
         : ((imm) >= 16                                                        \
                ? vdupq_n_s32(0)                                               \
                : vreinterpretq_s32_u8(vextq_u8(                               \
                      vreinterpretq_u8_s32(a), vdupq_n_u8(0), (imm)))))

#define _mm_extract_epi16(a, imm)                                              \
    ((int)(uint16_t)vgetq_lane_u16(vreinterpretq_u16_s32(a), (imm)))

static inline int _mm_movemask_epi8(__m128i a) {
    static const uint8_t bit_mask[16] = {
        0x01, 0x02, 0x04, 0x08, 0x10, 0x20, 0x40, 0x80,
        0x01, 0x02, 0x04, 0x08, 0x10, 0x20, 0x40, 0x80
    };
    uint8x16_t msb = vreinterpretq_u8_s8(vshrq_n_s8(vreinterpretq_s8_s32(a), 7));
    uint8x16_t masked = vandq_u8(msb, vld1q_u8(bit_mask));
    return (int)vaddv_u8(vget_low_u8(masked)) |
           ((int)vaddv_u8(vget_high_u8(masked)) << 8);
}

#endif /* SSW_NEON_H */
