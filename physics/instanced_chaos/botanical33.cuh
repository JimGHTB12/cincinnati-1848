#pragma once
// Include after director/materials/common.cuh. World XYZ metres, Y up.
// The caller owns kind selection and the stable nonzero IAS placement seed.
// No ray, frame, sample, thread or primitive index enters the colour choice.
#if defined(__CUDACC__) || defined(__CUDACC_RTC__)
#define B33_INLINE __device__ __forceinline__
#else
#define B33_INLINE inline
#endif
B33_INLINE bool botanical33Applies(unsigned k, unsigned seed) {
    return k == 9u && seed != 0u;
}
namespace foliage33 {
B33_INLINE float trait(unsigned seed, unsigned key) {
    return float(mat1848::avalanche(seed ^ key) >> 8u) * (1.f / 16777216.f);
}
}
B33_INLINE void botanical33(unsigned seed, float3 P, mat1848::Surface &surface) {
    if (!seed) return;
    // Chlorophyll density and early senescence are whole-plant traits.
    // In linear RGB only a small tail approaches a warm September ochre.
    const float density = 2.f * foliage33::trait(seed,0x41424833u) - 1.f;
    const float green = 2.f * foliage33::trait(seed,0x43505233u) - 1.f;
    const float ochre = mat1848::ramp(.873f,.997f,foliage33::trait(seed,0x73364721u));
    const float wax = 2.f * foliage33::trait(seed,0x9d4439efu) - 1.f;
    // Coherent, windward exposure within a crown. Only value and roughness
    // vary over space. Point sampling never changes the plant's base hue.
    const float patch = mat1848::noise2(.271f*P.x + .108f*P.y,
                                        .193f*P.z - .237f*P.y, seed ^ 0x21993147u) - .5f;
    const float value = 1.015f + .205f*density + .144f*patch;
    const float3 multiplier = mat1848::rgb(1.f - .091f*green + .714f*ochre,
                                           1.f + .043f*green - .083f*ochre,
                                           1.f + .071f*green - .186f*ochre);
    surface.albedo = mat1848::clamp3(mat1848::scale(mat1848::mul(surface.albedo,multiplier),value));
    surface.roughness = fminf(.93f,fmaxf(.115f,surface.roughness + .069f*wax + .039f*ochre + .043f*patch));
}
#undef B33_INLINE
