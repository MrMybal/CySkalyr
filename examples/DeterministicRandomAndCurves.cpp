// CySkalyr example - DeterministicRandomAndCurves.cpp
// Reproducible content: the same seed gives the same particles, colours and animation on every
// machine, compiler and operating system. The digest checked at the end is a constant.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include <cyskalyr/CySkalyr.h>

#include <cysokl/hash/Hasher.h>
#include <cysokl/types/Random.h>

#include <cstdio>

using namespace cyskalyr;

namespace {

struct Particle {
    Vec3 position;
    Vec3 velocity;
    Color8 colour;
    Half size; // 16-bit float: enough for a size, half the memory
};

} // namespace

int main() {
    cysokl::Pcg32 rng(2026); // the whole burst is a function of this seed
    const Vec3 muzzle = Vec3::up();
    constexpr int kCount = 1000;

    u64 digest = 0;
    Vec3 centre = Vec3::zero();
    for (int i = 0; i < kCount; ++i) {
        Particle p;
        // Directions uniform inside a 25-degree cone around the muzzle; speed around 12 m/s.
        const Vec3 direction = inCone(rng, muzzle, radians(25.0f));
        p.velocity = direction * normal(rng, 1200.0f, 150.0f);
        p.position = insideUnitSphere(rng) * 5.0f;
        // A hue between orange and yellow, encoded for an 8-bit sRGB target.
        p.colour = toSrgb8(fromHsv(Hsv{uniform(rng, 20.0f, 55.0f), 0.9f, 1.0f}));
        p.size = Half(uniform(rng, 0.5f, 4.0f));

        // One second of flight; the size eases out, the colour fades in linear space.
        const f32 life = 1.0f;
        const Vec3 gravity{0.0f, 0.0f, -981.0f}; // cm/s^2, Z is up
        const Vec3 end = p.position + p.velocity * life + gravity * (0.5f * life * life);
        const f32 grown = p.size.toFloat() * (1.0f + 2.0f * easeOutCubic(0.5f));
        const Color faded = lerp(toLinear(p.colour), Color::transparent(), easeInQuad(0.5f));
        centre += end;
        digest = cysokl::hashOfAll(digest, end, Half(grown), toSrgb8(faded));
    }
    centre = centre / static_cast<f32>(kCount);

    // A camera path through four control points: Catmull-Rom passes through the two middle ones.
    const Vec3 path[4] = {Vec3{0.0f, 0.0f, 100.0f}, Vec3{500.0f, 0.0f, 150.0f}, Vec3{800.0f, 400.0f, 150.0f},
                          Vec3{800.0f, 900.0f, 100.0f}};
    const Vec3 halfway = catmullRom(path[0], path[1], path[2], path[3], 0.5f);
    const Vec3 heading = normalize(catmullRomDerivative(path[0], path[1], path[2], path[3], 0.5f));
    digest = cysokl::hashOfAll(digest, halfway, heading);

    std::printf("burst of %d particles, seed 2026\n", kCount);
    std::printf("  mean position after 1 s : (%.1f, %.1f, %.1f) cm\n", static_cast<double>(centre.x),
                static_cast<double>(centre.y), static_cast<double>(centre.z));
    std::printf("  camera halfway          : (%.1f, %.1f, %.1f), heading (%.3f, %.3f, %.3f)\n",
                static_cast<double>(halfway.x), static_cast<double>(halfway.y), static_cast<double>(halfway.z),
                static_cast<double>(heading.x), static_cast<double>(heading.y), static_cast<double>(heading.z));
    std::printf("  digest                  : 0x%016llX (the same on every platform)\n",
                static_cast<unsigned long long>(digest));
    return digest == 0x0AB3AC9E9AFE623Dull ? 0 : 1;
}
