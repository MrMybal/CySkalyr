// CySkalyr example - TransformsAndConventions.cpp
// Cyngine's conventions in practice: the axes, the sense of rotations, composing transforms
// (parent * local) and exchanging data with a right-handed, Y-up, metric format such as glTF.
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include <cyskalyr/CySkalyr.h>

#include <cstdio>

using namespace cyskalyr;

namespace {

void print(const char* label, const Vec3& v) {
    std::printf("  %-34s (%8.2f, %8.2f, %8.2f)\n", label, static_cast<double>(v.x), static_cast<double>(v.y),
                static_cast<double>(v.z));
}

} // namespace

int main() {
    // --- 1. Axes: +X forward, +Y right, +Z up, left-handed, 1 unit = 1 cm. ------------------------
    std::printf("axes\n");
    print("forward", Vec3::forward());
    print("right", Vec3::right());
    print("up = cross(forward, right)", cross(Vec3::forward(), Vec3::right()));

    // --- 2. Rotations: a positive yaw turns to the right (clockwise seen from above). -------------
    // Rotator is in degrees (pitch, yaw, roll), everything else in radians.
    const Quat turnRight = toQuat(Rotator::fromDegrees(0.0f, 90.0f, 0.0f));
    const Quat lookUp = toQuat(Rotator::fromDegrees(30.0f, 0.0f, 0.0f));
    std::printf("rotations\n");
    print("yaw +90: forward becomes", rotate(turnRight, Vec3::forward()));
    print("pitch +30: forward becomes", rotate(lookUp, Vec3::forward()));
    // a * b applies b first: pitch in the local frame, then yaw in the parent frame.
    print("(yaw * pitch): forward becomes", rotate(turnRight * lookUp, Vec3::forward()));

    // --- 3. Transforms compose like matrices: world = parent * local. -----------------------------
    const Transform ship{Vec3{1000.0f, 0.0f, 0.0f}, turnRight, Vec3::one()};          // 10 m ahead, facing right
    const Transform turret{Vec3{200.0f, 0.0f, 50.0f}, Quat::identity(), Vec3::one()}; // 2 m in front of the ship
    const Transform turretWorld = ship * turret;
    std::printf("hierarchy\n");
    print("turret in the world", turretWorld.translation);
    print("its muzzle, 1 m further", transformPoint(turretWorld, Vec3{100.0f, 0.0f, 0.0f}));
    // The same through matrices (column vectors: M * v, the rightmost matrix applies first).
    const Mat3x4 matrix = ship.toMat3x4() * turret.toMat3x4();
    print("same through Mat3x4", transformPoint(matrix, Vec3{100.0f, 0.0f, 0.0f}));
    print("world point back in the ship frame", inverseTransformPoint(ship, turretWorld.translation));

    // --- 4. Importing from glTF (right-handed, +Y up, a model faces +Z, so +X is its left; metres).
    const Vec3 gltfPosition{-1.0f, 2.0f, 3.0f}; // 1 m right, 2 m up, 3 m forward
    const Vec3 imported = pointFromFrame(kGltfFrame, gltfPosition);
    std::printf("glTF\n");
    print("glTF (-1, 2, 3) m becomes, in cm", imported);
    print("and back to glTF, in m", pointToFrame(kGltfFrame, imported));

    const bool ok = cross(Vec3::forward(), Vec3::right()) == Vec3::up() &&
                    nearlyEqual(rotate(turnRight, Vec3::forward()), Vec3::right(), 1.0e-6f, 0.0f) &&
                    rotate(lookUp, Vec3::forward()).z > 0.49f &&
                    nearlyEqual(turretWorld.translation, Vec3{1000.0f, 200.0f, 50.0f}, 1.0e-3f, 0.0f) &&
                    nearlyEqual(transformPoint(matrix, Vec3{100.0f, 0.0f, 0.0f}),
                                transformPoint(turretWorld, Vec3{100.0f, 0.0f, 0.0f}), 1.0e-3f, 0.0f) &&
                    imported == Vec3{300.0f, 100.0f, 200.0f} && pointToFrame(kGltfFrame, imported) == gltfPosition;
    return ok ? 0 : 1;
}
