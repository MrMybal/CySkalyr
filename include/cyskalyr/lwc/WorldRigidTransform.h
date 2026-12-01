// CySkalyr - lwc/WorldRigidTransform.h
// The pose of a rigid body in a large world: position in f64, rotation in f32 (48 bytes).
//
//   WorldRigidTransform body{DVec3{4.0e12, -1.5e11, 250.0}, Quat::fromAxisAngle(Vec3::up(), 0.5f)};
//   DVec3 anchorInWorld = transformPoint(body, Vec3{0.0f, 0.0f, 40.0f});
//   RigidTransform inIsland = toCameraRelative(body, islandOrigin);   // f32, for the solver
//   WorldRigidTransform solved = toWorld(inIsland, islandOrigin);
//   RigidTransform joint = relativeTo(childBody, body);               // child seen from the body
//
// Why two precisions: the position of a body is anywhere in the world, so it is an f64 (see
// lwc/WorldCoords.h). Its rotation turns points that lie within the body: an f32 quaternion is
// off by about 6e-8 rad, which is 0.06 micrometre at one metre from the centre and 0.6 mm at the
// end of a 10 km lever arm. A body is small, so its rotation stays in f32, as every computation
// made in its local space is. A frame whose lever arm is large (an orbiting platform, a planet)
// is a DRigidTransform instead, and widened() / the constructor go from one to the other.
//
// Local points are f32 (transformPoint rotates in f32 and adds in f64, one rounding each), and
// what comes back to local space is f32 (inverseTransformPoint subtracts in f64 first). When a
// local point is an f64 as well, transformPoint takes it and works in f64 with the rotation
// widened and brought back to unit length.
//
// The rotation is expected to be a unit quaternion; no product here renormalises it (see
// linear/RigidTransform.h).
//
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#pragma once

#include "cyskalyr/core/Approx.h"
#include "cyskalyr/core/Config.h"
#include "cyskalyr/core/Scalar.h"
#include "cyskalyr/geom/Aabb.h"
#include "cyskalyr/linear/Forward.h"
#include "cyskalyr/linear/Mat3.h"
#include "cyskalyr/linear/Mat3x4.h"
#include "cyskalyr/linear/Quat.h"
#include "cyskalyr/linear/RigidTransform.h"
#include "cyskalyr/linear/Vec3.h"
#include "cyskalyr/lwc/WorldCoords.h"

#include "cysokl/hash/Hasher.h"
#include "cysokl/types/TypeId.h"

#include <cstddef>
#include <type_traits>

namespace cyskalyr {

struct WorldRigidTransform {
    Quat rotation{};
    DVec3 translation{};

    /// The identity, at the world origin.
    constexpr WorldRigidTransform() noexcept = default;
    constexpr WorldRigidTransform(const DVec3& translationValue, const Quat& rotationValue) noexcept
        : rotation(rotationValue), translation(translationValue) {}
    /// An f64 pose with its rotation rounded to f32 and brought back to unit length (requires a
    /// non-zero, finite rotation). The position is kept as it is.
    constexpr explicit WorldRigidTransform(const DRigidTransform& other) noexcept
        : rotation(normalize(Quat(other.rotation))), translation(other.translation) {}

    [[nodiscard]] static constexpr WorldRigidTransform identity() noexcept { return {}; }
    [[nodiscard]] static constexpr WorldRigidTransform fromTranslation(const DVec3& translationValue) noexcept {
        return {translationValue, Quat::identity()};
    }

    /// The same pose in f64: the rotation is widened (exactly) and brought back to unit length in
    /// f64, so that it keeps lengths to f64 accuracy. Its direction is still the one of the f32
    /// quaternion.
    [[nodiscard]] constexpr DRigidTransform widened() const noexcept {
        return {translation, normalize(DQuat(rotation))};
    }

    [[nodiscard]] constexpr u64 hash() const noexcept { return cysokl::hashOfAll(rotation, translation); }

    friend constexpr bool operator==(const WorldRigidTransform& a, const WorldRigidTransform& b) noexcept {
        return a.rotation == b.rotation && a.translation == b.translation;
    }
};

static_assert(sizeof(WorldRigidTransform) == 48 && alignof(WorldRigidTransform) == 16);
static_assert(offsetof(WorldRigidTransform, rotation) == 0 && offsetof(WorldRigidTransform, translation) == 16);
static_assert(std::is_trivially_copyable_v<WorldRigidTransform> && std::is_standard_layout_v<WorldRigidTransform>);

// ---------------------------------------------------------------------------------------------------
// Applying a world pose
// ---------------------------------------------------------------------------------------------------
/// The local point p in world space: rotated in f32, then added to the position in f64.
[[nodiscard]] constexpr DVec3 transformPoint(const WorldRigidTransform& t, const Vec3& p) noexcept {
    return toWorld(rotate(t.rotation, p), t.translation);
}
/// The same for a local point given in f64, computed in f64 with the widened rotation: for points
/// far from the centre of the body, where an f32 local point would not resolve them.
[[nodiscard]] constexpr DVec3 transformPoint(const WorldRigidTransform& t, const DVec3& p) noexcept {
    return transformPoint(t.widened(), p);
}
/// The world point `world` in the local space of the pose: the position is subtracted in f64, the
/// small difference is rounded to f32 and un-rotated. For a result in f64, use
/// inverseTransformPoint(t.widened(), world).
[[nodiscard]] constexpr Vec3 inverseTransformPoint(const WorldRigidTransform& t, const DVec3& world) noexcept {
    return inverseRotate(t.rotation, toCameraRelative(world, t.translation));
}
/// The local direction or vector d in world space: rotated only.
[[nodiscard]] constexpr Vec3 transformDirection(const WorldRigidTransform& t, const Vec3& d) noexcept {
    return rotate(t.rotation, d);
}
/// The inverse of transformDirection.
[[nodiscard]] constexpr Vec3 inverseTransformDirection(const WorldRigidTransform& t, const Vec3& d) noexcept {
    return inverseRotate(t.rotation, d);
}

// ---------------------------------------------------------------------------------------------------
// Composition
// ---------------------------------------------------------------------------------------------------
/// parent * local: the world pose of something placed at `local` in the space of `parent` (a
/// shape in its body, a joint frame). The rotation is the plain product (not renormalised).
[[nodiscard]] constexpr WorldRigidTransform operator*(const WorldRigidTransform& parent,
                                                      const RigidTransform& local) noexcept {
    return {transformPoint(parent, local.translation), parent.rotation * local.rotation};
}
/// `world` seen from `parent`: the local pose such that parent * local == world. The two
/// positions are subtracted in f64, so the result has the full f32 precision of their difference
/// wherever the pair is in the world.
[[nodiscard]] constexpr RigidTransform relativeTo(const WorldRigidTransform& world,
                                                  const WorldRigidTransform& parent) noexcept {
    return {inverseTransformPoint(parent, world.translation), conjugate(parent.rotation) * world.rotation};
}
/// The same pose with its rotation brought back to unit length (requires a non-zero, finite
/// rotation).
[[nodiscard]] constexpr WorldRigidTransform normalized(const WorldRigidTransform& t) noexcept {
    return {t.translation, normalize(t.rotation)};
}

// ---------------------------------------------------------------------------------------------------
// World (f64 position) <-> relative to an origin (f32)
// ---------------------------------------------------------------------------------------------------
/// The pose relative to `origin` (a camera, a simulation island): the position is subtracted in
/// f64 and rounded once, the rotation is unchanged.
[[nodiscard]] constexpr RigidTransform toCameraRelative(const WorldRigidTransform& world,
                                                        const DVec3& origin) noexcept {
    return {toCameraRelative(world.translation, origin), world.rotation};
}
/// The inverse: a pose relative to `origin`, back in the world. The rotation is unchanged.
[[nodiscard]] constexpr WorldRigidTransform toWorld(const RigidTransform& relative, const DVec3& origin) noexcept {
    return {toWorld(relative.translation, origin), relative.rotation};
}
/// The model matrix of a world pose, relative to `origin`.
[[nodiscard]] constexpr Mat3x4 cameraRelativeMatrix(const WorldRigidTransform& world, const DVec3& origin) noexcept {
    return Mat3x4::fromMat3(Mat3::fromQuat(world.rotation), toCameraRelative(world.translation, origin));
}

// ---------------------------------------------------------------------------------------------------
// Bounds
// ---------------------------------------------------------------------------------------------------
namespace detail {

/// What transformed(WorldRigidTransform, Aabb) adds on every side, as a fraction of the distance
/// from the local origin to the farthest corner of the box: it covers the rounding of a rotation
/// made in f32 and the length of an f32 quaternion, both below 1e-6 of that distance.
inline constexpr f64 kWorldBoundsPadding = 2.0e-6;

} // namespace detail

/// World bounds of a local box under a world pose, computed in f64 and grown so that they
/// CONTAIN transformPoint(t, p) for every point p of the box, on both the f32 and the f64 path:
/// a broad phase built on them never misses a pair. The growth is 2e-6 of the distance from the
/// local origin to the farthest corner (2 micrometres for a box that reaches one metre), plus
/// four spacings of the f64 positions at that place in the world. An empty box stays empty.
[[nodiscard]] constexpr DAabb transformed(const WorldRigidTransform& t, const Aabb& box) noexcept {
    if (box.isEmpty()) {
        return {};
    }
    const DRigidTransform wide = t.widened();
    const DMat3 r = DMat3::fromQuat(wide.rotation);
    const DAabb tight = detail::transformAabb(r.c0, r.c1, r.c2, wide.translation, DAabb(box));
    const f64 reach = length((max)(abs(DVec3(box.lower)), abs(DVec3(box.upper))));
    const f64 padding = detail::kWorldBoundsPadding * reach + 4.0 * ulp(maxComponent(abs(wide.translation)) + reach);
    return {tight.lower - DVec3{padding, padding, padding}, tight.upper + DVec3{padding, padding, padding}};
}

/// Linear interpolation of the position in f64, normalised linear interpolation of the rotation
/// along the shortest arc: the pose to draw between two simulation steps.
[[nodiscard]] constexpr WorldRigidTransform lerp(const WorldRigidTransform& a, const WorldRigidTransform& b,
                                                 f32 t) noexcept {
    return {lerp(a.translation, b.translation, static_cast<f64>(t)), nlerp(a.rotation, b.rotation, t)};
}

[[nodiscard]] constexpr bool isNaN(const WorldRigidTransform& t) noexcept {
    return isNaN(t.rotation) || isNaN(t.translation);
}
[[nodiscard]] constexpr bool isFinite(const WorldRigidTransform& t) noexcept {
    return isFinite(t.rotation) && isFinite(t.translation);
}

} // namespace cyskalyr

CY_STABLE_TYPE_NAME(cyskalyr::WorldRigidTransform, "CySkalyr.WorldRigidTransform");
