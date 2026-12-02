---
id: transforms
title: Vecteurs et transformations
description: Choisir la précision et composer les poses locales, rigides et mondiales.
section: CySkalyr
order: 30
sourceRevision: 1
parent: overview
---

## Choisir un type {#types}

| Type | Utilisation |
| --- | --- |
| `Vec2/3/4`, `DVec2/3/4` | Vecteurs f32 / f64 |
| `Quat`, `DQuat` | Rotations unitaires |
| `Transform`, `DTransform` | Translation, rotation, échelle |
| `RigidTransform`, `DRigidTransform` | Translation et rotation, sans échelle |
| `WorldRigidTransform` | Translation f64, rotation f32, 48 octets |
| `Mat3`, `Mat4`, `Mat3x4` | Matrices linéaires, homogènes et affines |

Utilisez `normalizeOr(v, fallback)` si les données peuvent être dégénérées. `normalize(v)`
déclenche une assertion si le vecteur ne peut pas être normalisé. `Quat::fromAxisAngle` exige
un axe unitaire. Préférez `tryInverse` si une matrice peut être singulière et examinez le
`cysokl::Result` avant d’utiliser sa valeur.

## Composer une hiérarchie {#composition}

```cpp
const Quat yaw = toQuat(Rotator::fromDegrees(0.0f, 90.0f, 0.0f));
const Transform parent{Vec3{1000.0f, 0.0f, 0.0f}, yaw, Vec3::one()};
const Transform local{Vec3{200.0f, 0.0f, 50.0f}, Quat::identity(), Vec3::one()};
const Transform world = parent * local;
const Vec3 point = transformPoint(world, Vec3{100.0f, 0.0f, 0.0f});
```

L’échelle s’applique d’abord, puis la rotation et la translation. Une échelle parent non uniforme
avec un enfant tourné peut produire du cisaillement : composez des matrices `Mat3x4` pour
conserver le résultat affine. `inverse(Transform)` ne représente l’inverse qu’avec une échelle
uniforme ; `inverseTransformPoint` effectue directement l’opération inverse si l’échelle est inversible.

## Corps rigides et repères {#rigid}

Préférez `relativeTo(child, parent)` à `inverse(parent) * child` : les translations sont
soustraites avant la rotation. Les produits ne renormalisent pas les quaternions. Appelez
`normalized()` aux endroits nécessaires à l’intégrateur, ou `normalizedOr(pose, fallback)`
pour des données de pose non fiables.

Utilisez `WorldRigidTransform` pour un petit corps loin de l’origine. Un grand repère nécessite
une rotation f64 : préparez `const DRigidTransform frame = body.widened();`, puis composez
`frame * local` ou appelez `relativeToFrame(world, frame)` pour conserver les translations f64.
`relativeTo` renvoie une pose locale f32. Il n’existe pas d’inverse de pose rigide mondiale :
utilisez les opérations relatives ou l’inverse de transformation d’un point.

Pour de nombreux points, préparez `pose.toMat3x4()` une fois. Le calcul scalaire d’un point et
le calcul par lots donnent les mêmes bits ; les chemins quaternion et matrice peuvent arrondir différemment.
