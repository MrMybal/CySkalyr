---
id: conventions
title: Conventions de coordonnées
description: Axes, unités, produits, rotations et profondeur inversée.
section: CySkalyr
order: 20
sourceRevision: 1
parent: overview
---

## Repère et unités {#frame}

| Propriété | Convention |
| --- | --- |
| Orientation | Main gauche |
| Axes | +X avant, +Y droite, +Z haut |
| Longueur | Une unité = un centimètre |
| Angles | Radians ; `Rotator` stocke des degrés |
| Face avant des triangles | Sommets dans le sens horaire |
| Position mondiale | f64 (`DVec3`) |

Utilisez `cross(b - a, c - a)` pour la normale non normalisée d’un triangle. Convertissez les
mètres à l’import et à l’export. Les grandeurs physiques dérivées suivent aussi les centimètres :
la gravité vaut environ 981 cm/s².

## Matrices et rotations {#products}

Les vecteurs sont colonnes : `M * v`. L’opérande de droite s’applique d’abord dans les produits
de matrices, quaternions et transformations. Les matrices sont stockées par colonnes ;
`at(row, column)` reçoit d’abord la ligne. La translation d’une `Mat4` occupe les flottants
12, 13 et 14. `Mat3x4` stocke trois lignes de quatre flottants, soit 48 octets.

Les quaternions stockent `(x, y, z, w)` et valent l’identité par défaut. Une rotation positive
autour de +Z tourne +X vers +Y. `Rotator::fromDegrees(pitch, yaw, roll)` reprend les signes
d’Unreal : un lacet positif tourne à droite, un tangage positif relève le nez. L’ordre
applique le roulis, le tangage, puis le lacet.

## Caméra et profondeur {#camera}

La caméra regarde selon +X dans son repère. `viewMatrix` forme l’inverse rigide ; la projection
permute les axes. La profondeur inversée place le plan proche à 1 et l’infini à 0. Effacez le
tampon à 0 et utilisez une comparaison GREATER. Précisez `ClipSpaceY::Up` ou `ClipSpaceY::Down`.
Les pixels partent du coin supérieur gauche, Y vers le bas ; leurs centres sont `(i + 0.5, j + 0.5)`.

## Importer un autre repère {#conversion}

```cpp
const Vec3 inCyngine = pointFromFrame(kGltfFrame, Vec3{-1.0f, 2.0f, 3.0f});
// inCyngine == Vec3{300.0f, 100.0f, 200.0f}
const Vec3 exported = pointToFrame(kGltfFrame, inCyngine);
```

Utilisez les conversions dédiées aux directions, rotations, échelles, transformations et matrices.
Les préréglages couvrent Cyngine, Unreal, Unity, glTF, Blender et OpenXR. Inversez l’ordre des
sommets quand l’orientation du repère change. Le guide [Grands mondes](doc:large-worlds)
explique où conserver la précision f64.
