---
id: large-worlds
title: Coordonnées de grands mondes
description: Conserver la précision mondiale et convertir près de la caméra.
section: CySkalyr
order: 40
sourceRevision: 1
parent: transforms
---

## Conserver la précision mondiale {#precision}

Gardez les positions absolues en `DVec3`, les transformations d’entités en `DTransform` et les
bornes mondiales en `DAabb` ou `DSphere`. Soustrayez l’origine en f64 avant d’arrondir la petite
différence en f32. Une conversion préalable des positions absolues en f32 perd une information
que la soustraction ne peut pas restaurer.

```cpp
const DVec3 origin = cameraWorldPosition;
const Mat3x4 model = cameraRelativeMatrix(entityWorldTransform, origin);
const Mat4 view = viewMatrix(Vec3::zero(), Quat(cameraWorldRotation));
const Aabb bounds = toCameraRelativeBounds(entityWorldBounds, origin);
```

`toCameraRelativeBounds` arrondit vers l’extérieur. Utilisez cette fonction pour éviter de
réduire les volumes lors de l’élimination des objets invisibles. `toWorld` réajoute l’origine.
Une même image doit employer la même origine pour la caméra, les objets et les bornes ;
conservez séparément les valeurs mondiales d’origine.

## Origine flottante {#origin}

```cpp
if (needsRebase(cameraWorldPosition, origin)) {
    const DVec3 newOrigin = snapOrigin(cameraWorldPosition);
    for (Vec3& p : cachedRelativePositions) p = rebase(p, origin, newOrigin);
    origin = newOrigin;
}
```

La grille par défaut mesure 65 536 cm, soit 655,36 m. Une grille en puissance de deux conserve
des déplacements d’origine exactement représentables. Rebasez ensemble les valeurs relatives
en cache ; ne soustrayez pas une nouvelle origine à des valeurs déjà relatives à l’ancienne.
Les secteurs utilisent des coordonnées entières 64 bits et incluent leurs faces inférieures ; la
position locale dans le secteur qui contient le point reste toujours inférieure à sa taille.
Fournissez la même taille de secteur à tous les systèmes concernés.

## Corps ou grand repère ? {#frames}

`WorldRigidTransform` conserve la position f64 et la rotation f32 d’un corps. Utilisez
`body.widened()` lorsqu’il devient un repère avec un long bras de levier : cette opération
normalise la rotation en f64. Préparez ce repère une fois hors des boucles. `frame * local` et
`relativeToFrame` conservent les translations f64. Consultez les [poses rigides](doc:transforms#rigid)
et la [conversion par lots](doc:batch).
