---
id: api
title: Carte de l’API publique
description: Trouver les en-têtes publics, erreurs, versions et règles de possession.
section: CySkalyr
order: 90
sourceRevision: 2
parent: overview
---

## Inclusions {#headers}

Utilisez `<cyskalyr/CySkalyr.h>` pour l’en-tête global, ou incluez seulement le module nécessaire.
Les types et API mathématiques sont dans `cyskalyr` ; les alias scalaires et fonctions de
fondation proviennent de CySokl.

| Module sous `cyskalyr/` | Points d’entrée publics |
| --- | --- |
| `core/` | `Scalar.h`, `Math.h`, `FastMath.h`, `Angle.h`, `Approx.h`, `Constants.h`, `Errors.h`, `Version.h` |
| `simd/` | `Float4.h`, `Simd.h`, `ScalarRounding.h` |
| `linear/` | `Vec2/3/4.h`, `Vec3A.h`, `Vec3Wide.h`, `Quat.h`, `Rotator.h`, `Mat3.h`, `Mat4.h`, `Mat3x4.h`, `Transform.h`, `RigidTransform.h`, `DualQuat.h`, `Decomposition.h` |
| `conventions/` | `Projection.h`, `Screen.h`, `CoordinateSystems.h` |
| `geom/` | En-têtes des formes, `Intersections.h`, `Sweeps.h`, `NormalCone.h` |
| `lwc/` | `WorldCoords.h`, `Sectors.h`, `WorldRigidTransform.h` |
| `batch/` | `Kernels.h`, `ArrayMath.h`, `Dispatch.h` |
| `random/` | `Distributions.h`, `Sequences.h` |
| `extra/` | `Color.h`, `Half.h`, `Curves.h`, `Packing.h` |

Les en-têtes publics installés définissent surcharges et préconditions. Les outils `detail/`
et les types d’implémentation de `src/kernels/` ne sont pas des points d’extension applicatifs.

## Erreurs et versions {#errors}

Les opérations `try` susceptibles d’échouer renvoient `cysokl::Result<T>`. Les erreurs mathématiques
occupent 0x8100–0x81FF : `SingularMatrix`, `NonFiniteInput`, `DegenerateInput`, `NotNormalized`,
`OutOfDomain`. Utilisez `isMathError` et `toString(MathError)` pour les classer. Les préconditions
vérifiées en debug passent par le gestionnaire d’assertions CySokl ; les builds Release ne
valident pas toutes les entrées de l’appelant.

`kCySkalyrVersion` décrit les en-têtes, `linkedVersion()` la bibliothèque liée,
`builtAgainstCySoklVersion()` sa dépendance et `versionString()` sa version affichable.
Comparez ces versions pour diagnostiquer un mélange d’installations.

## Possession et concurrence {#ownership}

Les types valeurs possèdent leurs composantes. Les vues empruntent le stockage de l’appelant.
Les calculs inline sont sans état ; sélection et noyaux acceptent les appels concurrents.
Les générateurs aléatoires nécessitent un état séparé ou une synchronisation par l’appelant.
Alignez correctement les structures contenant `Quat` ou `Vec4` : leurs formes f32 sont alignées sur 16 octets.
