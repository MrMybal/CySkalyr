# CySkalyr

Bibliothèque de mathématiques 3D/4D SIMD de l'écosystème **Cyngine**, bâtie sur
[CySokl](../CySokl) et sur rien d'autre.

```text
CySokl -> CySkalyr -> Cyngine Core
```

*[English version](README.md)*

- **Une seule convention** : repère main gauche, Z vers le haut, +X vers l'avant, +Y à droite ;
  1 unité = 1 cm ; vecteurs colonnes ; profondeur inversée. Voir
  [docs/Conventions.md](docs/Conventions.md).
- **Grands mondes** : positions du monde en f64, rendu en f32 relatif à la caméra.
- **Déterministe** : chaque résultat est spécifié au bit près, sur tous les compilateurs, tous les
  systèmes et tous les processeurs, à la compilation comme à l'exécution (pas de fast-math, pas
  de contraction FMA, ses propres fonctions élémentaires `constexpr`).
- **SIMD à deux étages** : types inline 128 bits (SSE2 / NEON), et noyaux par lots choisis à
  l'exécution parmi SSE2, SSE4.2, AVX2, AVX-512 ou NEON, qui rendent tous les mêmes bits.
- C++20, CMake 3.24+, licence MIT. Ni exception, ni RTTI, ni allocation.

## Aperçu

```cpp
#include <cyskalyr/CySkalyr.h>
using namespace cyskalyr;

// Conventions
static_assert(cross(Vec3::forward(), Vec3::right()) == Vec3::up());       // main gauche, Z en haut
const Quat aDroite = toQuat(Rotator::fromDegrees(0.0f, 90.0f, 0.0f));     // tangage, lacet, roulis
const Transform monde = parent * local;                                   // applique `local` d'abord

// Une caméra loin de l'origine
const DVec3 origine = snapOrigin(positionCameraMonde);
const Mat4 vue = viewMatrix(toCameraRelative(positionCameraMonde, origine), rotationCamera);
const Mat4 projection = perspectiveReversedZ(radians(70.0f), aspect, 10.0f, ClipSpaceY::Up);
const Frustum frustum = Frustum::fromViewProjection(projection * vue);

// Des tableaux entiers, sur le jeu d'instructions le plus large de la machine
worldToCameraRelative(positionsMonde, origine, positionsRelatives, nombre);
const usize visibles = cullAabbs(frustum, boites, bitsVisibles, nombre);

// Un aléatoire reproductible
cysokl::Pcg32 rng(graine);
const Vec3 direction = inCone(rng, Vec3::up(), radians(25.0f));
```

## Contenu

| Module | Contenu |
|---|---|
| `core/` | scalaires, angles, comparaisons en ulps, `sin` `cos` `tan` `asin` `acos` `atan` `atan2` `exp` `exp2` `log` `log2` `log10` `log1p` `pow` `sqrt` `cbrt` `tanh` déterministes, `ldexp` / `frexp` exacts ; `cyskalyr::fast::` pour les versions de la plateforme, plus rapides et non spécifiées |
| `simd/` | `Float4`, `Mask4` : SSE2, NEON ou scalaire, mêmes résultats |
| `linear/` | `Vec2/3/4`, `IVec2/3/4`, `Quat`, `Mat3`, `Mat4`, `Mat3x4`, `Transform`, `RigidTransform` (sans échelle), `Rotator` et leurs homologues f64 ; décomposition de matrice, swing-twist, vecteurs de rotation, intégration d'une vitesse angulaire, quaternions duaux |
| `conventions/` | matrices de vue, projections à profondeur inversée, pixels et rayons de picking, conversions vers les repères glTF / Unity / Blender / Unreal |
| `geom/` | `Aabb`, `Sphere`, `Plane`, `Ray`, `Segment`, `Triangle`, `Capsule`, `Obb`, `Frustum`, lancers de rayon (aussi avec un rayon préparé pour de nombreuses boîtes), points les plus proches, balayages de sphère / capsule / boîte, cône de normales d'un meshlet |
| `lwc/` | monde f64 vers caméra f32, bornes conservatrices, origine flottante, coordonnées de secteur 64 bits, `WorldRigidTransform` (la pose d'un corps rigide : position f64, rotation f32) |
| `batch/` | noyaux sur tableaux (transformations, produits de matrices, positions relatives à la caméra, culling par frustum avec ou sans cône de normales, bornes d'un nuage de points, un rayon ou une boîte contre de nombreuses boîtes) avec dispatch à l'exécution ; multiplication-addition fusionnée sur demande, appel par appel |
| `random/` | lois uniforme, normale, exponentielle, directions, rotations, points dans des formes, mélange, tirage pondéré ; hachage de compteur sans état (identique dans un shader), Halton |
| `extra/` | `Color` / `Color8` (sRGB exact), flottants `Half`, fonctions d'accélération et splines |

## Construire

```bash
python scripts/build.py                          # Release + tests (CySokl est trouvé automatiquement)
python scripts/build.py --install-prefix build/install
python scripts/validate.py --wsl                 # matrice complète : Windows + WSL, sanitizers, installation, consommateur
python scripts/build_android.py [--run-tests]    # Android ARM64 avec le NDK
```

Ou directement avec CMake :

```bash
cmake -S . -B build/release -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=<préfixe CySokl>
cmake --build build/release && ctest --test-dir build/release
```

Depuis un autre projet :

```cmake
find_package(CySkalyr 0.10 CONFIG REQUIRED)
target_link_libraries(app PRIVATE CySkalyr::CySkalyr)
```

Options : `CYSKALYR_BUILD_TESTS`, `CYSKALYR_BUILD_EXAMPLES`, `CYSKALYR_BUILD_MEASUREMENTS`,
`CYSKALYR_BUILD_SHARED`, `CYSKALYR_SANITIZE_ADDRESS`, `CYSKALYR_SANITIZE_THREAD`,
`CYSKALYR_WARNINGS_AS_ERRORS`, `CYSKALYR_SIMD_FORCE_SCALAR`, `CYSKALYR_PROPAGATE_FP_CONTRACT`,
`CYSKALYR_INSTALL`.

## Documentation

| Document | Sujet |
|---|---|
| [docs/ExecutionPlan.md](docs/ExecutionPlan.md) | plan et état du projet (en français) |
| [docs/Conventions.md](docs/Conventions.md) | axes, matrices, rotations, projections, unités |
| [docs/SimdAndDeterminism.md](docs/SimdAndDeterminism.md) | pourquoi les résultats sont reproductibles, les étages SIMD, les tolérances |
| [docs/LargeWorldCoordinates.md](docs/LargeWorldCoordinates.md) | mondes en f64, rendu relatif à la caméra, origine flottante |
| [docs/Architecture.md](docs/Architecture.md) | organisation, règles de conception, plateformes |
| [docs/ConsumerHandoff.md](docs/ConsumerHandoff.md) | le contrat pour Cyngine Core |
| [docs/Validation.md](docs/Validation.md) | ce qui est testé, précision et vitesse mesurées, ce qui n'est pas vérifié |

Hormis le plan d'exécution et ce fichier, la documentation et les commentaires du code sont en
anglais.

## État

Version 0.10.0. Vérifiée sous Windows x64 (MSVC, clang-cl) et Linux x64 (GCC, Clang), avec les
sanitizers, en statique et en partagé, et sur un appareil Android ARM64 (NEON), avec partout les
mêmes empreintes de résultats. Non vérifié : macOS (jamais construit), Windows ARM64 au-delà d'un
contrôle syntaxique. L'état exact est dans
[docs/Validation.md](docs/Validation.md).

Licence MIT — Copyright (c) 2026 MrMybal CyberAlien.
