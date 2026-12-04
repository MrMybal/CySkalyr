# CySkalyr — Plan d'Architecture & Spécification Complète

> **Document de référence & brief d'implémentation** de **CySkalyr**, la librairie de maths 3D/4D
> SIMD de l'écosystème **Cyngine**, bâtie uniquement sur **CySokl 0.3**.
>
> **État : conventions validées le 2026-11-29** (section 4, choix recommandés retenus tels quels).
> L'implémentation a suivi la feuille de route de la section 6, jalon par jalon : **les jalons 0 à 7
> sont terminés**, ainsi que les jalons 8 à 11 ajoutés à la demande des bibliothèques en
> cours de migration (état détaillé en section 8, preuves dans [Validation.md](Validation.md)).

---

## 1. Vision & positionnement

```text
CySokl   (socle, 0 dépendance : types, macros, CPU/SIMD, Result, conteneurs, PRNG, TypeId)
   │
CySkalyr (maths 3D/4D SIMD, LWC, main gauche Z haut, 1.0 = 1 cm)        ← ce dépôt
   │
Cyngine Core (modules, jobs, mémoire, scène, rendu...)
```

* **Fait** : scalaires (constantes, clamp, lerp, comparaisons approchées, angles, fonctions
  transcendantes déterministes), `Vec2/3/4`, `Quat`, `Mat3`, `Mat4`, affine `Mat3x4`, `Rotator`,
  `Transform`, couche SIMD portable 128 bits, géométrie et intersections, noyaux par lots avec
  dispatch à l'exécution, LWC (monde f64 → caméra f32, changement d'origine), distributions
  aléatoires sur `cysokl::Pcg32`, intégration socle (`hash()`, `CY_STABLE_TYPE_NAME`) ; depuis
  le jalon 7 : pixels et rayons de picking, décomposition de matrice, tests balayés (sphère,
  capsule, boîte), multiplication-addition fusionnée sur demande dans les noyaux ; depuis les
  jalons 8 et 9, ce que Cyphys et Cyprism ont demandé en migrant : rayon préparé et requêtes sur
  les boîtes d'un nœud de hiérarchie, swing-twist, intégration d'une vitesse angulaire, base
  orthonormée, racine cubique, culling de sphères avec cône de normales, bornes d'un nuage de
  points.
* **Rôle dans l'écosystème** : CySkalyr est la base mathématique commune de toutes les
  bibliothèques Cyngine (décision du 2026-11-30), et plus seulement de Cyngine Core. Une
  bibliothèque qui a besoin d'une fonction absente la demande ici au lieu de la réécrire chez
  elle. Le repère ne change pas : +X avant, +Y droite, +Z haut, main gauche, 1 unité = 1 cm.
* **Ne fait PAS** : aucune détection CPU, macro `CY_*`, primitif, PRNG ou conteneur redéfini
  (tout vient de CySokl) ; pas de physique, d'animation (courbes à clés, squelettes), de
  structures spatiales (BVH, octree), de science des couleurs avancée, de sérialisation.
* **Dépendance unique** : `CySokl::CySokl` (`find_package(CySokl 0.3 CONFIG REQUIRED)`).
  CySokl n'est jamais modifié depuis ce dépôt.

---

## 2. Standards d'ingénierie (alignés sur CySokl)

* **Langage & build** : C++20, CMake 3.24+, Ninja, licence MIT, Copyright (c) 2026 MrMybal
  CyberAlien. Cible exportée **`CySkalyr::CySkalyr`** (`find_package(CySkalyr CONFIG REQUIRED)`),
  statique par défaut, partagée avec `CYSKALYR_BUILD_SHARED=ON`.
* **Plateformes** : Windows x64 (MSVC, clang-cl), Linux x64 (GCC, Clang), macOS (arm64 / x64),
  Android ARM64 (NDK).
* **Drapeaux** : exactement ceux de `cysokl_apply_compiler_flags` (`/W4 /permissive- /fp:precise`,
  `-Wall -Wextra -Wpedantic -Wconversion -Wsign-conversion -Wshadow -Wold-style-cast ...`,
  `-fno-fast-math`), avertissements traités comme erreurs, plus : sans exceptions, sans RTTI
  (`/EHs-c- /GR-`, `-fno-exceptions -fno-rtti`) et sans contraction FMA (convention 9).
* **Interdits** (vérifiés par `scripts/validate.py`) : `-march=native`, `-mtune=native`,
  `-ffast-math`, `-Ofast`, `/fp:fast`, tout téléchargement au configure, toute dépendance autre
  que CySokl.
* **Headers publics** : aucun header OS. Les intrinsics (`<emmintrin.h>`, `<arm_neon.h>`) ne sont
  inclus **que** par les fichiers de `include/cyskalyr/simd/` ; la vérification d'hygiène
  l'impose. Chaque header public compile seul, deux fois, avertissements en erreurs.
* **Macros** : aucune macro `CY_*` n'est redéfinie. On réutilise `CY_FORCEINLINE`,
  `CY_VECTORCALL`, `CY_RESTRICT`, `CY_ALIGN`, `CY_SIMD_ALIGN`, `CY_ASSUME_ALIGNED`,
  `CY_ASSERT_MSG`, `CY_ENSURE`, `CY_STABLE_TYPE_NAME`, `CY_DLL_EXPORT/IMPORT`,
  `CYSOKL_SIMD_*`, `CYSOKL_ARCH_*`.
* **Nommage** (conventions CySokl) : types `PascalCase`, fonctions `camelCase`, constantes
  `kPascalCase`, membres privés `trailing_`. Les composantes publiques des agrégats
  mathématiques sont nues (`x`, `y`, `z`, `w`).
* **Erreurs** : `cysokl::Status` / `cysokl::Result<T>`, codes à partir de **0x8100**
  (`SingularMatrix`, `NonFiniteInput`, `DegenerateInput`...). Les fonctions chaudes n'échouent
  pas : contrat vérifié par `CY_ASSERT_MSG`, variantes totales `tryInverse`, `normalizeOr`.
* **Langue** : code, commentaires et docs en anglais ; ce plan et `README.fr.md` en français.
* **Options CMake** (toutes OFF par défaut) : `CYSKALYR_BUILD_TESTS`,
  `CYSKALYR_BUILD_MEASUREMENTS`, `CYSKALYR_BUILD_EXAMPLES`, `CYSKALYR_SANITIZE_ADDRESS`,
  `CYSKALYR_SANITIZE_THREAD`, `CYSKALYR_WARNINGS_AS_ERRORS`, `CYSKALYR_BUILD_SHARED`,
  `CYSKALYR_SIMD_FORCE_SCALAR` ; `CYSKALYR_INSTALL` vaut ON quand le projet est racine.

---

## 3. Arborescence du dépôt

```text
CySkalyr/
├── CMakeLists.txt
├── CMakePresets.json
├── LICENSE, README.md, README.fr.md, VERSION.md
├── .clang-format, .gitignore, .gitattributes        # repris de CySokl
├── cmake/
│   ├── CySkalyrConfig.cmake.in                      # find_dependency(CySokl 0.3)
│   ├── CheckHeaderHygiene.cmake
│   ├── KernelFlags.cmake                            # drapeaux par ISA, par fichier
│   └── toolchains/
├── docs/
│   ├── ExecutionPlan.md                             # ce document
│   ├── Architecture.md
│   ├── Conventions.md                               # axes, matrices, quaternions, angles, projection
│   ├── SimdAndDeterminism.md                        # couche SIMD, noyaux, tolérances ULP
│   ├── LargeWorldCoordinates.md
│   ├── ConsumerHandoff.md                           # contrat pour Cyngine Core
│   └── Validation.md
├── include/cyskalyr/
│   ├── CySkalyr.h                                   # header parapluie
│   ├── core/
│   │   ├── Config.h                                 # CYSKALYR_API, options, import des primitifs
│   │   ├── Version.h
│   │   ├── Errors.h                                 # codes 0x8100+
│   │   ├── Constants.h                              # pi, epsilons, kCmPerMeter...
│   │   ├── Scalar.h                                 # min/max/clamp/saturate/lerp/remap/smoothstep...
│   │   ├── Approx.h                                 # nearlyEqual (abs/rel), ulpDistance, nearlyEqualUlps
│   │   ├── Angle.h                                  # radians/degrees, _deg, wrapAngle, deltaAngle
│   │   └── Math.h                                   # sqrt, cbrt, sin, cos, tan, asin, acos, atan, atan2, exp, log, pow
│   ├── simd/                                        # SEULS headers autorisés à inclure des intrinsics
│   │   ├── Simd.h                                   # choix du backend inline : SSE2 | NEON | scalaire
│   │   ├── Float4.h                                 # Float4, Mask4 (+ Int4 si nécessaire)
│   │   └── ScalarRounding.h                         # f64 -> i64 par une instruction (ARM64), jalon 13
│   ├── linear/
│   │   ├── Vec2.h, Vec3.h, Vec4.h
│   │   ├── Vec3A.h                                  # trois f32 dans un registre (16 octets), jalon 22
│   │   ├── Vec3Wide.h                               # Vec3Wide, Mat3Wide : quatre vecteurs ou matrices côte à côte, jalon 22
│   │   ├── Quat.h, Rotator.h
│   │   ├── Mat3.h, Mat4.h, Mat3x4.h
│   │   ├── Transform.h
│   │   ├── Decomposition.h                          # matrice -> translation, rotation, échelle
│   │   └── DualQuat.h                               # rotation + translation, mélange sans perte de volume
│   ├── conventions/
│   │   ├── Projection.h                             # lookBasis, lookAt, viewMatrix, perspective / ortho reversed-Z
│   │   ├── Screen.h                                 # Viewport, pixels <-> NDC, worldToScreen, screenRay
│   │   └── CoordinateSystems.h                      # conversions glTF, Unity, Blender (axes + unités)
│   ├── lwc/
│   │   ├── WorldCoords.h                            # monde f64 -> caméra f32, changement d'origine
│   │   └── Sectors.h                                # coordonnées de secteur i64
│   ├── geom/
│   │   ├── Aabb.h, Sphere.h, Plane.h, Obb.h, Frustum.h
│   │   ├── Ray.h                                    # Ray + Segment
│   │   ├── Triangle.h                               # Triangle + Capsule, points les plus proches
│   │   ├── Intersections.h                          # lancers de rayon, classification par un plan
│   │   ├── Sweeps.h                                 # sphère, capsule ou boîte en translation
│   │   └── NormalCone.h                             # cône de normales d'un groupe de triangles
│   ├── batch/
│   │   ├── Kernels.h                                # API par lots (pointeurs + tailles, SoA / AoS)
│   │   └── Dispatch.h                               # selectKernels, activeKernelBackend, hasKernelBackend
│   ├── random/
│   │   ├── Distributions.h                          # sur cysokl::Pcg32 / Xoshiro256
│   │   └── Sequences.h                              # hachage de compteur sans état, Halton
│   └── extra/                                       # selon la convention 8
│       ├── Color.h, Curves.h, Half.h, Packing.h
├── src/
│   ├── core/Version.cpp
│   ├── batch/Dispatch.cpp                           # table de pointeurs choisie une fois
│   └── kernels/
│       ├── Wide.h                                   # types larges internes, un namespace par ISA
│       ├── KernelsImpl.inl                          # code générique unique, inclus par chaque TU
│       ├── KernelsScalar.cpp                        # référence
│       ├── KernelsSse2.cpp, KernelsSse42.cpp, KernelsAvx2.cpp, KernelsAvx512.cpp
│       ├── KernelsNeon.cpp
│       └── KernelsAvx2Fma.cpp, KernelsAvx512Fma.cpp, KernelsNeonFma.cpp   # KernelArithmetic::Fused
├── examples/
│   ├── CameraAndCulling.cpp                         # caméra lointaine, LWC, culling par lots
│   ├── TransformsAndConventions.cpp                 # axes, rotations, hiérarchie, import glTF
│   └── DeterministicRandomAndCurves.cpp             # aléatoire reproductible, couleurs, Half, courbes
├── tests/
│   ├── TestHarness.h                                # repris de CySokl (namespace cyskalyr::test)
│   ├── Contracts.cpp                                # tailles, alignements, static_assert constexpr
│   ├── ScalarMathRegression.cpp
│   ├── SimdLayerRegression.cpp
│   ├── LinearAlgebraRegression.cpp                  # vecteurs
│   ├── RotationAndMatrixRegression.cpp              # quaternions, matrices, transformations, Rotator
│   ├── ConventionsRegression.cpp                    # caméra, projections, repères
│   ├── GeometryRegression.cpp
│   ├── LwcRegression.cpp
│   ├── EngineToolsRegression.cpp                    # écran, décomposition, distances, balayages
│   ├── PhysicsToolsRegression.cpp                   # rayon préparé, swing-twist, intégration, base
│   ├── MigrationToolsRegression.cpp                 # boîtes, segments, secteurs, codage, quaternions duaux
│   ├── KernelParityRegression.cpp
│   ├── RandomAndExtrasRegression.cpp
│   ├── RegisterAndWideRegression.cpp                # Vec3A, Vec3Wide, Mat3Wide, recouvrement de boîtes sans branche
│   ├── NoExceptionsSmoke.cpp
│   ├── Measurements.cpp
│   └── consumer/                                    # consommateur find_package hors arbre
├── scripts/
│   ├── build.py, validate.py, build_android.py      # repris de CySokl
│   ├── gen_math_tables.py, gen_math_reference.py    # constantes et vecteurs de référence (mpmath)
│   └── check_kernel_symbols.py                      # symboles exportés et code machine des TU de noyaux
└── third_party/manifest.json                        # vide
```

---

## 4. Conventions validées ✅

Chaque convention donne le choix retenu, sa raison, et l'alternative écartée.

### 4.1 Axes ✅

**Retenu : +X avant, +Y droite, +Z haut**, main gauche, `1.0 = 1 cm`.

* C'est la seule base « Z haut, main gauche » où l'avant et la droite sont des axes positifs ;
  elle est identique à celle d'Unreal Engine, donc les habitudes et les exports DCC existants
  s'appliquent sans conversion.
* Conséquence figée par `static_assert` : `cross(forward, right) == up`. La formule du produit
  vectoriel est la formule usuelle, seule son interprétation géométrique est « main gauche ».
* Constantes : `kCmPerMeter = 100`, `kMetersPerCm = 0.01`, `kCmPerKm = 100000`.

### 4.2 Matrices ✅

**Retenu : vecteurs colonne, stockage par colonnes, `v' = M * v`, composition de droite à
gauche** (`M = T * R * S` applique l'échelle, puis la rotation, puis la translation).

* **Une seule règle pour toute la librairie** : l'opérande de droite s'applique en premier, pour
  les matrices, les quaternions (`a * b` applique `b` puis `a`) et les transformations
  (`parent * local`). Unreal mélange les deux sens (`FTransform` de gauche à droite, `FQuat` de
  droite à gauche), source classique d'erreurs.
* C'est la convention de glTF, GLSL / SPIR-V, de la littérature et de la plupart des librairies
  (GLM, Eigen, Jolt) : les formules se recopient telles quelles, et le code CPU se lit comme le
  shader.
* Disposition mémoire : `Mat4` = 4 colonnes `Vec4` (64 octets, alignée 16), translation dans les
  flottants 12, 13, 14. **Cette disposition est identique à celle d'Unreal / DirectXMath**
  (vecteurs ligne, stockage par lignes) : l'envoi au GPU ne dépend pas du choix.
* Accès : `m[c]` renvoie la colonne `c`, `m.at(row, col)` un élément.
* `Mat3` = 3 colonnes `Vec3` (36 octets). `Mat3x4` (affine) = les 3 premières lignes de la
  `Mat4` équivalente, stockées en 3 lignes `Vec4` (48 octets, alignée 16) : c'est le format
  compact attendu par les tampons d'instances, les palettes de skinning et
  `VkTransformMatrixKHR`.
* **Alternative** : vecteurs ligne « à la Unreal » (`v * M`, `Local * Parent`). Même mémoire,
  ordre de lecture inversé. À choisir si la mémoire musculaire Unreal prime sur la cohérence
  avec les quaternions et les shaders.

### 4.3 Quaternions ✅

**Retenu : composantes `(x, y, z, w)`, `w` en dernier ; produit de Hamilton ; rotation
positive selon la règle de la main gauche.**

* `(x, y, z, w)` est l'ordre mémoire de glTF, Unreal, DirectXMath, Jolt : `Quat` se charge
  directement dans un registre et se copie tel quel vers ces formats. Identité `(0, 0, 0, 1)`.
* `a * b` applique `b` puis `a`, et `toMat3(a * b) == toMat3(a) * toMat3(b)` (cohérent avec 4.2).
* Sens positif : formules usuelles (`q = (axe * sin(θ/2), cos(θ/2))`) lues dans un repère main
  gauche, donc **sens horaire quand l'axe pointe vers l'observateur**. Exemple figé par test :
  +90° autour de +Z envoie l'avant (+X) sur la droite (+Y), c'est-à-dire tourner à droite.
* `Quat` et `DQuat` sont supposés unitaires par les fonctions de rotation (assertion en debug).

### 4.4 Angles et `Rotator` ✅

**Retenu : radians partout, sans types `Radians` / `Degrees` ; un `Rotator` en degrés.**

* Tout paramètre ou retour d'angle `f32` / `f64` est en radians. Des types forts alourdiraient
  chaque signature et les noyaux par lots pour un gain faible ; la sûreté vient des littéraux
  (`90.0_deg` donne des radians) et de `radians()` / `degrees()`.
* **`Rotator` existe** (pitch, yaw, roll), seul type qui stocke des **degrés** : il sert à
  l'édition, à l'affichage et à la sérialisation, où `90` doit rester exactement `90` et où
  l'enroulement (`720°`) a un sens. Il se construit uniquement par fabriques nommées
  (`Rotator::fromDegrees(p, y, r)`, `Rotator::fromRadians(p, y, r)`) pour que l'unité soit visible à
  l'appel.
* Signes identiques à `FRotator` : **yaw + = tourner à droite**, **pitch + = lever le nez**,
  **roll + = sens horaire vu de derrière**. Composition : roll, puis pitch, puis yaw
  (`R = Rz(yaw) * Ry(-pitch) * Rx(-roll)` avec les rotations de 4.3). Conversions
  `Rotator ↔ Quat ↔ Mat3` testées en aller-retour ; les calculs internes se font en `Quat`.

### 4.5 Projection et espace de vue ✅

**Retenu : profondeur `[0, 1]` inversée (near → 1, far → 0), plan lointain infini par
défaut.**

* Avec un tampon de profondeur flottant 32 bits, le reversed-Z répartit la précision de façon
  quasi uniforme et supprime le z-fighting à grande distance : indispensable avec le LWC.
  `[0, 1]` est la plage native de Vulkan, Direct3D et Metal. Variantes à plan lointain fini et
  orthographique fournies.
* **Espace de vue = repère de la caméra dans les axes du moteur** (la caméra regarde vers +X,
  +Y à droite, +Z en haut). La matrice de vue est l'inverse rigide de la transformation de la
  caméra, sans permutation d'axes cachée ; c'est la projection qui envoie `(Y, Z, X)` vers
  `(clip.x, clip.y, clip.w)`.
* **Axe Y du NDC** : paramètre explicite `ClipSpaceY::Up` (Direct3D, Metal, WebGPU, Vulkan avec
  viewport à hauteur négative) ou `ClipSpaceY::Down` (Vulkan natif). Pas de valeur par défaut
  implicite.
* **Alternative** : profondeur standard `[0, 1]` ou `[-1, 1]` (OpenGL) : fournie seulement si un
  backend en a besoin.

### 4.6 Précision et LWC ✅

**Retenu : jeu complet en f32, jeu f64 homologue par gabarit, `DTransform` tout en f64 pour
le monde, f32 relatif à la caméra pour le rendu.**

* Les types sont des gabarits instanciés pour `f32` et `f64` seulement, avec alias :

  | f32 (local, caméra, rendu) | f64 (monde) | Taille f32 / f64 (octets) |
  |---|---|---|
  | `Vec2`, `Vec3`, `Vec4` | `DVec2`, `DVec3`, `DVec4` | 8, 12, 16 / 16, 24, 32 |
  | `Quat` | `DQuat` | 16 / 32 |
  | `Mat3`, `Mat4`, `Mat3x4` | `DMat3`, `DMat4`, `DMat3x4` | 36, 64, 48 / 72, 128, 96 |
  | `Transform` | `DTransform` | 48 / 80 |
  | `Aabb`, `Sphere`, `Plane`, `Ray` | `DAabb`, `DSphere`, `DPlane`, `DRay` | |
  | `Obb`, `Frustum`, `Segment`, `Triangle`, `Capsule`, `Rotator` | — (f32 seulement) | |

  S'y ajoutent `IVec2`, `IVec3`, `IVec4` (`i32`, opérations entières de base).
* `Vec4`, `Quat`, `Mat4`, `Mat3x4`, `Transform` en f32 sont alignés sur 16 octets et reposent
  sur `Float4` ; les types f64 gardent l'alignement naturel (8) et un code scalaire que le
  compilateur vectorise.
* **Comment `Transform` porte le LWC** : la transformation monde d'une entité est un
  `DTransform` (translation `DVec3`, rotation `DQuat`, échelle `DVec3`). La rotation est aussi
  en f64 parce qu'un `Quat` f32 a une erreur angulaire d'environ 6e-8 rad : négligeable sur un
  objet, mais 40 cm de tremblement sur un bras de levier de la taille d'un rayon planétaire.
  `Transform` (f32) sert au local, aux os, aux particules et à tout ce qui est relatif à la
  caméra.
* **Passage au rendu** : `toCameraRelative(DTransform, DVec3 cameraOrigin)` soustrait en f64 puis
  réduit en f32 (`Transform`, `Mat3x4` ou `Mat4`) ; la matrice de vue n'a alors plus de
  translation. Un noyau par lots fait la même chose sur des tableaux de positions.
* **Changement d'origine** : `rebase(position, ancienneOrigine, nouvelleOrigine)` et une origine
  flottante alignée sur une grille (décalages exactement représentables, donc sans saut).
* Portée : en f64 à 1 cm l'unité, la précision reste meilleure que 0,1 mm jusqu'à environ
  4,5e8 km de l'origine (3 unités astronomiques).
* **Alternative** : transformation hybride (translation f64, rotation et échelle f32, 64
  octets), plus compacte et plus rapide, mais imprécise sur les grands bras de levier.
  **Hors périmètre proposé** : coordonnées par secteurs `i64` (échelle galactique), à ajouter
  plus tard si le besoin apparaît.

### 4.7 Namespace et préfixe ✅

**Retenu : namespace `cyskalyr`, macros `CYSKALYR_*`, dossier d'inclusion `cyskalyr/`.**

* Même schéma que CySokl : `CYSKALYR_*` pour la configuration et l'identification (toujours
  définies à 0 ou 1), aucune nouvelle macro `CY_*` (cet espace reste celui du socle).
* Les primitifs viennent de `using namespace cysokl::primitives;` dans `cyskalyr` : on écrit
  `cyskalyr::f32` sans rien redéfinir. Littéraux dans `cyskalyr::literals`.
* Noms stables : `CY_STABLE_TYPE_NAME(cyskalyr::Vec3, "CySkalyr.Vec3")`, etc.
* Bibliothèque `cyskalyr.lib` / `libcyskalyr.a` (`cyskalyrd` en Debug), `CYSKALYR_API` pour le
  build partagé.

### 4.8 Périmètre ✅

| Sujet | Proposition | Raison |
|---|---|---|
| Couleurs | **Dedans, minimal** : `LinearColor` (4 × f32), `Color8` (RGBA8 sRGB), conversions sRGB ↔ linéaire exactes, HSV, empaquetage | type de vocabulaire partagé par le rendu, le debug-draw et les outils ; le reste (ACES, OKLab, espaces colorimétriques) appartient au moteur de rendu |
| Courbes | **Dedans, sans état** : easings, Bézier quadratique / cubique, Hermite, Catmull-Rom, amortissement critique | fonctions pures sur les vecteurs ; les courbes à clés et leur édition relèvent de l'animation |
| Bruit procédural | **Dehors pour 0.1** | sujet autonome et vaste (Perlin, simplex, Worley, fBm, dérivées, versions SIMD) qui retarderait le cœur ; l'infrastructure de noyaux le rendra facile à ajouter ensuite |
| `Half` (float16) | Dedans, petit | formats GPU et compression de sommets ; F16C / NEON |
| `Segment`, `Triangle`, `Capsule` | Dedans | nécessaires aux tests d'intersection (rayon-triangle) et aux personnages |
| Vecteurs entiers `IVec2/3/4` | Dedans, minimal | coordonnées de tuiles, tailles de viewport |
| Quaternions duaux | Dehors | utile seulement au skinning, à traiter avec l'animation |
| Secteurs `i64` | Dehors pour 0.1, **ajoutés au jalon 10** (`lwc/Sectors.h`) | cinq bibliothèques en avaient chacune une variante incompatible ; ils nomment des régions et ne remplacent pas l'origine flottante de 4.6 |

### 4.9 Déterminisme et tolérances ✅ (point ajouté)

**Retenu : parité bit à bit entre tous les backends, donc pas de contraction FMA.**

* Les opérations IEEE de base (`+ − × ÷ √`, min, max) sont arrondies correctement partout. Si
  chaque noyau exécute les mêmes opérations dans le même ordre que la référence scalaire, le
  résultat est **identique au bit près** sur Scalar, SSE2, SSE4.2, AVX2, AVX-512 et NEON. Un jeu
  rejoué ou simulé en réseau ne dépend alors pas du processeur.
* Cela impose : pas de FMA implicite (`-ffp-contract=off`, `/fp:precise`), pas de `rsqrtps` /
  `rcpps` (résultats différents entre Intel et AMD), pas de réassociation. Coût estimé : 10 à
  20 % sur certains noyaux AVX2 par rapport à une version FMA.
* Le code inline des headers est compilé chez le consommateur : `CySkalyr::CySkalyr` propage
  `-ffp-contract=off` (GCC / Clang) en option d'interface, désactivable. C'est la seule option
  de compilation propagée.
* Les fonctions transcendantes sont implémentées dans CySkalyr (polynômes, uniquement
  `+ − ×`), `constexpr`, identiques sur tous les compilateurs.

| Famille | Tolérance |
|---|---|
| Noyaux par lots, tous backends, face à la référence scalaire | **0 ULP** (égalité binaire ; masques de culling identiques) |
| `Float4` SSE2 / NEON face au repli scalaire | 0 ULP |
| `sqrt` à l'exécution et en `constexpr` | 0 ULP (arrondi correct) |
| `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `exp`, `log`, `pow` en f32 | objectif ≤ 1 ULP de la valeur exacte ; identiques entre plateformes |
| Les mêmes en f64 | objectif ≤ 2 ULP ; identiques entre plateformes |

  Les bornes mesurées seront consignées dans `docs/Validation.md`. L'identité entre plateformes
  est vérifiée par des empreintes XXH64 de référence embarquées dans les tests.
* **Alternative** : autoriser le FMA dans les noyaux AVX2 / AVX-512 / NEON, avec une tolérance
  de quelques ULP et des résultats qui dépendent du processeur.

### 4.10 Empaquetage et variantes de CySokl ✅ (point ajouté)

* **Statique et partagé** : `CYSKALYR_BUILD_SHARED` suit la règle « une seule copie de CySokl
  par processus ». CySkalyr partagé exige un CySokl partagé (sinon la DLL embarquerait sa
  propre copie de l'état CPU) : la combinaison inverse est refusée au configure.
* **Constat** : les quatre préfixes installés de CySokl sont en 0.2.0 mais n'exportent que la
  configuration **Release**. Un build MSVC Debug (`/MDd`) ne peut pas se lier à `cysokl.lib`
  Release (`/MD`, erreur LNK2038), et les builds ASan / TSan gagnent à avoir un CySokl
  instrumenté.
* **Retenu** : `scripts/validate.py` construit les variantes manquantes de CySokl **hors de
  son arbre**, dans `CySkalyr/build/deps/`, à partir des sources de
  `../CySokl` (lecture seule, rien n'est écrit dans CySokl). Les quatre
  préfixes existants servent aux configurations Release et à l'étape installation +
  consommateur.
* **Alternative** : installer la configuration Debug dans `CySokl/build/install` (écrit dans le
  dossier de build de CySokl).

### 4.11 Arithmétique fusionnée au choix de l'appelant ✅ (ajout du jalon 7)

**Retenu : le FMA est proposé appel par appel, uniquement dans les noyaux par lots, et n'est
jamais le comportement par défaut.**

* Chaque noyau qui multiplie accepte un dernier argument `KernelArithmetic::Exact` (défaut) ou
  `KernelArithmetic::Fused`. `Exact` reste le contrat de 4.9 : mêmes bits partout. `Fused` utilise
  l'instruction de multiplication-addition fusionnée là où le processeur l'a (AVX2, AVX-512,
  NEON) ; sur un niveau sans FMA (scalaire, SSE2, SSE4.2) il exécute le noyau exact.
* Le choix est fait à l'appel, pas à la compilation ni par un état global : un moteur peut garder
  `Exact` pour la simulation et le réseau, et passer `Fused` pour ce qui ne sert qu'à l'affichage
  (culling, particules), dans le même binaire et au même moment sur deux threads.
* Les fusions sont écrites explicitement (intrinsics), aux mêmes endroits dans toutes les unités :
  le résultat `Fused` est donc lui aussi identique au bit près entre toutes les machines qui ont
  le FMA, et entre compilateurs (vérifié : même empreinte sur AVX2, AVX-512 et NEON, avec cinq
  chaînes de compilation). Il diffère du résultat `Exact` dans un cas sur cinq environ, de
  quelques erreurs d'arrondi au plus, et de celui des vieux processeurs x86 sans FMA.
* Gain mesuré : 10 à 20 % sur les points entrelacés, les positions clip et les produits de
  matrices en x86-64, rien sur les tableaux séparés ni sur le culling en AVX-512 ; 20 à 30 % sur le
  produit `Mat4` et le culling de l'appareil ARM64. C'est une option de rendu, pas un argument
  pour renoncer à la reproductibilité.
* **Hors périmètre, volontairement** : le FMA dans le code inline des headers (`Float4`,
  `Mat4 * Mat4` unitaire, fonctions élémentaires). Ce code est compilé chez le consommateur pour
  le niveau de base de l'architecture (pas de FMA sur x86-64), et il doit donner le même résultat
  à la compilation (`constexpr`) et à l'exécution.

---

### 4.12 Exact par défaut, rapide sur demande ✅ (ajout du jalon 11)
Règle posée le 2026-11-30 : **le déterminisme est le choix par défaut de CySkalyr, pas une
obligation.** Partout où la version reproductible au bit près coûte sensiblement plus cher que ce
que la plateforme sait faire, la bibliothèque offre l'autre version, et c'est l'appelant qui
choisit, appel par appel :

| Domaine | Exact (défaut) | Rapide (sur demande) |
|---|---|---|
| Fonctions élémentaires | `cyskalyr::sin(x)`… (`core/Math.h`) | `cyskalyr::fast::sin(x)`… (`core/FastMath.h`) : la bibliothèque C de la plateforme, ou un polynôme court (4.14) |
| Vecteurs, quaternions, matrices (ajout du jalon 18) | `normalize`, `a * b`, `rotate`, `slerp`, `inverse` | `fast::normalize`, `fast::multiply`, `fast::rotate` (jalon 20), `fast::slerp`, `fast::inverse` (4.14) |
| Noyaux par lots | `KernelArithmetic::Exact` | `KernelArithmetic::Fused` (4.11) |

* Le choix est toujours explicite et local : ni option de compilation, ni état global, ni
  bascule implicite. Un lecteur voit dans le code quelle version est appelée.
* La version rapide ne garantit pas les bits : ils peuvent changer d'une plateforme, d'un
  compilateur ou d'une version de bibliothèque C à l'autre, et entre la compilation et
  l'exécution. Elle garde les valeurs spéciales et reste à quelques valeurs représentables de
  la version exacte.
* Usage proposé à toutes les bibliothèques Cyngine : exact pour ce qu'une autre machine ou une
  autre exécution doit reproduire (simulation, réseau, rejeux, données sauvegardées ou cuites,
  empreintes) ; rapide pour ce qui est consommé sur place puis oublié (échantillons audio, effets,
  interface, formes de debug, ce qui n'est qu'affiché).
* Toute fonction coûteuse ajoutée par la suite (bruit, noyaux d'animation…) suivra la même règle.

### 4.13 Fonctions élémentaires sur des tableaux ✅ (ajout du jalon 17)
Demande du 2026-12-03, après le comparatif `benchmarks/versus` : sur un tableau, `sin`, `exp` ou
`log` exacts coûtaient 4 à 15 fois les bibliothèques qui calculent 4, 8 ou 16 valeurs à la fois.
Les deux choix ci-dessous ont été laissés à l'agent (« je ne sais pas ce qui est le mieux ») et
retenus sur sa recommandation.
* **Forme** : des surcharges du nom scalaire, avec la même règle exact / rapide que 4.12 :
  `cyskalyr::sin(in, out, count)` et `cyskalyr::fast::sin(in, out, count)`, déclarées dans
  `batch/ArrayMath.h`. `sinCos(in, sines, cosines, count)` rend les deux d'une seule réduction.
* **Exact** : chaque élément reçoit **les bits de la fonction scalaire** (`cyskalyr::sin(f32)`),
  sur tous les paliers et à la compilation comme à l'exécution. Les fonctions f32 sont déjà
  calculées en f64 avec `+ − ×` (et une division pour `log`) : le noyau fait les mêmes opérations
  dans des voies f64 (2, 4 ou 8). Les éléments hors du domaine du noyau (|x| > 2^20 pour sin et
  cos, NaN, infinis, débordements) sont confiés à la fonction scalaire elle-même.
* **Rapide** : des polynômes en f32 (4, 8 ou 16 voies), avec FMA là où le palier l'a ; à quelques
  valeurs représentables de l'exacte, mêmes valeurs spéciales ; les bits peuvent varier d'un
  palier à l'autre (convention 4.12).
* Tableaux : toute longueur, tout alignement, `out` peut être `in` ; pas d'autre recouvrement.
* **Périmètre du jalon 17** : `sin`, `cos`, `sinCos`, `exp`, `exp2`, `log`, `log2`, en f32.
  `tan`, `atan`, `atan2` et `pow` viendront après mesure ; f64 sur demande.

### 4.14 Plus vite à bits égaux, et des versions rapides en plus ✅ (ajout du jalon 18)
Demande du 2026-12-03, après le comparatif `benchmarks/versus` : « être pratiquement au-dessus
partout, donc plus rapide ou égal partout si possible ». Plan proposé par l'agent et accepté tel
quel (« Oui, lance-le »).
* **Les bits exacts ne changent pas.** Toute accélération des fonctions exactes donne les mêmes
  bits qu'avant, sur chaque palier et à la compilation : les empreintes des tests de régression
  restent celles du jalon 17.
* **Noyau court et test d'arrondi** pour les fonctions f32 qui arrondissent un résultat f64
  (`exp`, `exp2`, `log`, `log2`, `pow`, `sin`, `cos`, `sinCos`) : un noyau f64 plus court (table
  et polynôme, erreur relative sous 2^-51) ; si sa valeur n'est pas à moins de la borne d'erreur
  du milieu de deux f32, son arrondi est celui de l'ancien calcul et il est rendu ; sinon
  l'ancien algorithme tourne (une fois sur 2^24 environ, 2^17 pour `pow`). Vérifié sur les 2^32
  arguments pour les fonctions à un argument ; pour `pow`, borne prouvée par une mesure
  exhaustive de l'écart des deux logarithmes (2^-52) plus une marge.
* **Même calcul, autrement organisé** quand c'est possible : `acos(f32)` par un seul polynôme de
  `asin` (schéma d'Estrin, sans division), `slerp(Quat)` avec ses trois sinus dans des voies f64
  (`simd/SinLanes.h`) ; mêmes bits, vérifiés sur tous les arguments concernés ou sur
  l'ensemble des cas de régression.
* **Versions rapides** (contrat 4.12 : une précision, pas des bits) :
  * `fast::sin`, `fast::cos`, `fast::sinCos`, `fast::atan2` en f32 : un polynôme court en f64,
    à 0,61 ulp au plus de l'exacte, la bibliothèque C au-delà de |x| = 2^13 et pour les valeurs
    spéciales ;
  * `fast::normalize(Vec3)` et `fast::normalize(Quat)` : estimation de la racine carrée inverse
    du processeur et un pas de Newton (`simd/Estimate.h`, espace `simd::hardware` : le contrat de
    `Float4` interdit ces instructions) ; 5 × 2^-23 en relatif au plus ;
  * `fast::inverse(Mat4)` : une division et seize multiplications ; 2 ulp au plus ;
  * `fast::slerp(Quat)` : polynômes f32 courts pour l'arc cosinus et les trois sinus ; à
    6 × 2^-24 au plus de `slerp`.
* Ce qui reste derrière d'autres bibliothèques est dit, avec la raison, dans le bilan du jalon.

## 5. Spécifications techniques clés

### 5.1 `constexpr`

Toute l'arithmétique des types est `constexpr`. Les chemins SIMD inline s'effacent derrière
`std::is_constant_evaluated()` : scalaire à la compilation, intrinsics à l'exécution, même
résultat binaire. Chaque fonction `constexpr` a au moins un `static_assert` dans les tests ;
tailles et alignements sont figés par `static_assert` dans les headers.

### 5.2 Couche SIMD à deux étages

* **Étage 1, inline, 128 bits** (`simd/Float4.h`) : `Float4` et `Mask4` sur SSE2 (x64), NEON
  (ARM64) ou repli scalaire (autres architectures, ou `CYSKALYR_SIMD_FORCE_SCALAR`). C'est le
  niveau de base de chaque architecture : aucun dispatch, aucun drapeau particulier. `Vec4`,
  `Quat`, `Mat4`, `Mat3x4` et `Transform` reposent dessus.
* **Étage 2, noyaux par lots** (`src/kernels/`) : un seul code générique (`KernelsImpl.inl`)
  instancié sur des types larges internes (4, 8 ou 16 voies), une unité de compilation par ISA
  avec ses drapeaux (table de `ConsumerHandoff.md` de CySokl), un namespace par ISA.
* **Dispatch** : table de pointeurs de fonctions choisie une fois (initialisation paresseuse,
  sûre entre threads) depuis `cysokl::activeCpuBackend()`. `cyskalyr::selectKernels()` la
  recalcule après un `cysokl::setMaxCpuBackend` : c'est ainsi que les tests et les mesures forcent
  un niveau précis. `activeKernelBackend()` dit lequel tourne, `hasKernelBackend(b)` lesquels sont
  disponibles. La table elle-même reste interne (`src/kernels/KernelTable.h`), pour que les unités
  AVX n'aient aucun header public à inclure.
* **Règle d'isolement** : une unité AVX n'inclut aucun header public ni aucun gabarit de la
  bibliothèque standard, pour qu'aucune fonction inline encodée en VEX ne puisse être choisie
  par l'éditeur de liens à la place de la version de base. `scripts/check_kernel_symbols.py`
  vérifie que ces objets ne définissent aucun symbole hors de leur namespace.

### 5.3 Noyaux fournis

| Noyau | Entrées / sorties |
|---|---|
| `transformPoints`, `transformVectors` | `Mat3x4` ou `Mat4` × tableau `Vec3` (AoS) ou SoA |
| `multiplyMat4`, `multiplyMat3x4` | deux tableaux de matrices → un tableau |
| `worldToCameraRelative` | positions f64 (SoA ou `DVec3`) − origine → `Vec3` f32 |
| `cullAabbs`, `cullSpheres` | boîtes ou sphères SoA contre un `Frustum` → masque de bits |
| `cullSpheresAndCones` | sphères et cônes de normales SoA contre un `Frustum` et un point de vue → masque |
| `intersectAabbs`, `overlapAabbs` | un rayon préparé, ou une boîte, contre des boîtes SoA par coins → masque (et distances d'entrée) ; en ligne jusqu'à 64 boîtes |
| `boundsOfPoints`, `maxDistanceSquared` | points SoA → boîte englobante, plus grande distance au carré à un centre |
| `translatePoints` | points SoA + décalage → points SoA (changement d'origine) |

Toutes les fonctions acceptent des tailles quelconques (queue traitée sans lecture hors
tableau), des pointeurs non alignés, et documentent le recouvrement autorisé.

### 5.4 Intégration socle

Chaque type public expose `constexpr u64 hash() const` (cohérent avec `==` : `+0` et `-0`
donnent la même valeur) pour `cysokl::hashOf`, et un nom stable par `CY_STABLE_TYPE_NAME`.
Les distributions aléatoires prennent n'importe quel générateur de CySokl (`Pcg32`,
`Xoshiro256`) et n'utilisent que les fonctions déterministes de `core/Math.h`.

---

## 6. Feuille de route par jalons (exécution séquentielle)

Chaque jalon se termine par `python scripts/validate.py --wsl` entièrement vert, puis par un
bilan « vérifié / non vérifié ».

### Jalon 0 — Socle du dépôt, outillage, scalaires ✅
* [x] `git init`, `LICENSE`, `.gitignore`, `.gitattributes`, `.clang-format`, `VERSION.md`.
* [x] `CMakeLists.txt` (liaison `find_package(CySokl 0.2)`, garde-fous, sanitizers, tests,
  installation, export), `CMakePresets.json`, `cmake/`.
* [x] `scripts/build.py`, `scripts/validate.py` (matrice Windows + WSL Ubuntu-24.04, variantes
  de CySokl, installation et consommateur en statique et en partagé), `tests/TestHarness.h`,
  hygiène et compilation isolée des headers, test sans exceptions.
* [x] `core/` : `Config.h`, `Version.h`, `Errors.h`, `Constants.h`, `Scalar.h`, `Approx.h`,
  `Angle.h`, `Math.h` ; tables générées par `scripts/gen_math_tables.py`.
* [x] Ajouté en cours de jalon : vecteurs de référence exacts `tests/MathReferenceVectors.h`
  (générés avec mpmath par `scripts/gen_math_reference.py`), car la libm n'est pas une
  référence fiable partout.
* **Validation** : `Contracts.cpp`, `ScalarMathRegression.cpp` (erreur en ULP de chaque
  fonction sur tout son domaine, cas `NaN` / `Inf` / `±0` / dénormalisés, `sqrt` arrondi
  correct, `static_assert`, empreintes inter-plateformes).

### Jalon 1 — Couche SIMD inline et vecteurs ✅
* [x] `simd/Simd.h`, `simd/Float4.h` (SSE2, NEON, repli scalaire).
* [x] `Vec2`, `Vec3`, `Vec4` et leurs variantes `D` et `I`, `hash()`, noms stables.
* **Validation** : `SimdLayerRegression.cpp` (chaque opération de `Float4` face au calcul
  scalaire, égalité binaire), `LinearAlgebraRegression.cpp` (vecteurs), matrice rejouée avec
  `CYSKALYR_SIMD_FORCE_SCALAR=ON`.

### Jalon 2 — Rotations, matrices, transformations, conventions ✅
* [x] `Quat`, `Rotator`, `Mat3`, `Mat4`, `Mat3x4`, `Transform` et variantes `D`.
* [x] `conventions/` : `lookBasis` / `lookAt` / `viewMatrix`, projections reversed-Z, conversions
  de repères et d'unités (glTF, Unity, Blender). Les axes vivent dans `Vec3` (`forward()`,
  `right()`, `up()`), il n'y a pas de `conventions/Axes.h`.
* [x] Ajouté en cours de jalon : `sinCosDegrees` (exact pour les multiples de 90°), qui rend
  exactes les conversions `Rotator` -> `Quat` des angles cardinaux.
* **Validation** : identités algébriques, inverses, orthonormalité, allers-retours
  `Rotator ↔ Quat ↔ Mat3`, formule fermée de `FRotator`, sens de rotation, profondeur
  `near → 1` / `far → 0`, conversions inversibles.

### Jalon 3 — Géométrie et LWC ✅
* [x] `geom/` : volumes, intersections, points les plus proches (`Segment` vit dans `Ray.h`,
  `Capsule` dans `Triangle.h` ; chaque `closestPoint` est rangé avec sa forme).
* [x] `lwc/WorldCoords.h` : conversion monde → caméra, bornes arrondies vers l'extérieur,
  changement d'origine. Guide : [LargeWorldCoordinates.md](LargeWorldCoordinates.md).
* **Validation** : `GeometryRegression.cpp` (cas analytiques, cas dégénérés, tests différentiels
  aléatoires contre des implémentations naïves), `LwcRegression.cpp` (précision mesurée à 1e12 cm
  et au-delà, changement d'origine sans saut).

### Jalon 4 — Noyaux par lots et dispatch ✅
* [x] `batch/`, `src/batch/Dispatch.cpp`, `src/kernels/*`, `cmake/KernelFlags.cmake`,
  `scripts/check_kernel_symbols.py` (symboles exportés **et** code machine : aucun FMA, registres
  larges seulement dans les unités prévues).
* **Validation** : `KernelParityRegression.cpp` : chaque noyau, pour **chaque backend
  disponible** forcé par `cysokl::setMaxCpuBackend`, comparé bit à bit à la référence scalaire
  sur toutes les tailles de 0 à 67, tous les décalages d'alignement et des données aléatoires ;
  course à l'initialisation du dispatch sous TSan ; ASan sur les queues de tableaux.

### Jalon 5 — Aléatoire et compléments ✅
* [x] `random/Distributions.h` ; `extra/` selon la convention 8 (`Color.h`, `Curves.h`, `Half.h`).
* **Validation** : `RandomAndExtrasRegression.cpp` (vecteurs de référence figés, tests
  statistiques de moyenne et de covariance, aller-retour sRGB exhaustif sur 8 bits).

### Jalon 6 — Mesures, exemples, multiplateforme, handoff ✅
* [x] `tests/Measurements.cpp` (boucle simple contre chaque niveau, sensibilité au placement
  mémoire, fonctions élémentaires contre la bibliothèque C), `examples/` (trois programmes qui
  servent aussi de tests), `scripts/build_android.py`, documentation complète, `README.md`,
  `README.fr.md`.
* [x] `docs/ConsumerHandoff.md` pour Cyngine Core, installation `build/install` et variantes
  (`install-shared`, `install-linux`, `install-linux-shared`, `install-android-arm64-v8a`).
* Corrections issues des mesures : les noyaux de matrices n'émettent plus que des accès mémoire
  de 16 octets (pire cas du produit `Mat4` ramené de 6,6 - 8 ns à 2,5 ns) ; l'unité AVX-512 traite
  les tableaux entrelacés et les matrices en vecteurs de 256 bits (elle était plus lente que
  l'unité AVX2 sur ces noyaux).
* **Validation** : matrice complète, contrôle syntaxique Windows ARM64, compilation croisée
  Android (exécution sur appareil si un appareil est branché).

### Jalon 7 — Outils de moteur manquants et arithmétique fusionnée ✅
Ajouts demandés après le bilan du jalon 6 (ce qu'un moteur réclame le plus tôt).
* [x] `conventions/Screen.h` : `Viewport`, pixels ↔ NDC, `worldToScreen`, `screenRay` (rayon de
  picking depuis l'inverse de la matrice vue-projection ; fonctionne avec le plan lointain infini,
  le plan lointain fini et l'orthographique) ; `toWorld(Ray, origine)` dans `lwc/WorldCoords.h`.
* [x] `linear/Decomposition.h` : `decompose(Mat3x4 | Mat4 | Mat3)` → translation, rotation,
  échelle, avec mesure du cisaillement et détection du miroir ; fonction totale (échelle nulle
  comprise) ; `tryDecompose` qui refuse le non fini et le cisaillement.
* [x] `geom/Triangle.h` : points les plus proches segment-triangle et segment-boîte,
  `overlaps(capsule, triangle | boîte)` ; `geom/Intersections.h` : `intersect(rayon, capsule)`.
* [x] `geom/Sweeps.h` : sphère ou capsule en translation contre plan, sphère, capsule, boîte
  alignée, triangle ; boîte alignée contre boîte alignée. Résultat : instant du premier contact
  dans `[0, 1]`, point et normale. Méthode analytique (somme de Minkowski découpée en faces
  décalées et en capsules d'arêtes), sans itération.
* [x] Noyaux : unités `KernelsAvx2Fma.cpp`, `KernelsAvx512Fma.cpp`, `KernelsNeonFma.cpp`,
  argument `KernelArithmetic` (convention 4.11), `fusedKernelsAvailable()`.
* Écarts par rapport au plan : l'énumération s'appelle `KernelArithmetic` (`Arithmetic` est déjà un
  concept de `core/Scalar.h`) ; `screenToWorld` et `overlaps(sphère, triangle)` ajoutés ; les
  balayages commencent par un rejet par boîtes englobantes.
* **Validation** : `EngineToolsRegression.cpp` (allers-retours écran, décomposition recomposée,
  distances contre une minimisation en f64, balayages contre une référence par recherche de racine
  sur la distance en f64) ; `KernelParityRegression.cpp` étendu (résultat fusionné comparé bit à
  bit à la même formule écrite avec `std::fma`, empreintes fixes, écart borné avec `Exact`) ;
  contrôle du code machine (FMA présent dans les unités fusionnées, absent ailleurs) ; mesure du
  gain dans `cyskalyr_measurements`.

### Jalon 8 — Ce que Cyphys a demandé : hiérarchies de boîtes et articulations ✅
Manques relevés par l'audit de migration du moteur physique.
* [x] `geom/Ray.h` : `RaySlabs` (origine, inverse de la direction, +infini là où la direction est
  nulle) et `raySlabs(rayon)` ; `geom/Intersections.h` : `intersect(RaySlabs, Aabb, distanceMax)`,
  sans division.
* [x] `batch/Kernels.h` : `ConstBoundsSoa` (boîtes par coins), `intersectAabbs` (un rayon contre N
  boîtes : masque et distances d'entrée), `overlapAabbs` (une boîte contre N boîtes).
* [x] `linear/Quat.h` : `swingTwist(q, axe)` (q == swing * twist) et
  `integrateRotation(q, vitesseAngulaire, dt)` (application exponentielle, vitesse en repère monde).
* [x] `linear/Vec3.h` : `orthonormalBasis(normale)`, sans racine ni branchement.
* Écarts par rapport à la demande : jusqu'à 64 boîtes, les deux requêtes s'exécutent en ligne sur
  la couche 128 bits au lieu de passer par le dispatch, parce qu'un appel réparti coûte environ
  16 ns et le test d'un nœud de huit boîtes environ 7 ns ; au-delà, elles passent par les noyaux.
  `mulAddFloat`, `dotFloat`, `deterministicSum` et `SectorCoord` ne sont pas repris, comme
  l'agent de Cyphys le proposait.
* **Validation** : `PhysicsToolsRegression.cpp` (rayon préparé contre un test écrit avec des
  divisions, 24 cas exacts identiques à la compilation et à l'exécution, swing-twist retrouvé à
  partir d'une rotation construite, intégration contre la rotation bâtie avec la bibliothèque C,
  base orthonormée) ; `KernelParityRegression.cpp` étendu (les deux requêtes par la fonction
  publique et par le noyau de chaque palier, toutes les longueurs).

### Jalon 9 — Ce que Cyprism a demandé : groupes de triangles ✅
Manques relevés par l'audit de migration de la bibliothèque de meshlets.
* [x] `core/Math.h` : `cbrt(f32)`, `cbrt(f64)`, correctement arrondies, de tout signe.
* [x] `geom/NormalCone.h` : `NormalCone` et `facesAway(cône, sphère, point de vue)`.
* [x] `batch/Kernels.h` : `ConstConeSoa`, `cullSpheresAndCones` (frustum et cône de normales en
  une passe, exact ou fusionné), `boundsOfPoints` (NaN ignorés, zéro rendu en +0) et
  `maxDistanceSquared`.
* Écarts par rapport à la demande : le point de vue s'appelle `viewpoint` ; `boundsOfPoints`
  ignore un NaN coordonnée par coordonnée (les autres coordonnées du point comptent) ;
  `SectorCoord` n'est pas ajouté : un `DVec3` résout 0,1 mm jusqu'à 3 unités astronomiques
  (convention 4.6), ce qui couvre les secteurs.
* **Validation** : `ScalarMathRegression.cpp` étendu (`cbrt` sur le balayage f32, sur deux
  millions de f64 contre `long double`, 494 vecteurs exacts, cubes parfaits, imparité,
  monotonie) ; `KernelParityRegression.cpp` étendu (les trois noyaux sur chaque palier, mode
  fusionné contre la formule écrite avec `std::fma`, groupes placés exactement au bord de leur
  cône, NaN, infinis et zéros des deux signes).

### Jalon 10 — Manques relevés par les dix audits de migration ✅
Synthèse des rapports d'audit de Cyphys, Cyprism, Cyveyl, CyVekyr, CyPylor, CyPhonyr, CyOrbe,
CyNodyr, CyNebyr et CyKine (2026-11-30), blocs A et B validés le même jour. Convention confirmée
pour tout l'écosystème : repère d'Unreal (+X avant, +Y droite, +Z haut, main gauche), 1 unité =
1 cm ; chaque bibliothèque l'adopte en interne et ne convertit qu'à ses entrées et sorties
externes.

**A. Ajouts sans décision de convention**
* [x] `core/Math.h` : `exp2`, `log2`, `log10`, `log1p`, `tanh` (Cyveyl, CyPhonyr), `ldexp` et
  `frexp` exacts (Cyveyl).
* [x] `geom/Aabb.h` : `containsHalfOpen`, `overlapsInterior`, `distanceSquared(boîte, boîte)`,
  `depthInside` (CyNodyr).
* [x] `geom/` : `overlaps(triangle, boîte)` par axes séparateurs, `intersect(segment, triangle)`,
  `intersect(segment, boîte)` et `raySlabs(segment)`, en paramètres dans [0, 1] (CyVekyr).
* [x] `linear/Quat.h` : `rotationVector(q)` et `fromRotationVector(v)` (CyKine).
* [x] `linear/Vec3.h` : `projectOnPlane(v, normaleUnitaire)` et `normalizeOr(v, repli, longueurMin)`.
* [x] `conventions/CoordinateSystems.h` : `kOpenXrFrame` (CyPylor).
* [x] `extra/Half.h` : `packHalf2x16`, `unpackHalf2x16`, `halfUlp` (Cyveyl).

**B. Ajouts de principe (plusieurs bibliothèques avaient chacune leur version)**
* [x] `lwc/Sectors.h` : `SectorCoord` en i64, `sectorOf`, `sectorOrigin`, `localInSector`,
  `worldFromSector`, `sectorShift` ; taille par défaut 2^16 cm, celle de la cellule de l'origine
  flottante. Revient sur la décision 4.8.
* [x] `extra/Packing.h` : entiers normalisés (SNORM / UNORM 8 et 16 bits), vecteurs unitaires
  octaédriques, `packOctSnorm16`.
* [x] `random/Sequences.h` : `pcgHash` (un et quatre entiers, identique à celui de CyNebyr),
  `CounterRng` utilisable par toutes les distributions, `halton`, `halton2D`.
* [x] `linear/DualQuat.h` : `DualQuat`, produit, conjugué, `normalize`, `accumulate`,
  `transformPoint`.
* [x] `batch/Kernels.h` : `translatePoints` (tableaux séparés, changement d'origine).
* [ ] **Non fait** : les noyaux d'animation (skinning, TRS vers `Mat3x4`, quaternions en tableaux).
  Ils dépendent de la disposition d'une pose, qui appartient à CyKine ; les écrire sans elle
  risquait de fixer une disposition inutilisable. À concevoir avec sa migration.

**C. Reste dans les bibliothèques (code métier, pas des maths communes)**
* Bruit de valeur et curl noise de CyNebyr : sa définition est recopiée opération par opération
  dans ses shaders ; à reconsidérer si une deuxième bibliothèque demande du bruit.
* Courbes à clés, dégradés, corps noir, échantillonnage trilinéaire (CyNebyr) ; quantification de
  positions (Cyprism) ; tenseur d'inertie (Cyphys) ; noyaux de pose (CyKine) ; ORCA (CyVekyr) ;
  dB et gains (CyPhonyr).

**D. Hors de CySkalyr, à trancher ailleurs**
* Plages de codes d'erreur : quatre bibliothèques proposent toutes 0x8500-0x85FF. Le registre est
  dans CySokl (0x8100 CySkalyr, 0x8200 Core, 0x8300 CyKive, 0x8400 CySlyn) : il faut y attribuer
  une plage par bibliothèque.
* Schémas CyKive des types CySkalyr : à définir une seule fois (dans CyKive), sinon deux
  bibliothèques qui les spécialisent entrent en conflit.
* Préfixe Android de CySokl encore en 0.1.0 : à reconstruire avec le script de CySokl.

* Écarts par rapport aux demandes : `halton` rend la valeur correctement arrondie, pas la somme
  accumulée en f32 de Cyveyl (le dernier bit peut différer) ; `halfUlp` et `packHalf2x16` sont
  repris de son code, les signatures n'étant pas dans le rapport ; les résultats des requêtes sur
  segments sont des paramètres dans [0, 1], pas des longueurs ; en f32, `log2`, `log10`, `log1p`
  et `tanh` prennent un chemin f64 simple (même résultat arrondi, quatre fois plus rapide).
* **Validation** : `MigrationToolsRegression.cpp` (chaque fonction contre une référence
  indépendante, empreinte commune) ; `ScalarMathRegression.cpp` étendu (balayage f32, deux
  millions de f64 contre `long double`, 2 417 vecteurs exacts, puissances de deux et de dix
  exactes, `ldexp` / `frexp` contre une référence construite sur la mantisse entière) ;
  `KernelParityRegression.cpp` étendu (`translatePoints` sur chaque palier).

### Jalon 11 — Fonctions élémentaires rapides, au choix de l'appelant ✅
Demande du 2026-11-30 : les fonctions exactes coûtent jusqu'à 8 fois celles de la bibliothèque C
sur PC et 15 fois sur ARM64 ; ce coût doit être un choix, pas une contrainte (convention 4.12).
* [x] `core/FastMath.h` : namespace `cyskalyr::fast`, dix-sept fonctions (`sin`, `cos`, `sinCos`,
  `tan`, `tanh`, `asin`, `acos`, `atan`, `atan2`, `exp`, `exp2`, `log`, `log2`, `log10`, `log1p`,
  `pow`, `cbrt`), en f32 et f64. À l'exécution : la bibliothèque C. Dans une expression
  constante : la fonction exacte.
* [x] Le programme de mesures compare désormais « exact » et « rapide ».
* Pas de variante rapide des types (`Quat::fromAxisAngle`, `slerp`, `Rotator`…) : ils utilisent
  toujours les fonctions exactes. Pas de `sqrt` rapide : l'exacte est déjà l'instruction du
  processeur.
* **Validation** : `ScalarMathRegression.cpp` étendu (chaque fonction rapide à moins de 8 valeurs
  représentables de l'exacte sur 60 000 arguments, mêmes valeurs spéciales, égalité dans les
  expressions constantes).

### Jalon 12 — Ce que les dix rapports de vérification ont encore demandé ✅
Les dix bibliothèques ont confronté la version 0.5.0 à leur propre code (2026-11-30) et se sont
toutes déclarées prêtes à migrer. Restaient un point gênant et quelques manques mineurs, tous
ajoutés ici avant le début des migrations (version 0.6.0).
* [x] **Cyprism** — `boundsOfPointRanges` : boîte et rayon au carré de nombreux petits nuages de
  points en un seul appel. Le refit d'un groupe de 64 à 256 points par `boundsOfPoints` puis
  `maxDistanceSquared` payait deux appels de noyau (44 ns contre 19 ns avec les noyaux de
  Cyprism). Mêmes bits que les deux fonctions, plage par plage. `boundsOfPoints` lit désormais
  les trois coordonnées en une passe, replie les voies par moitiés et remplace la fin d'un
  tableau par son dernier vecteur complet.
* [x] **CyKine** — `normalizeOr(q, repli, longueurMinimale)` pour `Quat` (et `Vec2`, `Vec4`).
* [x] **CyPylor, CyNebyr** — `angularVelocityToFrame` / `angularVelocityFromFrame` : vitesses
  angulaires et vecteurs de rotation d'un repère à l'autre (axe inversé si la chiralité change).
* [x] **Cyphys** — `stableOrthonormalBasis` : base tangente dont la discontinuité est sur les
  cercles `|n.x| = 1/√3`, loin des sols, plafonds et murs alignés (celle de `orthonormalBasis`
  est sur `n.z = 0`, c'est-à-dire sur tous les murs verticaux d'un monde Z-haut). Alias
  `DRayHit`, `DRayInterval`, `DTriangleHit`.
* [x] **CyNebyr** — `CounterRng` à quatre champs `{seed, key, subkey, counter}` : le tirage `n`
  vaut `pcgHash(seed, key, subkey, n)`, comme dans ses shaders. **Changement de résultat** par
  rapport à 0.5.0 (le seul).
* [x] **CyNodyr, CyPylor** — avertissement MSVC C4324 dans les structures qui contiennent un
  `Quat` : documenté (ordre des membres, ou `/wd4324` sur la cible), avec les autres pièges de
  migration relevés par les dix rapports (`docs/ConsumerHandoff.md`, « Pitfalls when a library
  replaces its own maths »).
* **Trouvé en route** : MSVC 19.40 supprime `x + 0.0f` quand il regroupe plusieurs écritures en
  une écriture vectorielle ; quatre des six bornes d'une boîte gardaient un zéro négatif dans le
  nouveau noyau. Les zéros sont désormais normalisés par une comparaison. Détecté par le test de
  parité avant toute publication ; aucun autre endroit de la bibliothèque n'utilisait l'addition.
* **Hors périmètre de CySkalyr** (décisions qui restent à prendre ailleurs) : plages de codes
  d'erreur à attribuer dans CySokl ; propriétaire des schémas CyKive des types de CySkalyr ;
  préfixe Android de CySokl encore en 0.1.0 ; noyaux d'animation à concevoir avec CyKine.
* **Validation** : `KernelParityRegression.cpp` (plages contre une référence écrite sans la
  bibliothèque et contre les deux fonctions à un nuage, sur chaque niveau d'instructions),
  `PhysicsToolsRegression.cpp` (base stable, normalisation avec tolérance, vitesses angulaires,
  empreinte), `MigrationToolsRegression.cpp` (`CounterRng`).

### Jalon 13 — Arrondis vers un entier en une conversion ✅
Les premières migrations ont mesuré ce que coûtent `round` et `floor` quand l'appelant veut un
entier (2026-11-30, version 0.7.0). Aucun résultat ne change.
* [x] **Cyprism** — `roundToI64` pour les clés de soudure de son extraction de collision :
  `static_cast<i64>(cyskalyr::round(x))` lui coûtait 15 à 20 % sur `extractCollisionSource`.
  Ajoutés avec lui : `truncToI64`, `floorToI64`, `ceilToI64`, pour f32 et f64. `round` et ses
  voisines rendent un flottant et conservent le signe d'un zéro : une seconde conversion et une
  copie de signe, inutiles quand on convertit ensuite. Les nouvelles fonctions convertissent une
  fois et corrigent d'une unité. Elles sont définies partout : saturation aux bornes d'un `i64`,
  0 pour NaN (la conversion C++ d'une telle valeur est indéfinie et diffère entre x86 et ARM).
* [x] **CyOrbe** — `sectorOf` sur ce chemin : 25 ns par entité chez elle contre 18 ns pour son
  ancien code. Mêmes secteurs pour toute position et toute taille. Le noyau par lots `sectorsOf`
  qu'elle suggérait n'est pas fait : la conversion f64 vers i64 par paquets n'existe que sur
  AVX-512 et NEON, et l'essentiel du coût de sa boucle est dans son ECS.
* [x] `floorToInt`, `ceilToInt`, `roundToInt` convertissent une seule fois eux aussi (mêmes
  valeurs, le résultat doit toujours tenir dans un `i32`) : les fonctions d'empaquetage
  normalisé de `extra/Packing.h`, qui appellent `roundToInt`, en profitent.
* [x] **ARM64** — une première version, avec un test de plage écrit comme un branchement, était
  deux fois plus rapide sur x86-64 mais 35 à 60 % plus lente sur le Quest 3 que l'ancienne
  écriture, que le compilateur vectorisait. Les fonctions sont maintenant écrites sans
  branchement, et sur ARM64 elles appellent l'instruction qui fait tout le travail (`FCVTAS`,
  `FCVTMS`, `FCVTPS`, `FCVTZS` : saturation et 0 pour NaN, exactement leur contrat) depuis
  `simd/ScalarRounding.h`. Le code portable reste le chemin de la compilation et de x86-64.
* [x] **Cyprism** — RUNPATH de `libcyskalyr.so` sous Linux (`$ORIGIN`, puis le dossier du CySokl
  lié) : un programme qui n'appelle que CySkalyr, lié par GCC avec `--as-needed`, ne démarrait
  pas. La validation exécute désormais `ldd` sur la bibliothèque installée.
* [x] **Toutes les bibliothèques** — les préfixes officiels ne sont plus vidés avant d'être
  réécrits : installation et vérification dans `build/staging/`, puis remplacement fichier par
  fichier à la fin d'une validation entièrement verte (consigne 11). La première validation de
  ce jalon avait laissé `build/install` sans sa bibliothèque pendant quelques minutes.
* [x] **Cyprism, Cyveyl** — la règle des faces avant (`cross(b - a, c - a)` sort de la surface :
  sommets en sens horaire vus de face) n'était écrite que dans `geom/Triangle.h` ; elle est
  maintenant dans `docs/Conventions.md` et `docs/ConsumerHandoff.md`.
* **Essayé et écarté** : multiplier par l'inverse de la taille de secteur au lieu de diviser.
  Aucun gain mesurable (le compilateur le fait déjà pour une taille constante puissance de deux),
  et ce ne serait exact que pour ces tailles.
* **Hors périmètre de CySkalyr** : les schémas CyKive des types de CySkalyr sont confiés à CyKive
  (un en-tête optionnel, nommés par les noms stables `CySkalyr.Vec3`...). Aucune bibliothèque ne
  spécialise `cykive::TypeSchema` pour un type `cyskalyr::` chez elle.
* **Validation** : `Contracts.cpp` (valeurs à la compilation, saturation, NaN, comparaison avec
  la bibliothèque C aux bornes des plages i32 et i64), `ScalarMathRegression.cpp` (balayage des
  motifs f32, f64 autour des entiers et des moitiés à toutes les échelles),
  `MigrationToolsRegression.cpp` (`sectorOf` contre sa définition écrite avec la bibliothèque C).

### Jalon 14 — Bornes entrelacées, bornes plus rapides sur ARM64 ✅
Ce que Cyprism a mesuré en passant ses meshlets sur les noyaux (2026-11-30, version 0.8.0). Aucun
résultat ne change.
* [x] **Cyprism** — `cullSpheres` et `cullSpheresAndCones` sur des **enregistrements** : des
  bornes rangées en tableau de structures, quatre flottants par sphère et par cône, séparés par
  un pas en octets (`ConstFloat4Records`). Son format GPU (`GpuMeshletBounds`, 32 octets) devait
  être recopié en tableaux séparés avant d'appeler le noyau : 2,9 ns par meshlet, contre 0,85 ns
  avec son propre noyau. Chaque enregistrement est lu par un chargement de 16 octets, et autant
  d'enregistrements que le vecteur a de voies sont transposés dans les registres
  (`loadRecords4`, sur chaque palier). Le test qui suit est le code des noyaux existants : mêmes
  bits. Les cônes d'un bloc entièrement hors du frustum ne sont pas lus.
* [x] `visibilityToBytes` et `visibleIndices` : le masque de visibilité en un octet par élément,
  ou en liste des éléments visibles — les deux formes que Cyprism expose à ses appelants.
* [x] **Cyprism** — `boundsOfPointRanges` 9 % plus lent que ses boucles NEON sur le Quest 3. Sur
  NEON, `a > b ? a : b` coûte deux instructions (comparaison, sélection) là où x86 en a une ;
  Cyprism utilisait `FMINNM` / `FMAXNM`, une instruction, qui rend NaN pour un NaN signalant au
  lieu de le sauter (ses zéros et ses NaN différaient d'ailleurs d'un palier à l'autre). Les
  noyaux de bornes utilisent maintenant ces instructions et additionnent les coordonnées au
  passage : si la somme est NaN, le nuage est repris par les comparaisons. Mêmes bits pour toute
  entrée, neuf opérations par vecteur au lieu de douze dans le cas courant.
* **Essayé et écarté** : répartir les vecteurs sur deux jeux de bornes indépendants pour casser
  la chaîne de dépendance. Aucun effet sur le Quest 3 (110 ns par groupe de 64 points, comme
  avant), ni sur x86 : la boucle était limitée par le nombre d'opérations, pas par leur latence.
* **Validation** : `KernelParityRegression.cpp` (enregistrements dans trois dispositions, dont un
  pas de 44 octets, contre les fonctions à un élément et contre les noyaux sur tableaux séparés,
  sur chaque palier, en exact et en fusionné ; masque en octets et en liste ; nuages avec NaN
  signalant et avec des infinis des deux signes), `Measurements.cpp` (65 536 groupes).

### Jalon 15 — Poses rigides ✅
Ce que Cyphys a trouvé manquant en portant son API publique (2026-12-01, version 0.9.0). Ajout
pur : aucun résultat existant ne change.
* [x] **Cyphys** — `RigidTransform` (f32, 32 octets) et `DRigidTransform` (f64, 56 octets) dans
  `linear/RigidTransform.h` : une rotation et une translation, sans échelle. Cyphys portait deux
  types de pose à lui (`Transform` local, `WorldTransform` de monde) dans toute son API ;
  `cyskalyr::Transform` porte une échelle qui n'a pas de sens pour un corps rigide et coûte 16
  octets de plus par pose.
* [x] **Cyphys** — `WorldRigidTransform` (48 octets) dans `lwc/WorldRigidTransform.h` : position
  f64, rotation f32. Composition `monde * local`, `relativeTo`, passage relatif à une origine
  (`toCameraRelative` / `toWorld`, ce que fait son repère d'île), `lerp` entre deux pas.
* [x] `transformed(WorldRigidTransform, Aabb)` : des bornes de monde en f64 qui **contiennent**
  chaque point transformé de la boîte, quel que soit le chemin de calcul. Agrandies de 2e-6 de
  la portée de la boîte, soit quatre fois l'écart mesuré.
* [x] **CyVekyr** (par anticipation) — la version tout en f64 sert ses repères mobiles
  (`FrameTransform` : position f64, rotation f64).
* [x] Passage avec les types à échelle écrit une seule fois : `rigidPart(Transform)`,
  `toTransform()`, `widened()`, constructeur depuis `DRigidTransform`. CyOrbe range ses entités
  en `DTransform` ; Cyphys en pose rigide.
* [x] Formes et repères : `transformed(RigidTransform, Aabb / Sphere)`, `Obb::fromAabb`,
  `transformToFrame` / `transformFromFrame` (poses OpenXR).
* **Choix** : aucun produit ne renormalise la rotation, comme partout dans CySkalyr. Le produit
  de Cyphys le faisait : c'est à lui d'appeler `normalized()` là où il intègre.
* **Choix** : `relativeTo` soustrait les translations d'abord. Pour deux poses f32 à un mètre
  l'une de l'autre et à 10 km de l'origine : 3e-5 cm d'erreur, contre 0,4 cm par
  `inverse(parent) * world`.
* **Choix** : pas d'`inverse` pour une pose de monde (l'inverse d'une pose lointaine n'est pas
  une pose de monde).
* **Validation** : `RotationAndMatrixRegression.cpp` (contrats à la compilation ; chemin SIMD
  égal au chemin de compilation ; 20 000 cas f32 identiques au bit près à un `Transform`
  d'échelle un ; 20 000 cas f64 contre les matrices), `LwcRegression.cpp` (50 000 corps jusqu'à
  10 millions de km ; mêmes bits où que soit la paire dans le monde ; 320 000 points contenus
  dans leurs bornes).

### Jalon 16 — Poses de monde au coût d'avant, poses dans un repère ✅
Ce que Cyphys a mesuré en mettant les poses rigides de la 0.9.0 dans ses chemins chauds
(2026-12-01, version 0.10.0). Deux résultats changent, tous deux de fonctions nées en 0.9.0.
* [x] **Cyphys** — `transformed(WorldRigidTransform, Aabb)` coûtait 32 ns contre 16 pour son
  ancien chemin, pour chaque corps éveillé à chaque pas. La 0.9.0 ramenait la rotation à la
  longueur un en f64 et calculait tout en f64 : une racine carrée et quatre divisions par corps.
  La boîte est maintenant tournée en f32, placée en f64, puis agrandie. Elle contient toujours
  chaque point transformé.
* [x] **Cyphys** — `transformPoint(WorldRigidTransform, DVec3)` coûtait 10,6 ns contre 4,1, pour
  la même raison. Le point est maintenant multiplié en f64 par la matrice de la rotation f32,
  construite en f32 puis élargie : c'est la forme que Cyphys avait écrite. La forme par
  quaternion élargi, essayée d'abord, coûte 11,6 ns sous GCC contre 3,7 pour la matrice.
* [x] **Cyphys** — composition et pose relative à translation f64 : `repère * pose` et
  `relativeToFrame(monde, repère)`. Sa grille locale et sa pose de liaison étaient écrites à la
  main ; `relativeTo` rend une pose f32, qui ne convient pas loin du centre du repère.
* [x] **Cyphys** — `normalizedOr` pour les trois types : `normalized` s'arrête sur une assertion
  quand la rotation n'a pas de direction, ce qui arrive avec des données d'utilisateur.
* [x] **Cyphys** — `Vec3::operator+=` écrit `*this = *this + other` : sous MSVC, une boucle
  courte sur un accumulateur écrivait puis relisait le résultat intermédiaire en mémoire à chaque
  tour. Son profil l'a montré dans `GjkConvex::center` (+6 % sur ses balayages). Mesuré ici :
  7,0 ns contre 6,05 pour la somme de trois points. Les opérateurs composés de `Vec2` et `Vec3`
  sont écrits composante par composante : mêmes opérations, mêmes valeurs.
* [x] Mesures de vitesse des poses (`cyskalyr_measurements --only poses`) : il n'y en avait
  aucune en 0.9.0, et c'est Cyphys qui a trouvé les deux lenteurs.
* [x] Les bornes d'une boîte transformée sont toujours mises en ligne (`transformAabb`) : appelée
  hors ligne, la boîte revenait par la mémoire et un appelant qui l'élargissait en f64
  l'attendait sur ARM64 (36 ns contre 27).
* **Choix revu** : `widened()` continue de ramener la rotation à la longueur un en f64. J'avais
  annoncé le contraire, à tort : c'est ce qui fait d'un repère une isométrie. À 10 000 km du
  centre d'un repère, un aller-retour retombe à 0,0001 cm par `widened()`, et à 9 m avec la
  rotation f32 telle quelle. Les deux fonctions lentes ne passent simplement plus par elle.
* **Non retenu** : un noyau par lots sur la formule du quaternion (demande 3). Le noyau par
  matrice existe, à 0,3 ns par point ; la consigne est de construire la matrice une fois et de
  l'utiliser pour le point isolé comme pour le lot, qui donnent alors les mêmes bits.
* **Non retenu** : l'alignement de `Quat` sur 16 octets (demande 6), qui vaut pour toute la
  bibliothèque. Aucun profil n'établit qu'il coûte.
* **Non fait** : une version par lots des bornes de monde. La version simple est revenue à
  17 ns sur x86-64 ; à mesurer dans Cyphys avant d'aller plus loin.
* **Non expliqué** : sur le Quest 3, l'agrandissement de la boîte coûte 13 ns (31 à 35 contre 18
  à 20 pour la forme sans garantie), contre 3 ns sous MSVC et 5 ns sous GCC. Écartés par la
  mesure : la valeur absolue, le
  retour par la mémoire, l'appel hors ligne, le nombre d'opérations en f64. La fonction reste
  1,7 fois plus rapide que celle de la 0.9.0 sur cet appareil (51 à 59 ns).
* **Validation** : `LwcRegression.cpp` (les bornes contiennent 640 000 résultats et la boîte
  calculée entièrement en f64 ; le repère préparé une fois donne les bits du repère préparé à
  chaque appel ; aller-retour à 10 000 km ; `normalizedOr`), `RotationAndMatrixRegression.cpp`
  (`normalizedOr`), `Measurements.cpp` (section `poses`).

### Jalon 17 — Fonctions élémentaires sur des tableaux ✅
Demande du 2026-12-03 (convention 4.13). Le comparatif `benchmarks/versus` mesurait, pour 1024
valeurs en AVX-512 : `sin` exact 3,9 ns par valeur contre 0,80 pour Jolt déterministe, `exp`
exact 7,8 ns ; en rapide, 2,8 et 1,6 ns contre 0,24 et 0,17 pour Eigen. Un prototype en voies f64
a donné 0,94 ns pour `sin` et 1,32 ns pour `exp`, avec les bits des fonctions scalaires sur
50 millions d'entrées.
* [x] `Wide.h` : opérations f64 (et masques) sur chaque palier ; opérations sur les bits f32 pour les
  noyaux rapides.
* [x] Noyaux exacts `sin`, `cos`, `sinCos`, `exp`, `exp2`, `log`, `log2` (voies f64), repli
  scalaire par pointeur de fonction (utilisable sur place). Le palier scalaire appelle directement
  la fonction scalaire (une seule voie f64 était plus lente qu'elle).
* [x] Noyaux rapides (voies f32, FMA dans les unités fusionnées) : réduction de Cody-Waite exacte
  par construction, deux dernières soustractions compensées (TwoSum), polynômes de Cephes.
  Contrat : au plus 1,5 ulp, 2 ulp pour `log2` sans FMA ; mesuré sur chaque f32 du domaine.
* [x] `batch/ArrayMath.h`, entrées dans `Dispatch.cpp`.
* [x] **Validation** : chaque palier forcé donne les bits de la fonction scalaire (balayage de
  tous les motifs de bits par pas, valeurs spéciales, queues, sur place) ; les versions rapides
  restent dans leur borne et gardent les valeurs spéciales ; mesures ; `benchmarks/versus`
  rejoué (fait sur un paquet de développement en clang-cl AVX-512, `RESULTS.md` à rejouer après
  publication).

### Jalon 18 — Plus vite à bits égaux, versions rapides des opérations de rotation ✅
Demande du 2026-12-03 (convention 4.14). Le comparatif `benchmarks/versus` (clang-cl, AVX-512,
1024 valeurs) plaçait CySkalyr derrière sur `slerp` (32 ns contre 16,8 pour GLM), `exp` (8,3
contre 3,4 à 3,8 pour rtm), `log` (10,2 contre 4,7), `pow` (32,9 contre 16,8 pour fpm), et sans
version rapide pour `normalize`, `inverse` et `slerp`.
* [x] Partie A, mêmes bits : `exp`, `exp2`, `log`, `log2`, `pow` en f32 par noyau court et test
  d'arrondi (tables `kExp2Table32`, `kLogInvC`, `kLogC`, `kLog2C` dans `detail/MathTables.h`) ;
  `sin`, `cos`, `sinCos` en f32 de même, marge 256 pour laisser à l'ancien algorithme les quatre
  arguments où il n'est pas correctement arrondi ; `acos(f32)` par un seul polynôme ;
  `slerp(Quat)` en voies (`simd/SinLanes.h`). Vérifié sur les 2^32 arguments (empreinte de
  l'ancien en-tête installé contre le nouveau) ; `asin` laissé tel quel (la nouvelle forme
  changeait le résultat en ±1).
* [x] Partie B, versions rapides : `fast::sin`, `fast::cos`, `fast::sinCos`, `fast::atan2`
  (polynômes f32), `fast::normalize` (Vec3, Quat), `fast::inverse(Mat4)`, `fast::slerp(Quat)` ;
  `simd/Estimate.h`, `simd/ScalarFma.h`.
* [x] Noyaux exacts sur tableaux : avec deux voies f64 (SSE2, SSE4.2, NEON), `exp`, `exp2`, `log`,
  `log2` appellent la fonction scalaire, devenue plus rapide que ces noyaux (mêmes bits).
* [x] **Validation** : les empreintes de `ScalarMathRegression.cpp` inchangées ; nouveaux tests
  `ShortKernelsKeepTheEarlierBits` (les quatre arguments difficiles de `sin`, signe de zéro,
  bornes des domaines), `SinLanesIsTheScalarSine`, `RefinedReciprocalSquareRootAccuracy`,
  `FastRotationsAndInverseAccuracy` ; `slerp` comparé à sa valeur de compilation pour t = 0, 1/4,
  1/2, 15/16, 1, 5/4, un produit scalaire négatif et `slerp(q, q)` ; matrice complète, Android.
* [x] `benchmarks/versus` rejoué (paquet de développement, clang-cl AVX-512 et Clang 18 sous Linux).

### Jalon 19 — Les derniers retards : `atan2`, `slerp`, `toMatrix`, sinus et exponentielle sur tableaux
Demande du 2026-12-03, à la suite du jalon 18 (convention 4.14) : être au moins aussi rapide que
les autres bibliothèques partout où c'est possible, les fonctions exactes gardant leurs bits.
Restaient derrière : `atan2` exact (5,2 ns contre 3,9 pour rtm), `slerp` exact (16,7 contre 11,1),
`quat.toMatrix`, `vec3.cross`, `vec3.dot` (0,1 à 0,6 ns), `sin` et `cos` rapides sur tableaux
(0,33 ns contre 0,20 pour Eigen ; sous Linux, Clang vectorise les boucles de DirectXMath).
* [x] Mêmes bits : `atan2(f32)` par noyau court et test d'arrondi (une division, un polynôme de
  degré 4 en t^2) ; dans `slerp`, les trois sinus par le noyau court en voies et l'arc cosinus par
  le polynôme d'`acos` en forme d'Estrin (avec FMA) ; `Mat3::fromQuat(f32)` en voies SIMD, mêmes
  opérations. Les noyaux courts peuvent utiliser le FMA (`simd/ScalarFma.h`) : la borne du test
  d'arrondi le couvre.
* [x] Rapide sur tableaux : réduction de sin et cos par π/2 avec une seule addition arrondie, dont
  l'erreur est gardée (Fast2Sum) avec le dernier morceau de π/2 dans le terme correctif ; quadrant
  lu dans les bits de l'arrondi ; plus de sélection des entrées en tête de chaîne (les voies hors
  domaine sont calculées, puis remplacées par la fonction scalaire, hors de la boucle principale),
  de même pour `exp`, `exp2`, `log` et `log2`. Précision : 1,15 ulp au pire avec FMA, 1,39 sans (borne 1,5),
  mesurée sur chaque f32 du domaine, à chaque palier.
* [x] Laissé tel quel : `vec3.cross` et `vec3.dot` (le `Vec3` de 12 octets, convention 4.6) ;
  la réduction d'Eigen à trois FMA sans terme correctif, qui égalerait Eigen sur sin et cos en
  tableau (0,19 ns) mais à 1,50 ulp, refusée le 2026-12-04 au profit de 1,15 ulp ; sous Linux
  (Clang 18), `atan2` et `quat.toMatrix` restent derrière Jolt.
* [x] Corrigé en route : MSVC 19.4x confondait deux masques AVX-512 dans `fast::log2` (réduction
  du significande désormais sans masque, mêmes résultats, 0,24 → 0,20 ns) ; GCC refusait une
  déclaration anticipée `inline` et `noinline` dans `simd/SinLanes.h`.
* [x] **Validation** : nouveau test `Atan2AndAcosShortKernelsKeepTheEarlierBits` (l'ancien
  `atan2` sur paires aléatoires, rapports proches des bornes des octants, valeurs limites ;
  `acos` court sur [0, 1)) ; `Mat3::fromQuat` comparé à la formule écrite opération par
  opération ; empreintes inchangées ; matrice complète, Android.

### Jalon 20 — Les écarts restants
Demande du 2026-12-04, à la suite du jalon 19 (« fix ce qu'il reste ») : `atan2` et
`quat.toMatrix` sous Linux, `quat.mul`, `quat.rotate`, `fast::cos`, `fast::normalize`,
`mat4.inverse`, `mat4.mulVec4`, `vec3.cross`. Même règle (convention 4.14) : les fonctions exactes
gardent leurs bits ; chaque chemin exact coûteux a une version rapide explicite.
* [x] Mêmes bits : `atan2(f32)` avec un polynôme de degré 3 en t^2 au lieu de 4 (erreur relative
  2^-35,6 au lieu de 2^-40,5), une marge de test d'arrondi de 2^19 ulps f64 (écart mesuré 2^17,17
  sur 2,1 milliards de paires, borne 2^17,5 ; environ 0,13 % des paires prennent l'ancien
  algorithme), un seul test de domaine sur le minimum et le maximum des bits, le signe posé par un
  ou binaire. Aucune différence sur 4 milliards de paires contre l'ancien algorithme.
* [x] Rapides : `fast::atan2` avec son propre polynôme de degré 2 en t^2 (2^-28,7) et un seul test
  de domaine (0,5383 ulp au pire sur 4 milliards de paires) ; `fast::sin`, `fast::cos` changent le
  signe dans les registres vectoriels (plus d'aller-retour par un registre entier).
* [x] Nouvelles versions rapides par multiplications-additions fusionnées (`simd/ScalarFma.h`,
  `hardware::mulAdd` et `negMulAdd` sur `Float4`) : `fast::multiply(Quat, Quat)` (deux
  chargements, six permutations, un seul changement de signe : 6 × 2^-24, 3,0 mesuré),
  `fast::rotate(Quat, Vec3)` (v + 2 (w c + u × c) : 12 × 2^-24 |v|, 8,1 mesuré),
  `fast::multiply(Mat4, Vec4)` (6 × 2^-24 de la somme des termes, 3,9 mesuré) ; `fast::inverse`
  fusionne ses mineurs, ses cofacteurs et son déterminant : 8 × 2^-24 k max|inverse| avec k le
  conditionnement (2,7 mesuré, 4,3 pour `inverse` exacte), toujours à 2 ulp d'`inverse` sans
  fusion.
* [x] Laissé tel quel : `vec3.cross`, `quat.rotate` exact et `quat.toMatrix` (formats : `Vec3` de
  12 octets, `Mat3` de 36 octets, contre des vecteurs de 16 octets et une matrice 4 × 4 alignée
  chez Jolt, DirectXMath et rtm ; GLM, au même format, est derrière) ; `quat.mul` exact (le banc
  recharge ses pointeurs à chaque tour et pénalise les quatre diffusions de `a` ; dans une boucle
  ordinaire la forme actuelle est la plus rapide) ; `fast::cos` (deux additions de plus que
  `fast::sin` pour la réduction par π/2 décalée ; DirectXMath calcule en f32, moins précis) ;
  `fast::normalize` contre GLM simd (sans pas de Newton, 12 bits) ; sous Linux, `fast::inverse`
  contre Jolt (5,63 contre 5,11 ns).
* [x] **Validation** : `FastRotationsAndInverseAccuracy` étendu (produits, rotation, inverse
  contre l'inverse f64 rapportée au conditionnement) ; valeurs nulles et sous-normales de
  `fast::atan2` ; empreintes inchangées ; matrice complète, Android.

### Jalon 21 — Les conditions de construction de Cyngine
Demande du 2026-12-04 : la fiche du moteur (`CyngineCore/docs/libraries/handoff/CySkalyr.md`,
fiche 2 sur 10, après CySokl). Le moteur copie les sources de CySkalyr et les compile lui-même
avec Clang 23.1.7, `-ffp-contract=off -fno-fast-math`, dans quatre paliers, sans lire notre CMake.
* [x] Point de départ : CySokl fini (`2648905`, 0.3.0, arbre propre) ; CySkalyr reconstruit
  contre lui et toutes les suites repassées avant tout changement. Exigence relevée à
  `find_package(CySokl 0.3)` (CMake, paquet installé, `build.py`).
* [x] Bits : aucune fonction exacte ne change par rapport à `2c30d13`, la révision copiée par le
  moteur (programme hors dépôt, 29 groupes de fonctions, deux millions d'entrées chacun :
  empreintes identiques sous clang-cl 23, Clang 23 et GCC 13, pour SSE2 et pour AVX2 + FMA).
* [x] La trace suit `CYINSIGHTLIB_ENABLED` quand `CYSKALYR_TRACE_ENABLED` n'est pas défini
  (`core/Config.h`, la ligne que le moteur avait ajoutée) : l'import devient une copie pure.
* [x] `CYSKALYR_CYNGINE_STRICT` et `CYSKALYR_CYNGINE_TIER` (comme CySokl) ; plus de
  `/fp:precise` à côté de `/clang:-ffp-contract=off` sous clang-cl ; `-Wno-c2y-extensions` ;
  `scripts/validate_cyngine.py` (les quatre paliers, Windows et WSL, CySokl compilé au même
  palier dans `build/deps/`) ; `cyskalyr_kernel_symbols` avec `llvm-nm` / `llvm-objdump` quand
  `dumpbin` manque.
* [x] `docs/BuildManifest.md` : fichiers de noyaux et leurs options (inchangés depuis `2c30d13`),
  définitions, dépendances, regroupement, fils et allocations, suites.
* [x] Mesures avant et après dans les conditions du moteur (Clang 23.1.7, en-têtes compilés pour
  SSE2 seul) : un recul trouvé et corrigé, `sinCos(f32)` (10,6 ns contre 6,0 : ses deux noyaux
  courts, chacun avec sa réduction, ne gagnent qu'avec la FMA) ; il les prend désormais
  seulement là où la cible fusionne (`CYSKALYR_SCALAR_FMA`), comme l'arc cosinus de `slerp`.
  Mêmes bits. `cos(f32)` reste 4 à 6 % plus lent sur [-100, 100] (laissé tel quel).
* [x] `cyskalyr_kernel_symbols` en Shipping : les objets ThinLTO sont du bitcode, seuls leurs
  symboles sont vérifiés.

### Jalon 22 — Ce que l'audit a trouvé : types en registre, formes sans branche
Demande du 2026-12-04, après un audit de la bibliothèque dans les conditions du moteur (Clang
23.1.7, Windows, Linux, Android, LWC, usage par Cyphys) : « fait tout ce qu'il faut pour la
bibliothèque de maths », puis un document d'entrée pour l'audit de Cyphys. L'audit confirme les
méthodes (bits identiques en SSE2, AVX2 et ARM64, positions f64 et solveur f32 pour le LWC) et
trouve des coûts d'organisation, pas d'arithmétique. Même règle (convention 4.14) : aucun bit ne
change ; ce qui ralentit une expression existante n'est pas retenu.
* [x] **`load3`, `load2`, `store3`, `store2` typés flottants en SSE2, sous Clang seulement**
  (`_mm_loadl_pi`, `_mm_storel_pi` au lieu des formes entières `_mm_loadl_epi64`) : mêmes bits,
  mais Clang garde alors en registre un `Vec3` temporaire calculé juste avant. Avec la forme
  entière, le temporaire passait par la pile et le chargement de 8 octets attendait les deux
  écritures de 4 octets (blocage de la retransmission écriture-lecture) : `cross(a - b, c - d)`
  1,66 → 1,03 ns. GCC et MSVC compilent la forme flottante comme une fusion dans un registre,
  plus lente chez eux (`cross` 0,68 → 0,93 ns sous GCC 13, `cross(a - b, c - d)` 2,0 → 12,5 ns
  sous MSVC) : ils gardent la forme entière, et leurs temps ne changent pas.
* [x] **`cross(Vec3)` sur NEON par ses composantes** : la forme en voies y coûtait un
  rechargement de 12 octets par opérande (2,5 contre 1,1 ns sur le Quest 3). `simd::cross3`
  reste la forme des valeurs déjà en registre, avec une permutation NEON en une instruction
  (`vqtbl1q_u8`) pour les deux rotations de trois voies.
* [x] **`overlaps` et `overlapsInterior` des boîtes f32 sans branche** (trois voies). Même
  table de vérité, boîtes vides et NaN compris. Le coût devient constant (0,7 ns contre une boîte
  de requête, 1,0 à 1,4 ns pour des paires d'un tableau) : ×1,2 à ×3,3 dès que la réponse ne se
  devine pas ou qu'elle est oui, **plus lent quand la réponse est presque toujours non** (la
  sortie au premier test n'existe plus : 0,6 → 0,75 ns contre une boîte de requête, 0,6 → 1,0 à
  1,4 ns pour des paires). Choix assumé : dans un arbre de boîtes la réponse ne se devine pas.
  Les boîtes f64 gardent leur code (voir « écarté »).
* [x] **`Vec3A`** (`linear/Vec3A.h`) : trois f32 dans un registre, 16 octets alignés sur 16,
  pour le calcul des boucles chaudes ; `Vec3` reste le type des données (convention 4.6
  inchangée). Chaque fonction rend dans x, y, z les bits de la fonction de `Vec3` du même nom :
  arithmétique, `dot`, `cross`, longueurs, `normalize` et ses variantes, `min`, `max`, `clamp`,
  `abs`, `lerp`, `reflect`, `projectOnPlane`, `rotate` et `inverseRotate` par un quaternion,
  `Mat3 * Vec3A`, `fast::normalize`. Le quatrième flottant n'appartient à aucun résultat, n'est
  ni comparé ni haché, et aucune fonction ne divise par lui (MSVC refusait la division du repli
  scalaire, « division potentielle par 0 » : la quatrième voie d'un quotient divise par `b.z`).
  `Vec3A` sert aux chaînes d'opérations dépendantes ; une boucle qui applique une seule opération
  à des tableaux reste mieux servie par des `Vec3`, que GCC vectorise d'un élément à l'autre.
* [x] **`Vec3Wide` et `Mat3Wide`** (`linear/Vec3Wide.h`) : quatre vecteurs ou quatre matrices
  côte à côte (structure de tableaux sur `Float4`), avec `gather`, `scatter`, `load`, `store` ;
  `transpose4`, `loadTransposed`, `storeTransposed` dans `simd/Float4.h`. Chaque voie a les bits
  de la fonction scalaire : un solveur par quatre et un solveur ligne par ligne qui appliquent
  les mêmes lignes dans le même ordre donnent le même résultat. Cyphys peut y remplacer sa copie
  (`src/dynamics/Wide4.h`).
* [x] **Mesuré puis écarté** (chaque forme perdait sur au moins une expression existante) :
  * `Mat3 * Mat3` en voies : ×1,22 au repos, mais 0,78 dans `R * diag * Rᵗ` et 0,75 dans
    `orthonormalize(M * N)` (permutations) ;
  * `Mat3 * Vec3` en voies pour le `Vec3` de 12 octets : ×1,42 au repos, 0,71 (SSE2) et 0,54
    (AVX2) derrière un produit scalaire (`(M * N) * v`), 0,14 à 0,31 avec un chargement par
    colonne sur une matrice temporaire. Le produit en voies est offert là où l'opérande est déjà
    en registre : `Mat3 * Vec3A` ;
  * `determinant(Mat3)` en voies par blocs ; les formes de `load3` typées scalaire (elles gardent
    tout en registre mais chargent mal les colonnes intérieures : `determinant` 0,67 à 0,87) ;
  * `overlaps` des boîtes f64 par des comparaisons reliées par `&` : ×1,4 à ×2,3 sous Clang en
    SSE2 et ×1,3 sur le Quest 3 contre une boîte de requête, mais 3,4 ns constants sous MSVC
    (0,6 à 3,1 avant) et 1,15 ns en AVX2 sous Clang (0,6 à 1,6 avant) ; une forme en voies f64
    écrite à la main reste autour de 1 ns partout, sans gain sur le cas imprévisible.
* [x] Tests : `cyskalyr_register_and_wide_regression` (`Vec3A`, `Vec3Wide`, `Mat3Wide`
  contre `Vec3` et `Mat3` bit à bit, valeurs spéciales comprises ; recouvrement des boîtes f32 et
  f64 contre les comparaisons écrites une à une ; chargements transposés ; une ligne de contact
  par quatre égale à la même ligne seule). Mesures : section `registers` de
  `cyskalyr_measurements`.

---

## 7. Consignes opérationnelles

1. **CySokl n'est jamais modifié.** S'il manque quelque chose au socle : arrêt et signalement.
2. **Jalon par jalon** : 100 % des tests du jalon N passent avant d'ouvrir le jalon N + 1.
3. **Aucun commit sans demande explicite.**
4. Fin de jalon : dire ce qui est vérifié et ce qui ne l'est pas.
5. Aucun `-march=native`, aucun fast-math, aucune macro `CY_*` redéfinie, aucun intrinsic hors
   de `include/cyskalyr/simd/` et de `src/kernels/`.
6. **Comparaisons flottantes dans les headers : uniquement `>` et `>=`** (`b > a` au lieu de
   `a < b`). MSVC 19.4x évalue `<` et `<=` à vrai sur NaN pendant l'évaluation constante.
7. **Pas d'arithmétique sur NaN dans les fonctions de classification et d'arrondi** : Clang
   refuse d'évaluer à la compilation une opération dont le résultat est NaN.
8. Les fonctions scalaires (`sin`, `sqrt`, `floor`...) ne sont pas des gabarits : après un
   `using namespace cyskalyr;` global, l'appel non qualifié est ambigu avec `<cmath>` et ne
   compile pas. C'est voulu ; le code et les tests les appellent depuis un namespace imbriqué
   dans `cyskalyr` ou les qualifient.
9. **Dans les tests, un seul tirage aléatoire par instruction.** L'ordre d'évaluation des
   arguments d'un appel (et des opérandes de `+`) n'est pas fixé par le C++ : MSVC et GCC vont de
   droite à gauche, Clang de gauche à droite. Deux tirages dans une même expression donnent donc
   des entrées différentes selon le compilateur (trouvé sur Android, jalon 6).
10. **Un zéro se normalise par une comparaison (`v == 0 ? 0 : v`), jamais par `v + 0`** dans le
    code compilé par MSVC avec plusieurs écritures voisines : son vectoriseur supprime l'addition
    (trouvé au jalon 12).
11. **Un préfixe officiel (`build/install*`) ne se vide jamais.** Les autres bibliothèques
    compilent contre lui à tout moment. Les scripts installent dans `build/staging/`, y vérifient
    le paquet, et ne remplacent le préfixe officiel qu'après une validation entièrement verte,
    fichier par fichier (`publish_prefix`). `--no-publish` valide sans publier, `--publish-only`
    publie ensuite ce qui a été validé. Tant qu'un jalon n'est pas commité, on valide avec
    `--no-publish` : les préfixes restent ceux du dernier commit (trouvé au jalon 13 : un
    `rmtree` interrompu par un fichier ouvert chez un autre agent a laissé `build/install` sans
    sa bibliothèque pendant quelques minutes).
12. **Quand l'appelant veut un entier, il n'arrondit pas en flottant d'abord** : `roundToI64`,
    `floorToI64`, `ceilToI64`, `truncToI64`, et non `static_cast<i64>(round(x))` (jalon 13).

---

## 8. État d'exécution (2026-12-01) — plan terminé, jalons 8 à 16 compris

| Étape | État |
|---|---|
| Lecture du contrat CySokl (`ConsumerHandoff.md`, conventions, outillage) | ✅ |
| Préfixes CySokl : `build/install`, `install-shared`, `install-linux`, `install-linux-shared` | ✅ présents, version 0.2.0, configuration Release seulement (voir 4.10) |
| Conventions 4.1 à 4.10 | ✅ validées le 2026-11-29 |
| Jalon 0 — dépôt, outillage, scalaires, fonctions élémentaires | ✅ terminé : `python scripts/validate.py --wsl` entièrement vert (13 étapes Windows, 10 étapes Linux), détail dans [Validation.md](Validation.md) |
| Jalon 1 — couche SIMD inline et vecteurs | ✅ terminé : matrice entièrement verte (14 étapes Windows, 11 étapes Linux), dont les configurations `*-release-scalar` qui exercent le repli scalaire |
| Jalon 2 — rotations, matrices, transformations, conventions | ✅ terminé : matrice entièrement verte (14 étapes Windows, 11 étapes Linux) ; conventions décrites dans [Conventions.md](Conventions.md) |
| Jalon 3 — géométrie et LWC | ✅ terminé : matrice entièrement verte (14 étapes Windows, 11 étapes Linux, 10 tests par configuration) |
| Jalon 4 — noyaux par lots et dispatch | ✅ terminé : matrice entièrement verte (14 étapes Windows, 11 étapes Linux, 12 tests par configuration) ; scalaire, SSE2, SSE4.2, AVX2 et AVX-512 exécutés et identiques bit à bit, sous Windows et sous Linux |
| Jalon 5 — aléatoire et compléments | ✅ terminé : matrice entièrement verte (14 étapes Windows, 11 étapes Linux, 13 tests par configuration) ; conversion f32 → `Half` vérifiée sur les 2^32 flottants |
| Jalon 6 — mesures, exemples, multiplateforme, passation | ✅ terminé : matrice entièrement verte (14 étapes Windows, 11 étapes Linux, 16 tests par configuration) ; compilation croisée Android ARM64 et **exécution sur appareil** (Meta Quest 3) : 15 programmes sur 15, mêmes empreintes que sur x86-64 |

| Jalon 7 — outils de moteur et arithmétique fusionnée | ✅ terminé le 2026-11-30 : matrice entièrement verte (14 étapes Windows, 11 étapes Linux, 17 tests par configuration) ; Android ARM64 sur appareil : 16 programmes sur 16 ; `scripts/build.py` sans `--compiler` (clang++ sous Windows, hors matrice) : 17 sur 17 après correction du script de contrôle des noyaux |
| Version 0.2.0 et Clang sous Linux | ✅ le 2026-11-30 : Clang 18.1.3 installé dans WSL, deux configurations (`clang-release`, `clang-asan-ubsan`) ; matrice entièrement verte (14 étapes Windows, 13 étapes Linux, 17 configurations à 17 tests) ; Android ARM64 sur appareil : les 15 programmes de test et d'exemple passent (le seizième du jalon 7 était le programme de mesures, non rejoué) |
| Jalon 8 — hiérarchies de boîtes et articulations (Cyphys) | ✅ terminé le 2026-11-30 : matrice entièrement verte (17 configurations à 18 tests, installation et consommateur) ; Android ARM64 sur appareil : 17 programmes sur 17 |
| Jalon 9 — groupes de triangles (Cyprism) | ✅ terminé le 2026-11-30 : matrice entièrement verte (17 configurations à 18 tests, installation et consommateur) ; Android ARM64 sur appareil : 17 programmes sur 17 |
| Jalon 10 — manques relevés par les dix audits de migration | ✅ terminé le 2026-11-30 (blocs A et B, sauf les noyaux d'animation) : matrice entièrement verte (17 configurations à 19 tests, installation et consommateur) ; Android ARM64 sur appareil : 18 programmes sur 18 |
| Jalon 22 — ce que l'audit a trouvé : `Vec3A`, `Vec3Wide`, `Mat3Wide`, formes sans branche, version 0.12.0 | ✅ validé le 2026-12-04 : matrice entièrement verte (17 configurations à 23 tests, installation et consommateur) ; quatre paliers Cyngine sous Windows et sous Linux (Clang 23.1.7, 23 tests sur 23 chacun) ; Android ARM64 sur appareil : 21 programmes sur 21 (20 sur 20 en partagé) ; empreintes inchangées ; ligne de contact : `Vec3A` stocké x1,51 (clang-cl), x1,14 (MSVC), x1,83 (GCC), x1,65 (Quest 3) ; par quatre avec `Mat3Wide` x1,82, x2,09, x2,25, x1,72 ; sous Clang `cross(a - b, c - d)` 1,66 → 1,03 ns ; restent perdants : `overlaps` f32 quand la réponse est presque toujours non (paires d'un tableau), `Vec3A` dans les boucles d'une seule opération (GCC, NDK Clang), `Vec3A(v)` sur des données de 12 octets sous MSVC ; détail dans [Validation.md](Validation.md) |
| Jalon 21 — conditions de construction de Cyngine (Clang 23.1.7, quatre paliers), CySokl 0.3, version 0.11.0 | ✅ terminé le 2026-12-04 : quatre paliers Cyngine sous Windows et sous Linux (Clang 23.1.7, 22 tests sur 22 chacun) ; matrice entièrement verte (17 configurations, installation et consommateur) ; Android ARM64 sur appareil : 20 programmes sur 20 et 19 sur 19 contre CySokl 0.3.0 ; mêmes bits que `2c30d13` (12 constructions) ; `sinCos(f32)` en SSE2 seul ramené de 10,6 à 6,0 ns |
| Jalon 20 — écarts restants : `atan2`, produits et rotation rapides, `fast::inverse` | ✅ terminé le 2026-12-04 : matrice entièrement verte (17 configurations, installation et consommateur) ; Android ARM64 sur appareil : 20 programmes sur 20 (19 sur 19 en partagé) ; empreintes inchangées ; `atan2` exact : mêmes bits sur environ 27 milliards de paires ; clang-cl AVX-512 : `atan2` 3,50 ns (rtm 3,86), `fast::atan2` 2,82, `fast::multiply(Quat)` 0,88 (Jolt 0,83), `fast::rotate` 1,11 (Jolt 1,14), `fast::inverse` 5,55 (Eigen 5,84) ; restent derrière : les formats (`Vec3` de 12 octets, `Mat3` de 36), `fast::cos` contre DirectXMath, sous Linux `fast::inverse` contre Jolt ; détail dans [Validation.md](Validation.md) |
| Jalon 19 — derniers retards : `atan2`, `slerp`, `toMatrix`, fonctions rapides sur tableaux | ✅ terminé le 2026-12-04 : matrice entièrement verte (17 configurations, installation et consommateur) ; Android ARM64 sur appareil : 20 programmes sur 20 ; empreintes inchangées ; clang-cl AVX-512 : `atan2` 3,85 ns (rtm 3,91), `slerp` 10,3 (rtm 11,2), `toMatrix` 1,37 (Jolt 1,43), tableaux `fast::exp` 0,141 (Eigen 0,141), `fast::log` 0,20 (Eigen 0,34), `fast::sin` 0,216 (Eigen 0,189, à 1,15 ulp contre 1,50) ; sous Linux `atan2` et `toMatrix` restent derrière Jolt ; détail dans [Validation.md](Validation.md) |
| Jalon 18 — plus vite à bits égaux, versions rapides des rotations | ✅ terminé le 2026-12-03 : matrice entièrement verte (17 configurations, installation et consommateur) ; Android ARM64 sur appareil : 20 programmes sur 20 ; empreintes inchangées ; `exp` exact 2,8 ns contre 8,3, `log` 2,6 contre 10,2, `pow` 11,0 contre 32,9, `slerp` 16,7 contre 32 (clang-cl, AVX-512) ; `fast::slerp` 6,3 ns ; détail dans [Validation.md](Validation.md) |
| Jalon 17 — fonctions élémentaires sur des tableaux | ✅ terminé le 2026-12-03 : matrice entièrement verte (17 configurations à 20 tests, installation et consommateur) ; Android ARM64 sur appareil : 20 programmes sur 20 ; `sin` exact 1,52 ns par élément contre 13,3 pour la boucle scalaire (AVX-512), `fast::exp` 0,18 ns ; détail dans [Validation.md](Validation.md) |
| Jalon 16 — poses de monde au coût d'avant, poses dans un repère | ✅ terminé le 2026-12-01 : matrice entièrement verte (17 configurations à 19 tests, installation et consommateur) ; Android ARM64 sur appareil : 19 programmes sur 19 en statique, 18 sur 18 en partagé ; mêmes empreintes que la 0.9.0 ; bornes de monde 16,9 ns contre 30,6 (x86-64) et 31 à 35 contre 51 à 59 (Quest 3) ; somme de trois points avec `+=` sous MSVC : 6,05 ns contre 7,0 |
| Jalon 15 — poses rigides (Cyphys) | ✅ terminé le 2026-12-01 : matrice entièrement verte (17 configurations à 19 tests, installation et consommateur) ; Android ARM64 sur appareil : 18 programmes sur 18 en statique et en partagé ; mêmes empreintes que la 0.8.0 ; `relativeTo` à 10 km de l'origine : 3,4e-5 cm d'erreur contre 0,41 cm par l'inverse |
| Préfixe Android partagé (`build/install-android-arm64-v8a-shared`), sans changement de source ni de version | ✅ publié le 2026-12-01 : 18 programmes sur 18 sur le Quest 3 en partagé et en statique, mêmes empreintes dans les deux ; le projet consommateur est désormais construit contre le paquet Android installé et lancé sur l'appareil. Le préfixe Android partagé de CySokl, resté en 0.1.0, a été refait en 0.2.0 le 2026-12-01 par son propre script, sur demande explicite (9 tests sur 9 sur le Quest 3, aucun fichier suivi modifié) ; le paquet partagé de CySkalyr 0.10.0 est depuis construit contre lui |
| Jalon 14 — bornes entrelacées, bornes plus rapides sur ARM64 | ✅ terminé le 2026-11-30 : matrice entièrement verte (17 configurations à 19 tests, installation et consommateur) ; Android ARM64 sur appareil : 18 programmes sur 18 ; culling de 65 536 groupes en enregistrements : 0,8 à 1,0 ns contre 4,2 à 5,7 après copie (AVX-512) ; refit de 64 points sur le Quest 3 : 81 à 95 ns contre 109 |
| Jalon 13 — arrondis vers un entier, préfixes publiés en dernier | ✅ terminé le 2026-11-30 : matrice entièrement verte (17 configurations à 19 tests, installation et consommateur) ; Android ARM64 sur appareil : 18 programmes sur 18 ; `roundToI64` 1,2 ns contre 2,7 (x86-64) et 0,5 contre 1,9 (ARM64) |
| Jalon 12 — demandes des dix rapports de vérification | ✅ terminé le 2026-11-30 : matrice entièrement verte (17 configurations à 19 tests, installation et consommateur) ; Android ARM64 sur appareil : 18 programmes sur 18 ; refit par plages : 17 ns par groupe de 64 points contre 29 ns avec deux appels |
| Jalon 11 — fonctions élémentaires rapides au choix | ✅ terminé le 2026-11-30 : matrice entièrement verte (17 configurations à 19 tests, installation et consommateur) ; Android ARM64 sur appareil : 18 programmes sur 18 ; écart mesuré avec les fonctions exactes : 2 (f32) et 2 (f64) valeurs représentables sous MSVC, 2 et 3 sous glibc, 2 (f32) et 2 (f64) sur l'appareil |

**Vérifié à la fin du jalon 7** : tout ce qui l'était à la fin du jalon 6, rejoué sur le nouvel
arbre : résultats identiques au bit près entre MSVC, clang-cl, clang++, GCC et le Clang du NDK, sur
x86-64 (scalaire, SSE2, SSE4.2, AVX2, AVX-512) et sur ARM64 (scalaire, NEON), à la compilation
comme à l'exécution ; précision des fonctions élémentaires (f32 : 0,5 ulp sur les 2^32 entrées ;
f64 : moins de 0,81 ulp) ; ASan, UBSan, TSan ; statique et partagé ; installation et consommateur
`find_package` sous Windows et Linux ; paquet Android installé. S'y ajoutent : les balayages, les
distances segment-triangle et segment-boîte et le rayon contre capsule, comparés à une référence
indépendante en f64 sans aucun désaccord ; les allers-retours écran et la décomposition ; les
noyaux fusionnés, identiques au bit près à leurs formules sur AVX2, AVX-512 et NEON, et absents du
code machine des unités exactes.

**Vérifié depuis (version 0.2.0)** : la matrice complète a été rejouée sur l'arbre 0.2.0, avec
Clang 18.1.3 sous Linux en plus (optimisé, puis sous ASan et UBSan). Aucune ligne de la
bibliothèque n'a dû changer, et Clang sous Linux donne les mêmes bits que les cinq autres chaînes
de compilation, noyaux fusionnés compris.

**Vérifié à la fin des jalons 8 et 9 (version 0.3.0)** : tout ce qui précède, rejoué sur le nouvel
arbre, et : les deux requêtes sur boîtes identiques au bit près à `intersect(RaySlabs, Aabb)` et à
`overlaps(Aabb, Aabb)`, par le chemin en ligne comme par les noyaux scalaire, SSE2, SSE4.2, AVX2,
AVX-512 et NEON ; le rayon préparé identique à la compilation et à l'exécution sur les cas qui
reposent sur le dernier bit ; le swing-twist, l'intégration de rotation et la base orthonormée
contre des références indépendantes ; `cbrt` correctement arrondie (0,5 ulp en f32 sur le
balayage, 0,5 ulp en f64 contre une référence à 80 bits, 494 vecteurs exacts sur 494) ; le culling
avec cône, les bornes et la distance maximale identiques à leurs formules sur chaque palier, en
mode exact comme en mode fusionné.

**Vérifié à la fin du jalon 10 (version 0.4.0)** : tout ce qui précède, rejoué sur le nouvel
arbre, et : `exp2`, `log2`, `log10`, `log1p`, `tanh` à 0,5 ulp en f32 sur le balayage et sous
1 ulp en f64 contre une référence à 80 bits (0,68 / 0,50 / 0,50 / 0,66 / 0,80), exactes sur les
puissances de deux et de dix ; `ldexp` et `frexp` exactes ; le test triangle contre boîte sans
aucun désaccord avec la distance entre les deux formes sur 40 000 paires ; les requêtes sur
segments contre les lancers de rayon ; les vecteurs de rotation, les quaternions duaux, les
secteurs, le codage octaédrique (6,4e-5 rad en 32 bits) et l'aléatoire sans état contre des
références indépendantes ; le noyau de translation sur chaque palier ; les mêmes empreintes sur
les six chaînes de compilation et sur ARM64.

**Vérifié à la fin du jalon 12 (version 0.6.0)** : tout ce qui précède, rejoué sur le nouvel
arbre (empreintes antérieures inchangées, noyaux de bornes réécrits compris), et :
`boundsOfPointRanges` identique au bit près à `boundsOfPoints` puis `maxDistanceSquared` plage par
plage, sur chaque palier ; `stableOrthonormalBasis` orthonormée (5e-16 en f64) et continue hors de
sa couture, là où `orthonormalBasis` saute de 2 sur un mur vertical ; la normalisation avec
tolérance ; les vitesses angulaires entre repères, exactes et cohérentes avec les rotations ;
`CounterRng` égal à `pcgHash(seed, key, subkey, n)` ; les mêmes empreintes sur les six chaînes de
compilation et sur ARM64.

**Vérifié à la fin du jalon 13 (version 0.7.0)** : tout ce qui précède, rejoué sur le nouvel
arbre (toutes les empreintes inchangées), et : les quatre arrondis vers `i64` et les trois vers
`i32` identiques à la bibliothèque C sur un balayage des motifs f32 et sur les entiers et moitiés
f64 à toutes les échelles, saturation et NaN compris, à la compilation comme à l'exécution, sur
x86-64 et par les instructions dédiées sur ARM64 ; `sectorOf` identique à sa définition pour
toute position et toute taille ; `libcyskalyr.so` qui trouve CySokl seule ; la publication d'un
préfixe fichier par fichier, fichier verrouillé compris.

**Vérifié à la fin du jalon 14 (version 0.8.0)** : tout ce qui précède, rejoué sur le nouvel
arbre (toutes les empreintes inchangées, noyaux de bornes réécrits pour NEON compris), et : les
deux noyaux de culling sur des enregistrements de quatre flottants, identiques au bit près aux
fonctions à un élément et aux noyaux sur tableaux séparés, dans trois dispositions, sur chaque
palier, en exact et en fusionné, sans lecture au-delà du dernier enregistrement ; le masque de
visibilité en octets et en liste ; les bornes de nuages contenant un NaN signalant ou des
infinis des deux signes, exactes sur chaque palier.

**Vérifié à la fin du jalon 15 (version 0.9.0)** : tout ce qui précède, rejoué sur le nouvel
arbre (toutes les empreintes inchangées), et : les poses rigides f32 identiques au bit près à un
`Transform` d'échelle un sur 20 000 cas ; les poses f64 contre les matrices ; la pose de monde
(position f64, rotation f32) sur 50 000 corps jusqu'à 10 millions de km, avec les mêmes bits où
que soit la paire dans le monde ; les bornes de monde qui contiennent 320 000 points, calculés
chacun par les deux chemins ; les trois chiffres mesurés identiques sur MSVC, clang-cl, GCC, Clang et le
Quest 3. **Non vérifié pour ce jalon** : les types dans Cyphys et CyVekyr eux-mêmes (aucune des
deux n'a encore été construite contre la 0.9.0) ; un schéma CyKive de ces types (il n'existe
pas).

**Vérifié à la fin du jalon 16 (version 0.10.0)** : tout ce qui précède, rejoué sur le nouvel
arbre (toutes les empreintes inchangées), et : les bornes de monde tournées en f32 qui
contiennent toujours 640 000 résultats et la boîte calculée entièrement en f64 ; le point f64
identique au bit près à la matrice de la rotation f32 ; les poses dans un repère, aller-retour à
10 000 km de son centre (0,0001 cm) ; le repère préparé une fois identique au repère préparé à
chaque appel ; `normalizedOr` ; les quatre chiffres affichés par les tests identiques sur MSVC,
clang-cl, GCC, Clang et le Quest 3. **Non vérifié pour ce jalon** : Cyphys construit contre la
0.10.0 ; la vitesse sous clang-cl et sous Clang Linux ; `rotate(DQuat, DVec3)` sous GCC en
dehors de ce seul usage ; la cause des 13 ns de l'agrandissement sur le Quest 3.

**Non vérifié** : macOS (aucune machine, jamais construit) ; libc++ sous Linux (Clang y a été
exécuté avec la bibliothèque standard de GCC ; libc++ n'a tourné que sur Android) ; Clang sous
Linux avec TSan ou en bibliothèque partagée ; Windows ARM64 autrement que par contrôle syntaxique ;
ARM64 sous sanitizers et sur d'autres appareils que le Quest 3 ; la variante partagée pour Android
(`--shared`) ; AVX-512 sur processeur Intel (seul un AMD Zen 4 a été mesuré) ; les balayages sur
une vraie scène et loin de l'origine en f32 ; **les fonctions des jalons 8 à 10 dans les
bibliothèques qui les ont demandées** : elles sont testées ici contre leurs définitions, pas
encore dans leur propre code ; l'identité de `pcgHash` avec les copies Slang de CyNebyr (même
formule, lue dans son code C++, shaders non exécutés ici) ; les fonctions élémentaires f32 sur les
2^32 entrées (le balayage couvre une entrée sur 509).

**Points connus** : un contact capsule contre boîte coûte 1,5 µs sur PC et 2,6 µs sur l'appareil
ARM64 (optimisation possible, voir `ConsumerHandoff.md`, section 8) ; un appel de noyau par le
dispatch coûte environ 16 ns quel que soit le nombre d'éléments, ce qui réserve les noyaux aux
tableaux (les deux requêtes sur boîtes le contournent jusqu'à 64 boîtes) ; `cbrt` coûte 15 à 30 ns
et les logarithmes f64 40 à 55 ns, plus que la bibliothèque C sous Linux et sur ARM64 ; les noyaux
d'animation demandés par CyKine ne sont pas faits (jalon 10, bloc B).

**Version** : 0.8.0 depuis le 2026-11-30 (jalon 14) : des ajouts, aucun résultat modifié.
0.7.0 : jalon 13, des ajouts, aucun résultat modifié.
0.6.0 : jalon 12, des ajouts, et un seul résultat modifié, celui de `CounterRng`. 0.5.0 : jalon 11. 0.4.0 : jalon 10. 0.3.0 : jalons 8 et 9. Ces
trois versions n'ajoutent que des fonctions, aucun résultat existant ne change. 0.2.0 : le jalon 7 avait ajouté
un argument aux fonctions de noyaux exportées, d'où la rupture de compatibilité binaire avec 0.1.0
(commit `cbc5906`).

**Commits** : les jalons 0 à 6 sont dans le commit `cbc5906` (branche `main`), le jalon 7 dans le
commit `ef660dc`, le passage en 0.2.0 et Clang sous Linux dans le commit `0b1c23a`, les jalons 8
à 10 (version 0.4.0) dans le commit `05bf008`, le jalon 11 (version 0.5.0) dans le commit
`dde36bf`, le jalon 12 (version 0.6.0) dans le commit `578184b`. Le tout a été fusionné dans
`main` le 2026-11-30. Le jalon 13 (version 0.7.0) est dans le commit `f8c373b`, le jalon 14
(version 0.8.0) dans le commit qui le suit. Les commits se font
sur demande explicite. Les agents des autres bibliothèques lisent les préfixes installés
(`build/install*`) : une version qui n'est pas commitée est pour eux une version qui bouge.
CySokl n'a pas été modifié (`git status` propre).
