# CySkalyr — Plan d'Architecture & Spécification Complète

> **Document de référence & brief d'implémentation** de **CySkalyr**, la librairie de maths 3D/4D
> SIMD de l'écosystème **Cyngine**, bâtie uniquement sur **CySokl 0.2**.
>
> **État : conventions validées le 2026-11-29** (section 4, choix recommandés retenus tels quels).
> L'implémentation a suivi la feuille de route de la section 6, jalon par jalon : **les jalons 0 à 7
> sont terminés** (état détaillé en section 8, preuves dans [Validation.md](Validation.md)).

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
  capsule, boîte), multiplication-addition fusionnée sur demande dans les noyaux.
* **Ne fait PAS** : aucune détection CPU, macro `CY_*`, primitif, PRNG ou conteneur redéfini
  (tout vient de CySokl) ; pas de physique, d'animation (courbes à clés, squelettes), de
  structures spatiales (BVH, octree), de science des couleurs avancée, de sérialisation.
* **Dépendance unique** : `CySokl::CySokl` (`find_package(CySokl 0.2 CONFIG REQUIRED)`).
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
│   ├── CySkalyrConfig.cmake.in                      # find_dependency(CySokl 0.2)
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
│   │   └── Math.h                                   # sqrt, sin, cos, tan, asin, acos, atan, atan2, exp, log, pow
│   ├── simd/                                        # SEULS headers autorisés à inclure des intrinsics
│   │   ├── Simd.h                                   # choix du backend inline : SSE2 | NEON | scalaire
│   │   └── Float4.h                                 # Float4, Mask4 (+ Int4 si nécessaire)
│   ├── linear/
│   │   ├── Vec2.h, Vec3.h, Vec4.h
│   │   ├── Quat.h, Rotator.h
│   │   ├── Mat3.h, Mat4.h, Mat3x4.h
│   │   ├── Transform.h
│   │   └── Decomposition.h                          # matrice -> translation, rotation, échelle
│   ├── conventions/
│   │   ├── Projection.h                             # lookBasis, lookAt, viewMatrix, perspective / ortho reversed-Z
│   │   ├── Screen.h                                 # Viewport, pixels <-> NDC, worldToScreen, screenRay
│   │   └── CoordinateSystems.h                      # conversions glTF, Unity, Blender (axes + unités)
│   ├── lwc/
│   │   └── WorldCoords.h                            # monde f64 -> caméra f32, changement d'origine
│   ├── geom/
│   │   ├── Aabb.h, Sphere.h, Plane.h, Obb.h, Frustum.h
│   │   ├── Ray.h                                    # Ray + Segment
│   │   ├── Triangle.h                               # Triangle + Capsule, points les plus proches
│   │   ├── Intersections.h                          # lancers de rayon, classification par un plan
│   │   └── Sweeps.h                                 # sphère, capsule ou boîte en translation
│   ├── batch/
│   │   ├── Kernels.h                                # API par lots (pointeurs + tailles, SoA / AoS)
│   │   └── Dispatch.h                               # selectKernels, activeKernelBackend, hasKernelBackend
│   ├── random/
│   │   └── Distributions.h                          # sur cysokl::Pcg32 / Xoshiro256
│   └── extra/                                       # selon la convention 8
│       ├── Color.h, Curves.h, Half.h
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
│   ├── KernelParityRegression.cpp
│   ├── RandomAndExtrasRegression.cpp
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
| Secteurs `i64` | Dehors pour 0.1 | voir 4.6 |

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

---

## 8. État d'exécution (2026-11-30) — plan terminé, jalon 7 compris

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

**Non vérifié** : macOS (aucune machine, jamais construit) ; libc++ sous Linux (Clang y a été
exécuté avec la bibliothèque standard de GCC ; libc++ n'a tourné que sur Android) ; Clang sous
Linux avec TSan ou en bibliothèque partagée ; Windows ARM64 autrement que par contrôle syntaxique ; ARM64 sous sanitizers
et sur d'autres appareils que le Quest 3 ; la variante partagée pour Android (`--shared`) ;
AVX-512 sur processeur Intel (seul un AMD Zen 4 a été mesuré) ; les balayages sur une vraie scène
(mesurés seulement sur des trajectoires dirigées vers l'obstacle) et loin de l'origine en f32.

**Points connus** : un contact capsule contre boîte coûte 1,5 µs sur PC et 2,6 µs sur l'appareil
ARM64 (optimisation possible, voir `ConsumerHandoff.md`, section 8).

**Version** : 0.2.0 depuis le 2026-11-30. Le jalon 7 n'ajoute que des fonctions et ne change aucun
résultat, mais les fonctions de noyaux exportées ont gagné un argument : la compatibilité binaire
avec 0.1.0 (commit `cbc5906`) est rompue, d'où le changement de version mineure.

**Commits** : les jalons 0 à 6 sont dans le commit `cbc5906` (branche `main`), le jalon 7 dans le
commit `ef660dc` qui le suit, le passage en 0.2.0 et l'ajout de Clang sous Linux dans le commit
d'après. Les commits se font sur demande explicite. CySokl n'a pas été modifié (`git status`
propre).
