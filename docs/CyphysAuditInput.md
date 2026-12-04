# Entrée pour l'audit de Cyphys : ce que l'audit de CySkalyr a établi

Document à donner tel quel à l'audit du moteur physique. Il résume l'audit de CySkalyr du
2026-12-04 (bibliothèque de maths utilisée par Cyphys), ce qui a changé dans CySkalyr à sa suite
(jalon 22), et ce que cet audit a vu dans Cyphys en le lisant. Chaque chiffre dit comment il a
été obtenu ; ce qui n'a pas été mesuré est marqué comme tel.

## 1. État des deux dépôts

| | |
|---|---|
| CySkalyr audité | `main` à `36cf785` (version 0.11.1) ; ce qui en est sorti, le jalon 22, est la **version 0.12.0** : le commit qui contient ce fichier |
| Cyphys lu | `e02407a` (version 0.4.0, construit contre CySkalyr 0.11.1), en lecture seule : rien n'y a été modifié ni exécuté |
| Ce que Cyphys voit aujourd'hui | Cyphys `e02407a` a été construit contre la 0.11.1. Les préfixes installés `build/install*` de CySkalyr sont ceux de la **0.12.0** depuis sa publication (2026-12-04) : `Vec3A`, `Vec3Wide`, `Mat3Wide` et les chargements transposés y sont. `find_package(CySkalyr 0.11)` accepte la 0.12.0 ; la bibliothèque partagée change de SOVERSION (0.12) : Cyphys doit être reconstruit contre elle |
| Validation du jalon 22 (2026-12-04) | matrice Windows + Linux verte (17 configurations à 23 tests : MSVC, clang-cl, GCC, Clang, ASan, UBSan, TSan, repli scalaire, statique et partagé) ; quatre paliers du Clang 23.1.7 du moteur sous Windows et Linux (23 tests sur 23 chacun) ; Quest 3 : 21 programmes sur 21 (20 sur 20 en partagé). Détail : `docs/Validation.md`, section « Jalon 22 » |
| Ce qui profite à Cyphys sans rien changer, dès cette version | sous Clang : `cross`, `rotate`, `normalize(cross(...))` sur des `Vec3` temporaires ; `overlaps` des boîtes f32 (section 4). Les boîtes f64 de la phase large ne changent pas |

## 2. Conditions de mesure

- Compilateur du moteur : Clang 23.1.7, `-O2 -ffp-contract=off -fno-fast-math -fno-exceptions
  -fno-rtti`, en-têtes compilés pour SSE2 seul (les modules du moteur) et pour `x86-64-v3`.
- Machine : AMD Ryzen 9 7900X. Appareil : Meta Quest 3 (ARM64, NDK r27, Clang 18).
- Programmes hors dépôt, chaque ligne comparée entre `36cf785` et l'arbre de travail, cinq
  passes entrelacées, meilleur temps. Le bruit de la machine est de ±15 % d'une passe à
  l'autre : seuls les écarts de 10 à 20 % et plus sont retenus.
- Les bits sont les mêmes sur toutes les lignes (empreintes comparées), sur SSE2, AVX2 et NEON.
- Contrôle sous les autres compilateurs (GCC 13, MSVC 19.40, clang-cl) : aucune fonction
  existante n'y ralentit ; leurs chiffres sont dans `docs/Validation.md` (jalon 22) et la
  section `registers` de `cyskalyr_measurements`. **Les gains de la section 4.1 sont ceux de
  Clang** : GCC et MSVC gardent leur code d'origine pour ces fonctions.

## 3. Ce que l'audit de CySkalyr conclut

1. **Les méthodes sont bonnes.** Fonctions exactes sans FMA ni estimation de racine, mêmes bits
   sur SSE2, AVX2, AVX-512 et ARM64, à la compilation comme à l'exécution ; versions rapides
   explicites dans `cyskalyr::fast`. Rien à reprendre sur le fond.
2. **Le LWC est bien posé** : positions en f64, solveur et géométrie locale en f32
   (`WorldRigidTransform`, `toCameraRelativeBounds`, `transformed(WorldRigidTransform, Aabb)`).
   C'est le bon partage ; passer le solveur en f64 coûterait la moitié de la largeur SIMD pour
   rien.
3. **Les coûts trouvés sont des coûts d'organisation, pas d'arithmétique** :
   - un `Vec3` de 12 octets n'a pas de registre à lui ; un `Vec3` temporaire relu par un
     chargement plus large que les écritures qui l'ont produit bloque la retransmission
     écriture-lecture (10 à 12 cycles) ;
   - des comparaisons chaînées par `&&` deviennent des branches, chères dès que la réponse ne se
     devine pas ;
   - sur NEON, une permutation de trois voies coûtait deux instructions.

## 4. Ce qui change dans CySkalyr (jalon 22)

Aucun bit ne change. Ce qui ralentissait une expression existante n'a pas été retenu.

### 4.1 Fonctions existantes, plus rapides sans rien changer chez l'appelant

Rapport avant / après (plus grand que 1 = plus rapide), mêmes bits.

| Expression | x86-64 SSE2 | x86-64-v3 | Quest 3 |
|---|---|---|---|
| `cross(a - b, c - d)` (opérandes temporaires) | ×1,62 | ×1,58 à 1,71 | ×2,76 |
| `cross(a, b)` sur deux tableaux | égal | égal | ×3,16 |
| `v = rotate(q[i], v)` en chaîne | ×1,27 | ×1,34 | ×1,53 |
| `rotate(q, v)`, `fast::rotate` au repos | égal | égal | ×1,90, ×2,1 |
| `transformPoint(RigidTransform, p)` | égal | égal | ×1,84 |
| `normalize(cross(...))` en chaîne | ×1,37 | ×1,34 | ×1,13 |
| `determinant(Mat3)`, `inverse(Mat3)` | égal | égal | ×1,69, ×1,22 |
| `orthonormalize(M[i] * M)` en chaîne | ×1,09 | ×1,14 | ×1,05 |
| lignes de contact écrites avec `Vec3` | ×1,04 à 1,07 | ×1,06 à 1,10 | ×1,03 à 1,08 |

### 4.2 `overlaps` et `overlapsInterior` des boîtes f32 sans branche

Trois voies, même table de vérité, boîtes vides et NaN compris. Le coût devient **constant**,
quelle que soit la réponse. Les boîtes f64 (`DAabb`) gardent leur code.

| ns par test, avant → après | x86-64 SSE2 | x86-64-v3 | Quest 3 |
|---|---|---|---|
| une boîte contre les autres, réponse imprévisible | 1,07 → 0,71 | 1,03 → 0,49 | 4,0 → 2,8 |
| une boîte contre les autres, presque toujours oui | 1,66 → 0,71 | 1,44 → 0,49 | 4,0 → 2,8 |
| une boîte contre les autres, presque toujours non | 0,6 à 0,8 → 0,71 | 0,61 → 0,49 | 3,7 → 2,8 |
| paires d'un tableau, réponse imprévisible | 1,42 → 1,00 | 1,76 → 0,59 | 4,6 → 4,7 |
| paires d'un tableau, presque toujours oui | 1,81 → 1,00 | 2,32 → 0,59 | 5,1 → 4,7 |
| paires d'un tableau, presque toujours non | **0,54 → 1,00** | 0,59 → 0,59 | **3,2 → 4,7** |

Le cas perdant : une réponse presque toujours négative, où l'ancienne forme sortait au premier
test (paires d'un tableau, et de 0,1 à 0,2 ns contre une boîte de requête selon le compilateur).
Une traversée d'arbre, dont la réponse ne se devine pas, gagne.

**Boîtes f64, mesuré puis écarté.** Les mêmes comparaisons reliées par `&` donnaient, contre une
boîte de requête, 1,05 → 0,73 ns en SSE2 sous Clang et 4,3 → 3,3 ns sur le Quest 3, mais
3,4 ns constants sous MSVC (0,6 à 3,1 avant) et 1,15 ns en AVX2 sous Clang (0,6 à 1,6 avant).
Aucune forme n'était plus rapide ou égale partout : `overlaps(DAabb, DAabb)` n'a pas changé.

### 4.3 `Vec3A` : un vecteur dans un registre (`cyskalyr/linear/Vec3A.h`)

Trois f32, 16 octets alignés sur 16. `Vec3` reste le type des données ; `Vec3A` est le type du
**calcul** d'une boucle chaude. Chaque fonction rend dans x, y, z **les bits de la fonction de
`Vec3` du même nom** : `+ - * /`, `dot`, `cross`, longueurs, `normalize`, `normalizeOr`, `min`,
`max`, `clamp`, `abs`, `lerp`, `reflect`, `projectOnPlane`, `rotate(q, v)`,
`inverseRotate(q, v)`, `Mat3 * Vec3A`, `fast::normalize`. Conversion : `Vec3A(v)` et `v.xyz()`.

Lignes d'un solveur de contact (deux produits vectoriels, un produit scalaire, quatre mises à
jour, deux corps lus et réécrits), ns par ligne, mêmes bits que la version `Vec3` :

| | x86-64 SSE2 | x86-64-v3 | Quest 3 |
|---|---|---|---|
| `Vec3` partout (inertie inverse diagonale) | 6,9 | 6,5 | 24 à 28 |
| `Vec3A` pour le calcul, données restées en `Vec3` | 5,7 (×1,20) | 5,1 (×1,27) | 17 à 20 (×1,24 à 1,42) |
| `Vec3A` stocké (16 octets) | 4,3 (×1,61) | 4,2 (×1,53) | 15 à 17 (×1,45 à 1,68) |
| `Mat3 * Vec3` (inertie inverse pleine) | 10,0 | 9,8 | 28 à 32 |
| `Mat3 * Vec3A` | 6,3 (×1,59) | 6,1 (×1,60) | 20 à 23 (×1,36 à 1,38) |
| quatre lignes par paire de corps, `Vec3` → `Vec3A` stocké | 10,3 → 7,5 (×1,37) | 9,8 → 7,5 (×1,31) | 27 → 20 (×1,38) |
| quatre lignes par paire, `Mat3 * Vec3` → `Mat3 * Vec3A` | 12,8 → 9,5 (×1,36) | 12,6 → 9,6 (×1,32) | 30 → 24 à 28 (×1,09 à 1,24) |

### 4.4 `Vec3Wide`, `Mat3Wide` : quatre à la fois (`cyskalyr/linear/Vec3Wide.h`)

Structure de tableaux sur `simd::Float4` : `gather` / `scatter` depuis et vers quatre `Vec3` ou
`Vec3A`, `load` / `store` pour des données déjà rangées en trois tableaux,
`simd::loadTransposed`, `storeTransposed`, `transpose4`. **Chaque voie a les bits de la fonction
scalaire** (`dot` : `(x*x' + y*y') + z*z'` ; `Mat3Wide * Vec3Wide` : `(c0*v.x + c1*v.y) + c2*v.z`).

Quatre lignes indépendantes (huit corps différents), corps relus et réécrits un par un
(`gather` / `scatter`), mêmes bits que les lignes prises une à une :

| ns par ligne | x86-64 SSE2 | x86-64-v3 | Quest 3 |
|---|---|---|---|
| `Vec3`, une ligne à la fois | 6,7 | 6,3 | 24 |
| `Vec3Wide`, inertie diagonale | 4,1 (×1,64) | 3,7 (×1,69) | 12 à 14 (×1,7 à 2,0) |
| `Mat3 * Vec3`, une ligne à la fois | 10,0 | 9,8 | 28 à 32 |
| `Mat3Wide * Vec3Wide` | 5,0 (×2,02) | 4,4 (×2,20) | 16 à 18 (×1,8) |

### 4.5 Mesuré puis écarté

- `Mat3 * Mat3` et `Mat3 * Vec3` en voies pour les types de 12 et 36 octets : plus rapides au
  repos (×1,2 à 1,4), plus lents dans les chaînes (`R * diag * Rᵗ` 0,78 ; `(M * N) * v` 0,54 à
  0,71 ; matrice temporaire lue colonne par colonne 0,14 à 0,31). `Mat3` n'a pas changé.

## 5. Ce que l'audit de CySkalyr a vu dans Cyphys (`e02407a`, lecture seule)

Ce sont des constats de lecture et des gains **attendus** d'après les mesures ci-dessus. Aucun
n'a été mesuré dans Cyphys : c'est à l'audit de Cyphys de le faire.

### 5.1 Le solveur scalaire est exactement la ligne mesurée

`src/dynamics/SolverInternal.h` : `warmStartContact`, `solveContact`, `restituteContact`
copient `vA, wA, vB, wB` dans des `cyskalyr::Vec3` locaux, puis par point :

```cpp
const Vec3 dv = (vB + cross(wB, pt.anchorB)) - (vA + cross(wA, pt.anchorA));
const float vn = dot(dv, n);
...
applyImpulsePair(...);   // vA -= P * mA;  wA -= iA * cross(rA, P);  vB += P * mB;  wB += iB * cross(rB, P);
```

C'est la ligne « `Mat3 * Vec3` (inertie inverse pleine) » de la section 4.3. Piste : garder les
structures (`SolverBody`, `ContactConstraint`) telles quelles et passer les **locaux** en
`Vec3A` (`Vec3A vA(A.v)` ... `A.v = vA.xyz()`), `applyImpulsePair` prenant des `Vec3A` et la
`Mat3`. Mêmes bits par construction (à confirmer par les tests de déterminisme de Cyphys).
Gain attendu d'après 4.3 : ×1,2 à 1,6 sur x86-64, ×1,1 à 1,4 sur le Quest 3, à mesurer sur un
vrai pas de simulation. Les ancres et axes du contact (`anchorA`, `anchorB`, `normal`,
`tangent1`, `tangent2`) sont relus à chaque itération : les convertir une fois par contrainte
et par passe, pas une fois par point.

Attention à `SolverBody` : `Vec3 v` suivi de `float invMass` forme un bloc de 16 octets, de
même `w` et `linearDampingFactor`. Ne pas remplacer ces `Vec3` par des `Vec3A` en espérant
garder le flottant voisin dans le quatrième champ : le `padding` d'un `Vec3A` est écrasé par
toute affectation d'un résultat.

### 5.2 `src/dynamics/Wide4.h` duplique ce que CySkalyr offre maintenant

Cyphys a ses propres intrinsics (SSE2, NEON, repli scalaire) pour le solveur des grandes îles.
Correspondance :

| Cyphys `wide::` | CySkalyr |
|---|---|
| `F4`, `splat`, `zero`, `load`, `store` (alignés) | `simd::Float4`, `splat`, `zero`, `load4a`, `store4a` (`load4`, `store4` sans alignement) |
| `+ - * /`, `sqrt`, `min`, `max` | les mêmes sur `Float4` |
| `greater`, `notEqual`, masque porté par un `F4` | `cmpGt`, `cmpNe` (et `cmpGe`, `cmpEq`, `cmpLt`, `cmpLe`), type `Mask4` |
| `select(mask, a, b)`, `maskAnd`, `maskOr`, `anyLane` | `select`, `&`, `\|`, `~`, `anyTrue`, `allTrue`, `moveMask` |
| `loadTransposed`, `storeTransposed` | `simd::loadTransposed`, `simd::storeTransposed`, `simd::transpose4` |
| `V4`, `dot`, `cross`, `* F4` | `Vec3Wide`, mêmes formules dans le même ordre |
| `M4`, `mul(M4, V4)` | `Mat3Wide`, `Mat3Wide * Vec3Wide`, même ordre `(c0*x + c1*y) + c2*z` |

À vérifier par l'audit de Cyphys : que le remplacement donne les mêmes bits (les formules lues
sont identiques ; `min` et `max` suivent la même règle des deux côtés, `a > b ? a : b` et
`b > a ? a : b`, y compris sur NEON), et qu'il ne coûte rien. Intérêt : un seul jeu
d'intrinsics dans le moteur, testé sur les trois architectures, et le repli scalaire de
CySkalyr déjà exécuté dans sa matrice (`*-release-scalar`).

`WideContactPoint` et `WideContactBatch` rangent déjà leurs vecteurs en `float[3][4]` :
`Vec3Wide::load(p[0], p[1], p[2])` les lit sans transposition.

### 5.3 La phase large teste des boîtes f64

`src/collision/BroadPhase.cpp` : `Dbvt::queryAabb` et `queryAabbProxies` appellent
`cyskalyr::overlaps(n.bounds, query)` sur des `DAabb`, une boîte de requête contre les nœuds.
Ce test **n'a pas changé** dans CySkalyr (section 4.2) : il reste une chaîne de douze
comparaisons avec branches, 1,0 ns quand la réponse ne se devine pas, 1,6 ns quand elle est
oui, 0,6 ns quand elle est non (x86-64, Clang 23) ; 4,0 à 4,4 ns sur le Quest 3.

Deux pistes, à évaluer par l'audit de Cyphys :

1. **Le test sans branche, écrit dans Cyphys pour son compilateur.** Cyphys est compilé par le
   Clang du moteur ; la forme reliée par `&` y donne 0,73 ns constants en SSE2 (×1,4 quand la
   réponse ne se devine pas, ×2,3 quand elle est oui) et 3,3 ns sur le Quest 3 (×1,3). CySkalyr
   ne peut pas la prendre pour tous ses utilisateurs (MSVC, AVX2) ; un moteur à compilateur
   unique le peut, pour sa traversée d'arbre, après mesure sur un vrai pas.
2. **Un arbre en f32 relatif.** Un nœud de 80 octets (48 de boîte f64) ne tient pas dans une
   ligne de cache. Un arbre dont les boîtes sont des `Aabb` f32 relatives à une origine (celle
   de l'île, du secteur ou de la grille locale), obtenues par
   `toCameraRelativeBounds(DAabb, origine)` (conservatif : la boîte f32 contient la boîte f64),
   divise la boîte par deux et prend le test en trois voies de la section 4.2 (0,7 ns constants
   en SSE2, 2,8 ns sur le Quest 3). Les positions restent en f64 ; seul l'index spatial passe en
   f32. Ce qu'il faut prouver avant : que l'arrondi conservatif n'ajoute pas de paires au point
   de coûter plus qu'il ne rapporte loin de l'origine, et que le changement d'origine ne force
   pas à reconstruire l'arbre.

### 5.4 Mode exact ou rapide

`src/core/FpMode.h` choisit par `CYPHYS_DETERMINISTIC` entre les fonctions exactes et
`cyskalyr::fast` (`rotate`, produit de quaternions, ...). Les types en registre sont du côté
exact : mêmes bits que `Vec3`. Il n'existe pas de `fast::rotate(Quat, Vec3A)` ni de produit
fusionné pour `Vec3A` ou `Vec3Wide` : si le mode non déterministe en a besoin, c'est une
demande à adresser à CySkalyr.

## 6. Règles de performance trouvées, valables pour le code de Cyphys

1. **Un `Vec3` temporaire relu tout de suite coûte.** Écrire le calcul d'une boucle chaude en
   `Vec3A` de bout en bout (une conversion à l'entrée, une à la sortie) plutôt qu'alterner
   `Vec3` et accès par voies.
2. **`M * (N * v)` plutôt que `(M * N) * v`** : deux produits matrice-vecteur (18 multiplications)
   au lieu d'un produit de matrices puis un produit (36), et pas de matrice temporaire.
3. **Stocker en 16 octets ce que le solveur relit à chaque itération** (vitesses, bras de
   levier, axes) : ×1,6 contre ×1,2 pour le même calcul sur des données de 12 octets. Les
   données froides restent en `Vec3`.
4. **Par quatre seulement quand les quatre lignes sont indépendantes** (coloriage) : mêmes bits
   que ligne par ligne si l'ordre d'application est le même. Avec `gather` / `scatter` depuis
   des corps rangés un par un, le gain sur l'inertie diagonale est celui de `Vec3A` ; il vient
   surtout avec l'inertie pleine (×2) ou avec des corps déjà rangés en tableaux.
5. **Un test dont la réponse ne se devine pas s'écrit sans branche** ; un test presque toujours
   faux garde sa sortie rapide. `overlaps` des boîtes f32 est maintenant de la première sorte :
   dans une boucle de paires presque toujours disjointes, tester d'abord un axe à la main.
6. **Sur ARM64, mesurer** : `cross` par composantes y est 2,3 fois plus rapide que la forme en
   voies pour des `Vec3` de 12 octets, à l'inverse de l'intuition ; plusieurs gains du tableau
   4.1 n'existent que sur le Quest 3.
7. **Les modules du moteur compilent les en-têtes pour SSE2 seul** : mesurer dans ce mode aussi.
8. **Ce qui gagne sous un compilateur peut perdre sous un autre.** Deux formes plus rapides sous
   Clang ont été trouvées plus lentes sous GCC et MSVC pendant ce jalon (chargements de deux
   flottants, comparaisons f64 reliées par `&`). Cyphys se construit aussi avec GCC
   (`3dd0498`) : mesurer sous chaque compilateur visé avant de généraliser, ou réserver la forme
   à celui où elle gagne.
9. **`Vec3A` sert aux chaînes, pas aux boucles d'une seule opération.** Une boucle qui applique
   une opération à des tableaux de `Vec3` est vectorisée par le compilateur d'un élément à
   l'autre (GCC, et le Clang du NDK sur le Quest 3) ; la même boucle en `Vec3A` ne l'est plus.
   Mesuré sur le Quest 3 par `cyskalyr_measurements --only registers`, ns par élément, `Vec3` →
   `Vec3A` : `dot` 0,80 → 1,19 ; `cross(a, b)` 1,17 → 1,68 ; `length` et `distance` 2,26 →
   3,19 ; `Mat3 * cross(a, b)` 4,00 → 5,51 ; alors que les lignes de solveur du même programme
   gagnent ×1,24 à ×1,91 (24,8 → 15,0 ns en `Vec3A` stocké, 24,7 → 13,0 par quatre). Et sous
   MSVC, convertir en `Vec3A` des données de 12 octets qui viennent d'être écrites coûte
   (ligne de contact 8,9 → 15,8 ns) : convertir aux bords de la boucle, ou stocker en 16 octets
   (×1,14), ou passer par quatre (×1,9 à 2,1).

## 7. Déterminisme : ce qui est garanti, ce que Cyphys doit vérifier

Garanti par CySkalyr (tests `cyskalyr_register_and_wide_regression`, SSE2, NEON, repli
scalaire, à la compilation) :

- `Vec3A`, `Vec3Wide`, `Mat3Wide` : mêmes bits que `Vec3` et `Mat3`, valeurs spéciales
  comprises (NaN, infinis, zéros signés, sous-normaux) ;
- une ligne de contact résolue par quatre égale la même ligne résolue seule ;
- `overlaps` des boîtes f32 : même réponse qu'avant sur toutes les boîtes, vides et NaN
  compris.

À vérifier dans Cyphys :

- l'**ordre d'application des lignes** : passer par quatre ne change les bits que si l'ordre
  change. `tests/DeterminismRegression.cpp` (un fil égale N fils, SIMD égale scalaire, voir
  `docs/Determinism.md` de Cyphys) doit rester vert, avec les mêmes empreintes, après chaque
  remplacement ;
- le **quatrième flottant** d'un `Vec3A` : jamais dans une empreinte, un `memcmp`, une
  sérialisation ou une clé de hachage (utiliser `==`, `hash()`, ou `xyz()`) ;
- les **sous-normaux** : CySkalyr ne touche pas au mode du processeur (ni FTZ ni DAZ). Si
  Cyphys les active sur ses fils de travail, il doit le faire sur tous, sinon les bits
  dépendent du fil ;
- les **exceptions flottantes** : aucune fonction de `Vec3A` ne divise par le remplissage, mais
  ses voies inutilisées contiennent des valeurs quelconques après un calcul ; un programme qui
  démasque les exceptions flottantes doit le savoir.

## 8. Questions que l'audit de Cyphys devrait trancher

1. Où va le temps d'un pas : solveur scalaire des petites îles, solveur par quatre des grandes
   îles, phase étroite (`NarrowPhase.cpp` : 109 lignes avec `dot`, 18 avec `cross`, 12 avec
   `normalize`), phase large, intégration ? Les pistes 5.1 à 5.3 ne valent que là où le temps
   est.
2. La mise à jour de l'inertie monde (`R * I * Rᵗ`, une fois par corps et par pas) : est-elle
   écrite avec deux produits de matrices, ou directement (formule symétrique, six termes) ?
3. Le solveur par quatre précalcule déjà les termes angulaires (`rnA`, `inA`, ...) : le solveur
   scalaire des petites îles peut-il faire de même, ou passer lui aussi par les lots de quatre ?
4. Les articulations (`src/constraints/`) et le CCD (`src/dynamics/Ccd.cpp`) n'ont pas été
   lus par cet audit.
5. `src/simd/Avx2.cpp` et `SimdKernels.h` : des noyaux propres à Cyphys. Recoupent-ils des
   noyaux par lots de CySkalyr (`batch/Kernels.h`) ?
6. La phase étroite en f32 local : dans quel repère (corps A, île, secteur), et l'erreur loin
   de l'origine est-elle bornée par construction ?

## 9. Non vérifié par l'audit de CySkalyr

- Rien n'a été mesuré dans Cyphys : tous les gains de la section 5 sont des extrapolations de
  programmes de mesure isolés.
- Les chiffres x86-64 viennent d'un seul processeur (Zen 4) ; ceux d'ARM64 d'un seul appareil
  (Quest 3), dont la fréquence varie d'une passe à l'autre (d'où les fourchettes).
- La vitesse des nouveaux types sous MSVC avec `/arch:AVX2`, sur Windows ARM64 et sur macOS
  n'a pas été mesurée.
- Le remplacement de `Wide4.h` n'a pas été essayé.
- La piste de l'arbre f32 relatif (5.3) n'a pas été prototypée.
