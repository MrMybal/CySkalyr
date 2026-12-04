# CySkalyr — compte rendu pour Cyngine

Réponse à la fiche `CyngineCore/docs/libraries/handoff/CySkalyr.md` (fiche 2 sur 10), écrite le
2026-12-04 par la session qui maintient CySkalyr. La révision à importer est le commit qui
contient ce fichier.

## Révisions

| | Révision |
|---|---|
| CySkalyr copié par le moteur | `2c30d13366d9b5f9f54db968ce4d67941b7a07c0` (0.10.0) |
| CySkalyr à importer | le commit qui contient ce fichier (version toujours 0.10.0, jalons 17 à 21 non publiés) |
| CySokl, contre lequel tout est validé | `2648905ac0d0e5c8a8139c1c43a048971232db11` (0.3.0) ; CySkalyr demande désormais `find_package(CySokl 0.3)` |
| CyInsightLib (seulement si la trace est active) | `fc67532b4e4d4a848820e537b594ccb003ef3895` (0.1.0), inchangé |

Point de départ : CySokl était fini (arbre propre, commit plus récent). CySkalyr a été reconstruit
contre lui et toutes ses suites repassées avant tout changement : rien n'a cassé.

## Bits : aucune fonction existante ne change

L'empreinte du monde ne doit pas bouger à cause de CySkalyr. Vérifié hors du dépôt : un
programme passe 29 groupes de fonctions exactes sur deux millions d'entrées chacun (la moitié
en motifs de bits quelconques). Les groupes couvrent :

- `sin`, `cos`, `tan`, `sinCos`, `atan`, `atan2`, `asin`, `acos` ;
- `exp`, `exp2`, `log`, `log2`, `log10`, `log1p`, `tanh`, `pow`, `sqrt`, `rsqrt`, `cbrt` ;
- la trigonométrie f64 ;
- `Vec3` (`normalize`, `cross`, `length`) ;
- `Quat` : produits, `normalize`, `rotate`, `inverseRotate`, `slerp`, `nlerp`, axe-angle ;
- `Mat3` et `Mat4` depuis un quaternion et TRS, produits, inverse, déterminant ;
- la composition de `Transform` ;
- `DVec3` et `DQuat`.

Les empreintes sont **identiques dans les 12 constructions**. Chacune croise un compilateur, un
jeu d'instructions et une révision :

- compilateurs : clang-cl 23.1.7 sous Windows, Clang 23.1.7 et GCC 13 sous Linux ;
- jeux d'instructions : SSE2 seul, ou AVX2 + FMA ;
- révisions : les en-têtes de `2c30d13` et ceux d'aujourd'hui.

Windows et Linux donnent les mêmes empreintes. Les noyaux par lots restent identiques au bit
près au chemin scalaire (`cyskalyr_kernel_parity_regression`).

## La FMA dans les en-têtes

`simd/ScalarFma.h` utilise une FMA seulement quand l'unité de traduction a le droit de l'émettre
(`__FMA__`, ou `__AVX2__` avec MSVC ; toujours sur ARM64 avec GCC ou Clang). Un module du moteur
compilé pour le socle SSE2 obtient le repli `a * b + c`. Deux usages :

- **les fonctions exactes** (noyaux courts de `core/Math.h`) : le résultat du noyau court n'est
  gardé que si un test d'arrondi prouve qu'il donne le même f32 que l'algorithme complet, avec
  ou sans fusion. **Mêmes bits avec ou sans FMA**, vérifié ci-dessus ;
- **`cyskalyr::fast`** (`fast::sin`, `fast::multiply`, `fast::rotate`, `fast::inverse`…) : un
  contrat de précision, pas de bits. Leurs résultats peuvent changer avec les options de
  compilation. Deux modules compilés l'un pour SSE2 et l'autre pour AVX2 + FMA n'obtiennent pas
  les mêmes valeurs. À garder hors de la simulation, comme la fiche le demande.

## Fichiers et options de noyaux : rien ne change

Depuis `2c30d13`, aucun fichier de noyau n'a été ajouté, renommé ou retiré, et aucune option n'a
changé. La table de la fiche est exacte pour `17a21f2` comme pour la révision à importer.

Une précision : `src/kernels/KernelsScalar.cpp` manque à la table. Il se compile avec les options
du module, sur toutes les plateformes. `src/kernels/KernelTable.h`, `Wide.h`, `KernelsImpl.inl`
et `ArrayMath.inl` sont inclus par les noyaux. Tout est décrit dans `docs/BuildManifest.md`
(nouveau).

Aucune nouvelle définition de construction. `CYSKALYR_SCALAR_FMA` se déduit des macros du
compilateur dans l'en-tête ; ce n'est pas une option.

## Nouveaux en-têtes depuis `2c30d13`

Une seule interface publique nouvelle :

- `cyskalyr/batch/ArrayMath.h` : fonctions élémentaires sur des tableaux, par la table de noyaux.
  `CySkalyr.h` l'inclut.

Trois en-têtes installés avec les autres, mais internes (inclus par `Math.h`, `FastMath.h`,
`Vec3.h`, `Quat.h`, `Mat4.h`) :

- `cyskalyr/simd/ScalarFma.h` : la FMA quand la cible l'a (voir plus haut) ;
- `cyskalyr/simd/Estimate.h` : l'estimation de racine inverse du processeur, affinée, pour
  `cyskalyr::fast` seulement ;
- `cyskalyr/simd/SinLanes.h` : le sinus sur quatre voies, utilisé par `slerp`.

Toutes les tables restent des constantes de compilation (`inline constexpr`). Rien ne s'exécute
avant `main`, rien n'est alloué, aucun fil n'est créé.

## Ce qui change dans la construction

- **La ligne du `.diff` est reprise** : `CYSKALYR_TRACE_ENABLED` suit `CYINSIGHTLIB_ENABLED`
  quand il n'est pas défini (`core/Config.h`). L'import devient une copie pure.
- **clang-cl ne reçoit plus `/fp:precise`** à côté de `/clang:-ffp-contract=off` ; il reçoit
  `/clang:-fno-fast-math`. Le modèle est le même ; Clang 23 refusait la paire.
- **`-Wno-c2y-extensions`** quand le compilateur le connaît. Seul un test en a besoin
  (`NoExceptionsSmoke.cpp`, par le `CY_TRY_ASSIGN` de CySokl) ; les sources de la bibliothèque
  n'utilisent pas `__COUNTER__`.
- **`CYSKALYR_CYNGINE_STRICT` et `CYSKALYR_CYNGINE_TIER`**, comme chez CySokl : les options du
  moteur et ses quatre paliers.
- **`scripts/validate_cyngine.py`** : les quatre paliers avec la chaîne du moteur, sous Windows
  et dans WSL. CySokl est compilé au même palier dans `build/deps/`, rien n'est écrit dans son
  dépôt.
- **`cyskalyr_kernel_symbols`** fonctionne avec `llvm-nm` et `llvm-objdump` quand `dumpbin`
  manque. En Shipping, les objets ThinLTO sont du bitcode : seuls leurs symboles sont vérifiés.

## Une correction de vitesse trouvée en mesurant dans vos conditions

Compilé pour SSE2 seul, comme dans vos modules, `sinCos(f32)` était devenu plus lent qu'à
`2c30d13` : 10,6 ns contre 6,0. Ses deux noyaux courts, chacun avec sa propre réduction, ne
gagnent qu'avec la FMA. Il ne les prend plus que là où la cible fusionne : 6,0 ns en SSE2 seul,
4,6 ns avec AVX2 + FMA (5,6 avant). Mêmes bits. `randomRotation` et `Quat::fromAxisAngle`
passent par `sinCos`.

## Tests

| Configuration | Résultat |
|---|---|
| Clang 23.1.7, chaîne du moteur, Debug, Development, Test et Shipping, sous Windows et sous Linux | 22 tests sur 22 dans chacun des 8 |
| Matrice habituelle (MSVC, clang-cl, GCC, Clang, sanitizers, partagé, repli scalaire) | 17 configurations, installation et projet consommateur, syntaxe ARM64 : tout passe |
| Android ARM64 sur le Quest 3, contre CySokl 0.3.0 | 20 programmes sur 20 en statique, 19 sur 19 en partagé |

`MigrationToolsRegression` passe en Debug (`/Od`) avec clang-cl 23.1.7 : le défaut `consteval`
vu avec 18.1.8 et 19.1.5 ne se produit pas ici. Votre contournement n'est peut-être plus
nécessaire, à vérifier de votre côté.

Suite nouvelle depuis `2c30d13` :

- `ArrayMathRegression`.

Suites modifiées :

- `RotationAndMatrixRegression` ;
- `ScalarMathRegression` ;
- `SimdLayerRegression`.

La liste complète est dans `docs/BuildManifest.md`.

Les deux suites souhaitées existent déjà :

- **parité bit à bit** : `KernelParityRegression` fait passer chaque opération par lots par
  toutes les tables de noyaux disponibles et la compare au bit près à la table scalaire. Les
  configurations `*-release-scalar` rejouent toutes les suites avec le repli scalaire de la
  couche SIMD inline ;
- **valeurs de référence** : `tests/MathReferenceVectors.h` contient les bits attendus des
  fonctions élémentaires. Les suites comparent en plus des empreintes écrites en constantes
  (outils de moteur, physique, aléatoire…). Aucune valeur attendue n'a changé depuis `2c30d13`.

## Mesures, avant et après

Conditions :

- machine : AMD Ryzen 9 7900X (AVX-512 disponible) ;
- compilation : `cyskalyr_measurements` de `2c30d13` et d'aujourd'hui, avec la chaîne du moteur
  (clang-cl 23.1.7, Release `/O2`, sans `/arch`) contre le même CySokl 0.3.0 ;
- noyaux : les fonctions inline sont compilées pour SSE2, comme dans vos modules ; les noyaux
  par lots sont choisis à l'exécution (AVX-512 ici) ;
- méthode : machine au repos, versions lancées en alternance, meilleur de quatre passages,
  en ns par appel.

| Fonction | `2c30d13` | Maintenant | |
|---|---|---|---|
| `exp` (f32) | 9,00 | 2,58 | ×3,5 |
| `exp2` (f32) | 13,60 | 2,45 | ×5,6 |
| `log` (f32) | 10,23 | 2,67 | ×3,8 |
| `log2` (f32) | 10,91 | 3,34 | ×3,3 |
| `pow` (f32) | 28,92 | 7,42 | ×3,9 |
| `sin` (f32) | 3,83 | 3,56 | ×1,08 |
| `cos` (f32) | 3,72 | 3,79 | ×0,98 |
| `atan2` (f32) | 4,75 | 4,60 | ×1,03 |
| `sinCos` (f32), boucle sur 4096 valeurs de [-100, 100] | 6,03 | 6,01 | ×1,00 |
| `inverse(Mat4)` | 9,38 | 6,55 | ×1,43 |
| `slerp(Quat, Quat)` | 30,94 | 15,32 | ×2,0 |
| `Transform` → `Mat3x4` | 2,62 | 2,11 | ×1,24 |
| `normal` (aléatoire) | 21,62 | 14,42 | ×1,50 |
| `onUnitSphere` | 13,59 | 12,37 | ×1,10 |
| `randomRotation` | 24,62 | 23,72 | ×1,04 |

Sans changement à 2 % près :

- `Quat * Quat`, `rotate(Quat, Vec3)` ;
- `Mat4 * Mat4`, `Transform * Transform` ;
- les fonctions f64 ;
- `tan`, `asin`, `atan`, `cbrt`, `log10`, `log1p`, `tanh` (f32).

`cos` (f32) reste 2 à 5 % plus lent sur [-100, 100] : laissé tel quel. Les fonctions sur des
tableaux (`batch/ArrayMath.h`, nouvelles) n'ont pas d'« avant ». Leurs temps sont dans
`docs/Validation.md` (jalons 17 et 19).

## Non vérifié

- Le regroupement des sources (unity build) des trois fichiers hors noyaux. Les fichiers de
  noyaux ne doivent jamais être regroupés.
- Les paliers avec la trace active (`--cyinsight-source`).
