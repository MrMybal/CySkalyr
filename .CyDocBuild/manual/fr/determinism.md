---
id: determinism
title: Déterminisme et SIMD
description: Préserver les résultats reproductibles et choisir le calcul exact ou rapide.
section: CySkalyr
order: 50
sourceRevision: 2
parent: overview
---

## Contrat du calcul exact {#exact}

Les API par défaut exécutent les opérations dans un ordre fixe, y compris les fonctions
élémentaires et tous les niveaux SIMD. Avec des règles flottantes strictes, les mêmes entrées
prises en charge donnent les mêmes bits. Le signe et la charge utile des NaN ne sont pas définis.
Ce contrat ne couvre pas `std::sin`, les distributions aléatoires standard ni les variantes
explicitement rapides décrites ci-dessous.

N’activez pas `-ffast-math`, `-Ofast`, `/fp:fast` ou la contraction implicite des multiplications
et additions. Conservez `-ffp-contract=off`, propagé par la cible CMake, pour GCC et Clang ;
utilisez `/fp:precise` avec MSVC. Évitez `-march=native` pour les exécutables portables.
Vérifiez `floatEnvironmentIsStrict()` dans chaque module appelant et
`libraryFloatEnvironmentIsStrict()` pour la bibliothèque compilée.

Qualifiez les appels scalaires (`cyskalyr::sin(angle)`) : après un `using namespace cyskalyr`
global, `sin` est volontairement ambigu avec la bibliothèque C.

## Chemins exacts et rapides {#fast}

| Choix | Utilisation |
| --- | --- |
| `cyskalyr::sin`, `cos`, `exp`, `log`, etc. | Relectures, simulation, données persistantes et empreintes |
| `cyskalyr::fast::sin`, etc. | Bibliothèque C de la plateforme ou polynôme court à l’exécution ; résultats variables |
| `cyskalyr::fast::normalize`, `multiply`, `rotate`, `slerp`, `inverse` | Estimation matérielle, multiplications-additions fusionnées ou moins de divisions ; résultats variables |
| `KernelArithmetic::Exact` | Calcul par lots par défaut, reproductible entre niveaux SIMD |
| `KernelArithmetic::Fused` | Demande explicite de FMA par appel, selon disponibilité |

Une fonction élémentaire rapide utilise l’implémentation exacte en expression constante : les
bits à la compilation et à l’exécution peuvent donc différer. En `f32`, `fast::sin`, `cos`,
`sinCos` et `atan2` sont des polynômes courts, à 0,61 ulp au plus des fonctions exactes.
`fast::normalize` (`Vec3`, `Quat`) reste à 5 × 2^-23 en relatif de `normalize`, et `fast::slerp`
à 6 × 2^-24 de `slerp`. `fast::multiply` (`Quat` par `Quat`, `Mat4` par `Vec4`) et `fast::rotate`
utilisent des multiplications-additions fusionnées là où la cible les a : à 6 × 2^-24 du produit
exact, à 12 × 2^-24 |v| de `rotate`. `fast::inverse(Mat4)` reste à 8 × 2^-24 k max|inverse| (k le
conditionnement), et à 2 ulp de `inverse` là où la cible ne fusionne pas. Le calcul fusionné peut différer
d’Exact et du matériel sans FMA. Conservez une même politique pour un calcul reproductible.

## Deux étages SIMD {#simd}

La couche inline choisit SSE2, NEON ou le repli scalaire à la compilation. Les noyaux sur tableaux
choisissent SSE2, SSE4.2, AVX2, AVX-512 ou NEON à l’exécution, avec des unités compilées séparément.
Aucun drapeau d’architecture global n’est nécessaire. `selectKernels()` actualise le choix après
une modification de la limite CPU de CySokl. La première utilisation sélectionne automatiquement.

La reproductibilité ne rend pas toute expression mathématiquement exacte : les fonctions
élémentaires ont des bornes d’erreur documentées et des formules équivalentes par quaternion ou
matrice peuvent arrondir différemment. Gardez un chemin API cohérent et des tolérances adaptées.
