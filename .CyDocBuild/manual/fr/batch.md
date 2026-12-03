---
id: batch
title: Opérations par lots
description: Transformer des tableaux, convertir les positions et utiliser les masques de visibilité.
section: CySkalyr
order: 60
sourceRevision: 2
parent: overview
---

## Préparer les données {#layout}

Incluez `cyskalyr/batch/Kernels.h`. Les vues par composante telles que `ConstVec3Soa` décrivent
des tableaux X, Y et Z séparés ; `Vec3Soa` décrit une sortie modifiable. Elles empruntent les
tampons : l’appelant gère stockage, capacité et durée de vie. Respectez le contrat de recouvrement
de chaque surcharge. Plusieurs opérations proposent aussi des surcharges sur tableaux contigus.

La conversion de positions contiguës relatives à la caméra s’écrit :

```cpp
worldToCameraRelative(worldPositions, origin, relativePositions, count);
```

L’entrée est un `const DVec3*`, la sortie un `Vec3*`, l’origine un `DVec3`. Chaque tampon
contient au moins `count` éléments. La soustraction reste en f64 puis est arrondie une fois en f32.

## Visibilité {#visibility}

`cullAabbs` reçoit une `ConstAabbSoa` ; les éliminations par sphères et sphères/cônes acceptent
aussi `ConstFloat4Records`. `recordsOf(spheres)` ou `recordsOf(cones)` adapte les types publics
contigus sans copie. Une vue personnalisée fournit un pas en octets et quatre composantes flottantes.

Allouez `(count + 63) / 64` mots pour le masque de visibilité `u64`. Le bit `i % 64` du mot
`i / 64` représente l’élément `i` ; la valeur renvoyée compte les éléments visibles. Utilisez
`visibilityToBytes` ou `visibleIndices` pour convertir le masque. Prévoyez la capacité maximale
documentée de la sortie avant l’appel ; les noyaux n’allouent pas.

## Choisir une opération {#operations}

L’API couvre les transformations de points et directions, les produits de matrices, la conversion
relative, les bornes de points et de plages, l’élimination par frustum et un rayon ou une boîte
contre de nombreuses boîtes. Elle ne propose pas de skinning ou d’opérations sur quaternions par lots.

La sélection et les noyaux sont utilisables depuis plusieurs threads ; leurs tampons doivent
rester valides et exempts d’accès concurrents incompatibles. Utilisez le [calcul Exact](doc:determinism#exact)
pour les résultats persistants ou rejoués. Les performances dépendent de la taille et du placement
en mémoire ; alignez si possible les grands tampons par composante sur 64 octets. Pour quelques
éléments, une opération inline peut éviter le coût de sélection indirecte.

## Fonctions élémentaires sur des tableaux {#array-math}

Incluez `cyskalyr/batch/ArrayMath.h` pour appliquer `sin`, `cos`, `sinCos`, `exp`, `exp2`, `log`
ou `log2` à un tableau de `f32` :

```cpp
cyskalyr::sinCos(angles, sines, cosines, count);  // exact
cyskalyr::fast::exp(levels, gains, count);        // rapide
```

Les surcharges exactes donnent à chaque élément les mêmes bits que la fonction scalaire, sur
toutes les machines : une boucle sur `cyskalyr::sin(x)` peut devenir un seul appel sans changer
les résultats. Les surcharges `cyskalyr::fast` sont plus rapides et précises à quelques ulps,
mais leurs bits peuvent varier d’une machine à l’autre : réservez-les aux résultats qui ne sont
pas reproduits ailleurs. Les éléments tels que NaN, les infinis ou les très grands angles
reçoivent le résultat de la fonction scalaire. Une sortie peut être le tableau d’entrée ;
`sines` et `cosines` doivent être des tableaux distincts.
