---
id: random-extras
title: Aléatoire, couleurs et courbes
description: Générer des échantillons reproductibles et utiliser les compléments numériques.
section: CySkalyr
order: 80
sourceRevision: 1
parent: overview
---

## Échantillons reproductibles {#random}

Passez un générateur CySokl (`Pcg32` ou `Xoshiro256`) aux fonctions de `random/Distributions.h`.
Chaque générateur porte son état : fournissez une instance par thread ou système, avec une graine
explicite. La reproductibilité exige aussi le même ordre d’appels ; la graine seule ne rend pas
sûr un partage concurrent.

```cpp
cysokl::Pcg32 rng(42);
const Vec3 direction = inCone(rng, Vec3::up(), radians(25.0f));
```

Les distributions couvrent les échantillons uniformes, normaux et exponentiels, directions,
rotations, points dans des formes, mélange et choix pondéré. `random/Sequences.h` fournit des
hachages par compteur sans état et des suites de Halton. Les distributions standard `<random>`
sont hors du contrat de reproductibilité de CySkalyr.

## Couleurs et stockage {#colors}

`Color` stocke des composantes f32 linéaires ; `Color8` stocke des octets sRGB. Utilisez les
conversions fournies à cette frontière : valeurs linéaires et sRGB ne sont pas interchangeables.
Pour une image entière, envisagez une table précalculée au lieu d’évaluer une puissance par
composante. `Half` et `HalfVec2/3/4` compactent en demi-précision ; cela réduit le stockage, pas
l’erreur de calcul. Gardez f32 ou f64 si les calculs exigent cette précision.

## Courbes et compactage {#curves}

`extra/Curves.h` fournit les fonctions de progression, Bezier, Hermite et Catmull-Rom.
`extra/Packing.h` fournit des encodages compacts pour les données du moteur. Respectez les
plages d’entrée et les exigences de normalisation ; conservez les valeurs originales si un
aller-retour quantifié ne suffit pas. La bibliothèque fournit des outils mathématiques,
pas une machine à états d’animation ni un système de ressources de courbes.
