---
id: geometry
title: Géométrie et requêtes
description: Utiliser formes, bornes, rayons et balayages en translation.
section: CySkalyr
order: 70
sourceRevision: 1
parent: overview
---

## Formes et bornes {#shapes}

Les en-têtes `geom/` fournissent `Aabb`, `Sphere`, `Plane`, `Ray`, `Segment`, `Triangle`, `Capsule`,
`Obb` et `Frustum`, avec des alias f64 selon chaque en-tête. Une `Aabb` par défaut est vide :
son coin inférieur vaut l’infini positif et son coin supérieur l’infini négatif. C’est l’élément
neutre d’une expansion, pas une boîte de taille nulle. Testez `isEmpty()` avant centre ou étendues.

Utilisez `transformed` pour borner les formes transformées. Les bornes rigides mondiales sont
conservatrices et incluent une petite expansion liée aux erreurs arithmétiques ; ne la retirez
pas pour retrouver une boîte serrée calculée à la main. Les [bornes relatives](doc:large-worlds#precision)
arrondissent aussi vers l’extérieur.

## Rayons et visibilité {#rays}

`Intersections.h` fournit les lancers de rayons et tests de recouvrement ; `RaySlabs` prépare
un rayon pour plusieurs AABB. Lisez le contrat de l’intervalle et de la normale de la surcharge
choisie. Son paramètre n’est une distance que si la direction est unitaire. Vérifiez le contact
avant d’utiliser ses données. `Triangle.h` inclut les points les plus proches et les coordonnées barycentriques.

Construisez `Frustum::fromViewProjection(projection * view)` avec la caméra et l’origine du rendu.
`Screen.h` fournit la projection en pixels et les rayons de sélection, qui partent du plan proche.
Précisez le sens Y de l’espace clip. Pour de nombreuses bornes, utilisez l’[élimination par lots](doc:batch#visibility).

## Balayages et meshlets {#sweeps}

`Sweeps.h` interroge sphères, capsules et AABB en translation. Ces balayages ne font pas tourner
les formes. Ils ne proposent pas de boîte mobile contre un triangle ou une boîte orientée.
Avec un rayon de forme nul, la normale de contact peut ne pas avoir de sens ; utilisez un rayon
pour lancer un point.

`NormalCone` décrit les normales des triangles d’un meshlet et peut éliminer un groupe entièrement
tourné de dos, en complément des tests sphère/frustum. Ce n’est ni une hiérarchie de maillage ni
un solveur de collision. Respectez l’[ordre des sommets main gauche](doc:conventions#frame).
