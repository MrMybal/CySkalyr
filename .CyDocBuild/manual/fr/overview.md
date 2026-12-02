---
id: overview
title: CySkalyr
description: Mathématiques déterministes pour l’écosystème Cyngine.
section: CySkalyr
order: 0
sourceRevision: 1
---

CySkalyr 0.10.0 est une bibliothèque mathématique C++20 pour les développeurs de moteurs.
Elle fournit vecteurs, rotations, matrices, requêtes géométriques, coordonnées de grands mondes
et opérations SIMD sur des tableaux. Sa seule dépendance de bibliothèque est CySokl 0.2 ou
ultérieur. Elle n’utilise ni allocation, ni exception, ni RTTI.

## Commencer {#start}

1. [Compiler et intégrer la bibliothèque](doc:quickstart).
2. Découvrir les [conventions de coordonnées](doc:conventions).
3. Choisir les [types de transformations locales et mondiales](doc:transforms).
4. Respecter les règles des [calculs reproductibles](doc:determinism) dans chaque module.

Le repère est main gauche : +X vers l’avant, +Y vers la droite, +Z vers le haut ; une unité
vaut un centimètre. Les matrices multiplient des vecteurs colonnes et `parent * local`
applique d’abord la transformation locale.

## Choisir une tâche {#tasks}

| Tâche | Guide |
| --- | --- |
| Placer objets et corps rigides | [Transformations](doc:transforms) |
| Afficher loin de l’origine | [Grands mondes](doc:large-worlds) |
| Éliminer ou transformer des tableaux | [Opérations par lots](doc:batch) |
| Lancer des rayons et interroger des formes | [Géométrie](doc:geometry) |
| Générer du contenu reproductible | [Aléatoire et compléments](doc:random-extras) |
| Trouver le bon en-tête | [Carte de l’API publique](doc:api) |
| Résoudre un problème d’intégration | [Dépannage](doc:troubleshooting) |

## Version et compatibilité {#version}

Pendant la série 0.x, une version mineure peut modifier API, ABI ou bits des résultats. La
version 0.10.0 change deux résultats introduits en 0.9.0 : les bornes rigides mondiales et la
transformation d’un point local f64. Consultez l’[historique des versions](https://github.com/MrMybal/CySkalyr/blob/main/VERSION.md)
avant une mise à jour, les [limites des plateformes](doc:troubleshooting#platforms) et les [licences](doc:licenses).
