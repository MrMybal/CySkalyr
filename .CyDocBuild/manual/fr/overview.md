---
id: overview
title: CySkalyr
description: Mathématiques déterministes pour l’écosystème Cyngine.
section: CySkalyr
order: 0
sourceRevision: 2
---

CySkalyr 0.12.1 est une bibliothèque mathématique C++20 pour les développeurs de moteurs.
Elle fournit vecteurs, rotations, matrices, requêtes géométriques, coordonnées de grands mondes
et opérations SIMD sur des tableaux. Sa dépendance de bibliothèque requise est CySokl 0.4.0 ou
ultérieur. Les calculs normaux n’utilisent ni allocation, ni exception, ni RTTI. Le
[traçage CyInsightLib](doc:tracing) optionnel enregistre les opérations compilées par lots.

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
| Mesurer l’application et ses appels par lots | [Traçage CyInsightLib](doc:tracing) |
| Lancer des rayons et interroger des formes | [Géométrie](doc:geometry) |
| Générer du contenu reproductible | [Aléatoire et compléments](doc:random-extras) |
| Trouver le bon en-tête | [Carte de l’API publique](doc:api) |
| Résoudre un problème d’intégration | [Dépannage](doc:troubleshooting) |

## Version et compatibilité {#version}

Pendant la série 0.x, une version mineure peut modifier API, ABI ou bits des résultats. La
version 0.11.0 ne change aucun résultat de la 0.10.0 ; elle demande CySokl 0.3 et ajoute les
fonctions élémentaires sur des tableaux et des variantes rapides des rotations. La version 0.11.1
ne change aucun résultat non plus ; elle demande CySokl 0.3.1 et, pour le traçage optionnel,
CyInsightLib 0.1.1. La version 0.12.0 ne change aucun résultat de la 0.11 ; elle ajoute `Vec3A`,
`Vec3Wide` et `Mat3Wide`, des vecteurs qui calculent dans les registres SIMD. La version 0.12.1
ne change ni résultat ni interface ; elle demande CySokl 0.4.0.
Consultez l’[historique des versions](https://github.com/MrMybal/CySkalyr/blob/main/VERSION.md)
avant une mise à jour, les [limites des plateformes](doc:troubleshooting#platforms) et les [licences](doc:licenses).
