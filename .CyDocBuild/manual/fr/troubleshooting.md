---
id: troubleshooting
title: Dépannage et limites
description: Résoudre les problèmes de compilation, précision, assertions et plateformes.
section: CySkalyr
order: 100
sourceRevision: 1
parent: overview
---

## Échec de compilation ou de liaison {#build}

| Symptôme | Vérification et correction |
| --- | --- |
| Paquet CySokl introuvable | Indiquez `--cysokl-prefix` ou ajoutez les deux préfixes à `CMAKE_PREFIX_PATH`. |
| Runtimes MSVC incompatibles | Faites correspondre Debug/Release ; le script construit les variantes manquantes dans `build/deps/`. |
| Configuration partagée refusée | Compilez aussi CySokl en partagé ; gardez une seule variante par processus. |
| Appel `sin` ou `sqrt` ambigu | Qualifiez l’appel avec `cyskalyr::`. |
| C4324 traité comme erreur | Réordonnez les membres alignés, ou désactivez cet avertissement sur votre cible après examen. |
| Paquets Android introuvables | Précisez `CySkalyr_DIR` et `CySokl_DIR` dans leurs répertoires installés `lib/cmake/`. |

## Valeurs incorrectes ou instables {#values}

Un vecteur nul nécessite `normalizeOr` ; la création d’un quaternion par axe exige un axe
normalisé. Une `Aabb` vide n’a pas de centre utile. Un mélange radians/degrés ou l’inversion
des arguments de `at(row, column)` peut compiler tout en produisant un résultat erroné.

Une valeur venue de l’extérieur (message réseau, fichier, réglage) peut être NaN ou infinie, et
`std::clamp` laisse passer NaN. `clampFinite(value, low, high, fallback)` rend toujours un résultat
fini : `fallback` pour NaN, la borne la plus proche pour un infini.

Si des relectures divergent, examinez les options flottantes de chaque module et évitez de
mélanger Exact, Fused et `fast::`. En cas de tremblements loin de l’origine, conservez les
positions mondiales en f64 et soustrayez l’origine avant la conversion f32. Consultez le
[déterminisme](doc:determinism) et les [grands mondes](doc:large-worlds).

## Limites des plateformes et fonctions {#platforms}

La validation existante du projet couvre Windows x64 (MSVC, clang-cl), Linux x64 (GCC, Clang)
et un appareil Android ARM64. macOS n’a pas été compilé ; Windows ARM64 a seulement subi des
vérifications syntaxiques. Ce sont des limites de validation, pas une promesse pour tout
appareil ou toute chaîne d’outils.

Il n’existe pas de noyaux 32 bits ou SVE, de skinning ou d’opérations sur quaternions par lots.
Les balayages déplacent sans tourner. Le calcul rapide abandonne le contrat des résultats
exacts. Les performances varient avec CPU, compilateur, charge et disposition mémoire.

Signalez un problème reproductible dans le [suivi des problèmes](https://github.com/MrMybal/CySkalyr/issues)
avec versions, compilateur, options et cas d’entrée minimal. Consultez l’[historique](https://github.com/MrMybal/CySkalyr/blob/main/VERSION.md)
pour les changements de compatibilité.
