# Validation de l’intégration CyInsightLib

Travail isolé sur `codex/cyinsightlib-integration`. CySkalyr reste en 0.10.0. Le SDK utilisé
est CyInsightLib 0.1.0, révision `fc67532b4e4d4a848820e537b594ccb003ef3895`, conformément au
[guide amont](https://github.com/MrMybal/CyInsightLib/blob/main/docs/Integration.md).
Le [guide utilisateur FR](../.CyDocBuild/manual/fr/tracing.md) décrit l’activation et le déploiement.

## Comportement livré

- `CYSKALYR_TRACE=OFF` par défaut : aucune recherche ni récupération du SDK, aucun argument
  d’instrumentation évalué. `CYSKALYR_INSIGHT` reste un alias d’initialisation déprécié.
- ON : portées aux 26 entrées compilées des opérations par lots, libellés des surcharges
  et valeur `CySkalyr/BatchElements`. Les calculs inline/constexpr restent sans instrumentation.
- Un seul runtime partagé pour les modules. Résolution : cible du parent, paquet installé,
  puis sources figées si `CYSKALYR_TRACE_FETCH` l’autorise. Le runtime statique est refusé.
- L’application crée la session et choisit le fichier. CySkalyr ne démarre aucune session.
  Les exports installés recherchent le runtime commun uniquement pour un paquet instrumenté.
- `scripts/build.py --trace` et `examples/CyInsightCapture.cpp` permettent une première capture.

## Matrice Windows x64, MSVC 19.40, Release

| Application et CySkalyr | Tests CTest | Empreinte du calcul |
| --- | ---: | --- |
| Statique, trace OFF | 22 | `85c70d7f4cd2a0fa` |
| Statique, trace ON | 31 | `85c70d7f4cd2a0fa` |
| Partagé, trace ON | 31 | `85c70d7f4cd2a0fa` |

Les suites ON comprennent les cinq scénarios de l’application et leurs équivalents dans la
bibliothèque : collecte manuelle, collecte en arrière-plan, direct sans fichier, aucune session
et échec de démarrage. Chaque scénario vérifie aussi les calculs. Le mode OFF n’importe pas
la DLL CyInsightLib. Les dépendances d’en-têtes Ninja sont présentes dans les trois configurations.

Trois producteurs persistants exécutent transformations de points, conversions mondiales f64
vers coordonnées relatives f32 et calculs de bornes sur 257 points, pendant douze images.
La capture ON contient 319 événements, dont 108 tailles de lots, avec zéro perte. La relecture
stricte vérifie portées, parentage, noms de threads, images complètes, compteurs, journaux,
métadonnées et empreinte. Les résultats restent identiques avec et sans collecte active.

Le build racine instrumenté passe également ses 26 tests ; le build racine OFF est testé
séparément sans SDK. Des applications externes consomment les paquets installés ON/OFF.
Les contrôles CMake confirment qu’un chemin SDK inexistant n’empêche pas OFF et que ON sans
runtime échoue explicitement lorsque les téléchargements sont interdits.

Les paquets CySokl 0.2.0 utilisés ont été copiés avec vérification SHA-256 dans des préfixes
stables sous `build/trace-baseline/`. Le dépôt voisin CySokl n’a pas été modifié. La matrice ne
prétend pas valider son intégration de traçage en cours de développement en parallèle.

## Constats conservés du prototype

Le CLI/MCP de CyInsights 0.2.2-alpha.9 rejetait `.cytrace` dans `open_trace` alors que son
importeur acceptait ce format. Ce résultat concernait cette version du lecteur ; il ne décrit
pas une future version mise à jour. Le test reproductible reste `scripts/test_insight_viewer.py`,
exclusivement via CLI, sans automatisation d’interface. Une lecture SDK réussie n’est pas une
preuve d’import CLI/MCP réussi.

Avec MSVC français et Ninja, le helper d’encodage `/showIncludes` appliqué dans la fonction
du fournisseur SDK ne corrigeait pas le projet appelant. Le helper local `cmake/MsvcNinja.cmake`
est donc chargé dans les racines CMake. Sans lui, Ninja pouvait enregistrer zéro dépendance
d’en-tête et manquer une recompilation.

## Reproduction et limites

La procédure est dans [examples/insight/README.md](../examples/insight/README.md).
Les résultats de cette implémentation restent dans `build/trace-impl/matrix/results.json` ;
les captures, paquets et journaux sont ignorés par Git. Le manuel FR/EN est généré par CyDoc 0.2.0.

Cette validation ne couvre pas Linux, Android, les sanitizers, le déchargement à chaud de
plugins ni le stress prolongé. Le traçage ajoute un coût de mesure ; aucune garantie de temps
réel ou d’absence d’allocations n’est donnée pour la session et la lecture des captures.
