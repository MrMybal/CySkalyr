---
id: tracing
title: Déboguer avec CyInsightLib
description: Capturer les durées de l’application et des lots avec un runtime partagé.
section: CySkalyr
order: 95
sourceRevision: 1
parent: quickstart
---

## Activer le traçage {#enable}

Le traçage est optionnel et désactivé par défaut. Une compilation normale ne requiert que
CySokl et ne recherche ni ne télécharge CyInsightLib. Pour compiler une bibliothèque instrumentée :

```sh
python scripts/build.py --trace --build-dir build/trace --install-prefix build/install-trace
```

Cette commande recherche un paquet partagé CyInsightLib 0.1.1 ou récupère la révision
`bc844721f2c1be0d037cc506be4f7d0d921329a4` depuis son dépôt. Pour compiler hors ligne, ajoutez
`--cyinsight-prefix <préfixe-installé> --no-trace-fetch`, ou
`--cyinsight-source <sources-de-la-révision-figée>`. `--cysokl-prefix` sélectionne un paquet
CySokl existant. Ajoutez `--shared` pour utiliser CySokl et CySkalyr en bibliothèques partagées.

| Option CMake | Défaut | Effet |
| --- | --- | --- |
| `CYSKALYR_TRACE` | `OFF` | Instrumente les entrées compilées des opérations par lots. |
| `CYSKALYR_TRACE_FETCH` | `ON` | Autorise la récupération des sources figées si le traçage est actif et qu’aucun runtime commun n’existe. |

L’ancienne option expérimentale `CYSKALYR_INSIGHT` reste un alias d’initialisation déprécié.
Utilisez `CYSKALYR_TRACE` dans les nouvelles configurations. La macro exportée
`CYSKALYR_TRACE_ENABLED` et la variable de paquet `CySkalyr_TRACE_ENABLED` décrivent le mode
de compilation de la bibliothèque ; modifier une macro du consommateur ne peut pas instrumenter
une bibliothèque déjà compilée.

## Partager le runtime de l’application {#runtime}

Chaque bibliothèque instrumentée, DLL et plugin doit utiliser le même runtime partagé
`CyInsightLib::CyInsightLib`. CySkalyr réutilise une cible fournie par le projet parent avant
de rechercher un paquet ou de récupérer les sources. Un runtime CyInsightLib statique est refusé.

Pour assembler les sources, fournissez le runtime commun avant d’ajouter CySokl et CySkalyr,
puis activez l’option de traçage de chaque bibliothèque. Avec des paquets installés, ajoutez
leurs préfixes et celui du runtime commun à `CMAKE_PREFIX_PATH` :

```cmake
find_package(CySkalyr 0.11 CONFIG REQUIRED)
find_package(CyInsightLib 0.1.1 CONFIG REQUIRED)
target_link_libraries(app PRIVATE CySkalyr::CySkalyr CyInsightLib::CyInsightLib)
```

Un paquet CySkalyr instrumenté recherche automatiquement le runtime commun si le parent
ne l’a pas fourni. Déployez sa DLL ou sa bibliothèque partagée avec l’application et les autres
bibliothèques partagées. Un runtime récupéré par CySkalyr est aussi installé lorsque
`CYSKALYR_INSTALL` est actif. Un runtime fourni par le parent reste sous sa responsabilité.
Conservez sa notice MIT dans la distribution.

## Démarrer une capture dans l’application {#session}

CySkalyr émet les événements ; votre application possède la session, le fichier et le rythme
de collecte. Incluez `<CyInsightLib/CyInsight.hpp>` dans l’application et démarrez une session
avant le travail :

```cpp
cyi::Session session;
cyi::Config config;
config.file = "application.cytrace";
config.background_thread = false;
std::string error;
const bool tracing = session.Start(config, error);
```

Utilisez `CYI_THREAD_NAME`, `CYI_FRAME_BEGIN` / `CYI_FRAME_END` et `CYI_SCOPE` dans l’application
pour situer les appels de bibliothèque dans des images et tâches explicites. En collecte manuelle,
appelez `session.Pump()` et `session.Read()` hors des portées mesurées. `Read()` renvoie les portées,
valeurs, images et compteurs de pertes en direct et peut allouer. Un `config.file` vide sélectionne
la collecte en direct sans fichier. `config.background_thread = true` active la collecte en arrière-plan.

Attendez la fin de chaque thread producteur et fermez chaque portée avant `session.Stop()` ou
le déchargement d’un module instrumenté. Dimensionnez `max_threads` pour tous les threads
producteurs sur la durée de la session et `events_per_thread` selon le volume entre deux collectes.
Contrôlez le message d’erreur et les compteurs de pertes. Les calculs restent utilisables sans
session active et après un échec de démarrage de la capture.

Le petit exemple exécutable est `examples/CyInsightCapture.cpp` ; compilez-le avec `--trace`,
puis lancez `cyskalyr_example_CyInsightCapture` depuis le répertoire de compilation (ajoutez
`.exe` sous Windows). Son premier argument optionnel est le chemin de sortie. Par défaut,
il utilise `cyskalyr-example.cytrace`.

## Lire les mesures {#events}

Les 26 entrées compilées des opérations par lots émettent des portées telles que
`CySkalyr/transformPoints/Mat3x4.AoS`, `CySkalyr/transformPoints/Mat3x4.SoA` et
`CySkalyr/cullSpheres/Records`. Les libellés distinguent opération, représentation et surcharge.
`CySkalyr/BatchElements` indique la taille de chaque appel en éléments ; pour
`boundsOfPointRanges`, il s’agit du nombre de plages. C’est une valeur échantillonnée et non un total.

Les calculs publics inline/constexpr restent sans instrumentation. La durée d’une portée comprend
la sélection et l’exécution du noyau. Instrumentez vos images et tâches pour relier ces appels
à l’application. Le traçage désactivé n’évalue pas ses arguments et n’impose aucun en-tête du SDK
dans CySkalyr. Le traçage ne change ni la sélection du noyau ni les résultats flottants ; il ajoute
le coût des mesures et des événements.

Ouvrez le fichier `.cytrace` terminé avec une version de CyInsights qui accepte ce format via
CLI/MCP, ou lisez-le avec `CyInsightLib::Trace`. L’import CLI/MCP dépend aussi de la version
du lecteur ; une lecture réussie par le SDK ne prouve pas qu’un ancien lecteur accepte le fichier.

## Exercer une intégration {#example}

`examples/insight/` fournit une application complète avec trois producteurs persistants, douze
images, des compteurs en direct, journaux, métadonnées et relecture stricte du fichier. Lancez :

```sh
python scripts/test_insight.py --cysokl-prefix <préfixe-statique> --cysokl-shared-prefix <préfixe-partagé>
```

Le script compare les empreintes des calculs en statique OFF, statique ON et partagé ON.
Les scénarios couvrent aussi la collecte manuelle ou en arrière-plan, le direct sans fichier,
l’absence de session et l’échec d’ouverture d’un fichier. Utilisez `--cyinsight-source` avec
des sources figées hors ligne et `--quick` pour les seuls scénarios de capture. Consultez le
[contrat d’intégration amont](https://github.com/MrMybal/CyInsightLib/blob/main/docs/Integration.md)
pour les règles de possession du SDK et de durée de vie dans le processus.
