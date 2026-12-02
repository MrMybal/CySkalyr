# Essai dâ€™intÃ©gration de CyInsightLib dans CySkalyr

Travail isolÃ© sur `codex/cyinsightlib-integration`. CySkalyr reste en 0.10.0. La bibliothÃ¨que
instrumentÃ©e est CyInsightLib 0.1.0, rÃ©vision `fc67532b4e4d4a848820e537b594ccb003ef3895`,
figÃ©e par le [guide amont](https://github.com/MrMybal/CyInsightLib/blob/main/docs/Integration.md).
Les rÃ©sultats ci-dessous concernent Windows x64, MSVC 19.40 en Release ; les tests autonomes
amont ont aussi Ã©tÃ© exÃ©cutÃ©s avec Clang 19.1.5. Linux, Android, les sanitizers, le dÃ©chargement
de plugins Ã  chaud et le stress prolongÃ© ne sont pas validÃ©s par cet essai.

## ImplÃ©mentation testÃ©e

`CYSKALYR_INSIGHT=OFF` est le mode normal. ON instrumente les 26 fonctions compilÃ©es dâ€™entrÃ©e
aux noyaux par lots ; les en-tÃªtes publics et les fonctions constexpr ne sont pas instrumentÃ©s.
Lâ€™application fournit un runtime partagÃ© unique et possÃ¨de la session. CySkalyr nâ€™ouvre aucun
fichier et ne tÃ©lÃ©charge aucune dÃ©pendance. Lâ€™application dâ€™essai indÃ©pendante peut rÃ©cupÃ©rer
la rÃ©vision GitHub figÃ©e via FetchContent. Les exports CMake retrouvent la dÃ©pendance uniquement
pour une bibliothÃ¨que construite avec instrumentation.

Trois producteurs persistants exÃ©cutent transformations de points, conversions mondiales f64
vers coordonnÃ©es relatives f32 et calculs de bornes sur 257 points, pendant douze images.
Le cas couvre les blocs SIMD et leur reste. Les rÃ©sultats sont comparÃ©s aux valeurs attendues ;
les captures sont relues avec le lecteur strict CyInsightLib.

## RÃ©sultats

| Configuration | Tests CTest | Empreinte du calcul |
| --- | ---: | --- |
| Statique, trace OFF | 20 | `85c70d7f4cd2a0fa` |
| Statique, trace ON | 24 | `85c70d7f4cd2a0fa` |
| PartagÃ©, trace ON | 24 | `85c70d7f4cd2a0fa` |

Ces 68 tests comprennent les rÃ©gressions existantes et les scÃ©narios dâ€™intÃ©gration : capture
manuelle, collecte en arriÃ¨re-plan, direct sans fichier, aucune session et ouverture de fichier
volontairement impossible. Les trois tests autonomes amont, dont le consommateur installÃ©,
passent aussi. Les consommateurs des paquets CySkalyr installÃ©s ON et OFF ont Ã©tÃ© compilÃ©s
et exÃ©cutÃ©s. OFF fonctionne sans prÃ©fixe CyInsightLib et son exÃ©cutable nâ€™importe pas le runtime.
Les captures ON contiennent les Ã©vÃ©nements de la bibliothÃ¨que et de lâ€™application dans une
mÃªme session ; leurs compteurs de perte et de dÃ©bordement valent zÃ©ro.

Le lecteur de production de CyInsights, provenant de la rÃ©vision
`e2de0aed2a099f3219ac816e87ec2f32b49240a9`, a Ã©galement importÃ© la capture de cet essai :
211 Ã©vÃ©nements, 144 portÃ©es CPU, 12 images, 3 pistes de threads, 2 sÃ©ries de compteurs et
3 entrÃ©es de journal. Le compteur de lots vaut 36 et la valeur UInt64 de lâ€™empreinte reste exacte.
Le test natif dâ€™import de ce dÃ©pÃ´t passe. Cela valide le lecteur, pas lâ€™ouverture par CLI/MCP.

## ProblÃ¨me 1 : ouverture `.cytrace` refusÃ©e par CLI/MCP

Reproduit avec le CLI installÃ© de CyInsights 0.2.2-alpha.9, sur une copie de test portable.
Une instance est dÃ©marrÃ©e depuis la ligne de commande avec `--ai-enable`, `--no-update-check`
et `--test-exit-file`. Les commandes `invoke get_state` et `invoke get_capabilities` fonctionnent,
mais `invoke open_trace` sur la capture existante renvoie :

```text
InvalidParameters: expected an existing absolute .utrace/.cycapture path
```

La restriction existe aussi dans les sources actuelles :
[App/AiViews.cpp](https://github.com/MrMybal/CyInsights/blob/e2de0aed2a099f3219ac816e87ec2f32b49240a9/App/AiViews.cpp#L95).
Le lecteur et les boÃ®tes dâ€™ouverture acceptent `.cytrace`, mais ce validateur ne lâ€™autorise pas.
Le contrat `open_trace` dans `AI/app/operations.json` cite encore les deux anciens formats.

Correction proposÃ©e : autoriser `.cytrace` dans ce validateur en conservant les contrÃ´les de
chemin absolu et de fichier existant ; actualiser le contrat et ajouter un essai dâ€™ouverture
par CLI/MCP. Le patch prÃ©parÃ© localement est `build/insight/cyinsights-open-cytrace.patch`.
Il passe `git apply --check` sur la rÃ©vision ci-dessus. Il nâ€™a pas Ã©tÃ© appliquÃ© Ã  CyInsights,
ni compilÃ© dans son application ; il ne constitue donc pas une correction validÃ©e de ce produit.

Le mode autonome `CyInsightsCli --trace` accepte actuellement les CSV seulement, par conception
explicite dans `Tools/InsightsCli.cpp`. Il refuse Ã©galement `.cytrace`. Ajouter sa lecture native
serait une extension distincte du correctif de `open_trace` ; changer uniquement son extension
en `.csv` ne produit pas une entrÃ©e valide.

## ProblÃ¨me 2 : dÃ©pendances dâ€™en-tÃªtes perdues avec MSVC franÃ§ais et Ninja

En suivant la recette FetchContent dans une fonction, le helper amont
`cmake/MsvcNinja.cmake` corrige son propre rÃ©pertoire, sans corriger le rÃ©pertoire appelant.
CMake conserve ici un prÃ©fixe `/showIncludes` mal dÃ©codÃ©. Avant correction,
`ninja -t deps CMakeFiles/cyskalyr_insight.dir/main.cpp.obj` indique `#deps 0` : un changement
dâ€™en-tÃªte risque de ne pas recompiler lâ€™application. Les lignes dâ€™inclusion envahissent aussi
la sortie du compilateur.

Le CMake de lâ€™expÃ©rience rÃ©applique ce helper dans le rÃ©pertoire racine aprÃ¨s la rÃ©cupÃ©ration.
AprÃ¨s une reconstruction des anciens objets : 66 dÃ©pendances enregistrÃ©es en OFF et 68 en ON.
Lâ€™essai automatique vÃ©rifie dÃ©sormais que cette liste nâ€™est pas vide. Pour le guide amont,
prÃ©voir un correctif explicite au niveau appelant sur les configurations MSVC/Ninja concernÃ©es.

## Correction locale : consommateur MSVC avec `/WX`

Le test de consommateur installÃ© utilisait un `if` normal sur deux boolÃ©ens constants de
configuration statique/partagÃ©e. MSVC Ã©met C4127, traitÃ© comme erreur par `/WX`. Le passage Ã 
`if constexpr` dans `tests/consumer/main.cpp` corrige ce test sans modifier les calculs publics.
Les paquets installÃ©s ON et OFF passent aprÃ¨s ce changement.

## CoÃ»t et portÃ©e des mesures

Le benchmark amont partagÃ©, avec Clang 19.1.5 sur cette machine, mesure environ 60 ns
supplÃ©mentaires par portÃ©e active en collecte directe, contre environ 3,5 ns sans session.
Les macros dÃ©sactivÃ©es ont le mÃªme coÃ»t que la rÃ©fÃ©rence de ce benchmark. Ces valeurs sont
indicatives et ne mesurent pas lâ€™application entiÃ¨re. Lâ€™instrumentation doit rester optionnelle,
aux frontiÃ¨res des lots ; instrumenter chaque opÃ©ration scalaire fausserait ses mesures.

Les sessions, tampons, captures, chemins de compilation et donnÃ©es de diagnostic sont conservÃ©s
sous `build/insight/`, hors du suivi Git. La procÃ©dure reproductible est dans
[examples/insight/README.md](../examples/insight/README.md). Les rÃ©sultats dÃ©taillÃ©s de la matrice
sont dans `build/insight/results.json`.
