---
id: licenses
title: Licences
description: Conditions de CySkalyr, CySokl et du lecteur de documentation.
section: CySkalyr
order: 110
sourceRevision: 1
parent: overview
---

## CySkalyr {#library}

CySkalyr est distribué sous licence MIT. Copyright (c) 2026 MrMybal CyberAlien.
Conservez les mentions de copyright et d’autorisation avec les copies ou parties substantielles
du logiciel. Celui-ci est fourni sans garantie. Les conditions complètes figurent dans
[CySkalyr-MIT.txt](assets/notices/CySkalyr-MIT.txt).

## Composants {#components}

| Bibliothèque / sources | Licence / texte | Utilisation / périmètre |
| --- | --- | --- |
| [CySokl 0.2+](https://github.com/MrMybal/CySokl) | [Notice MIT](assets/notices/CySokl-MIT.txt) | Fondation C++ requise du même écosystème ; installée séparément, non embarquée dans les sources. |
| [CyDoc 0.2.0](https://github.com/MrMybal/CyDoc) | [Notice MIT](assets/notices/CyDoc-MIT.txt) | Lecteur de ce manuel et outils de génération ; aucune dépendance d’exécution pour CySkalyr. |

La bibliothèque C++ n’a aucune autre dépendance de bibliothèque tierce. Les outils Markdown,
coloration et assemblage de CyDoc s’exécutent pendant la génération. Ce manuel n’active aucun
module multimédia optionnel et son lecteur ne contient pas Three.js. Le tableau est un index ;
les textes complets des licences font foi.
