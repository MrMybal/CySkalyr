---
id: licenses
title: Licenses
description: CySkalyr, CySokl and documentation reader terms.
section: CySkalyr
order: 110
revision: 2
parent: overview
---

## CySkalyr {#library}

CySkalyr is distributed under the MIT license. Copyright (c) 2026 MrMybal CyberAlien.
Keep the copyright and permission notice with copies or substantial portions of the software.
The software is provided without warranty. The complete terms are included as
[CySkalyr-MIT.txt](assets/notices/CySkalyr-MIT.txt).

## Components {#components}

| Library / source | License / text | Use / scope |
| --- | --- | --- |
| [CySokl 0.4.0+](https://github.com/MrMybal/CySokl) | [MIT notice](assets/notices/CySokl-MIT.txt) | Required first-party C++ foundation; installed separately, not vendored. |
| [CyInsightLib 0.1.1](https://github.com/MrMybal/CyInsightLib) | [MIT notice](assets/notices/CyInsightLib-MIT.txt) | Optional shared runtime for `CYSKALYR_TRACE=ON`; one runtime per application. |
| [CyDoc 0.2.0](https://github.com/MrMybal/CyDoc) | [MIT notice](assets/notices/CyDoc-MIT.txt) | This documentation reader and generation tools; not a CySkalyr runtime dependency. |

The C++ library has no other third-party library dependency. CyDoc's Markdown/highlighting and
bundling tools run at generation time. No optional media module is enabled in this manual and
Three.js is not part of this reader. The component table is an index; full license texts remain authoritative.
