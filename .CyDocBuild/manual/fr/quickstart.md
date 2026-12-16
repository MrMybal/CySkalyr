---
id: quickstart
title: Compiler et intégrer
description: Compiler CySkalyr et lier un projet CMake consommateur.
section: CySkalyr
order: 10
sourceRevision: 2
parent: overview
---

## Prérequis {#requirements}

Utilisez un compilateur C++20 et CMake 3.24+. Les scripts requièrent Python 3.10+ et emploient
Ninja lorsqu’il est disponible. Installez CySokl 0.4.0+ ou placez son dépôt à côté de CySkalyr.
Sous Windows, les scripts chargent au besoin l’environnement développeur de Visual Studio 2022.

## Compiler les sources {#build}

```sh
git clone https://github.com/MrMybal/CySokl.git
git clone https://github.com/MrMybal/CySkalyr.git
cd CySkalyr
python scripts/build.py --install-prefix build/install
```

Le script trouve une installation compatible dans le dépôt voisin CySokl, ou construit la
variante nécessaire dans `build/deps/` de CySkalyr. Il compile en Release, lance les tests et
installe la bibliothèque. Pour utiliser un paquet CySokl déjà installé, ajoutez
`--cysokl-prefix` suivi du répertoire de son préfixe.

Pour les bibliothèques partagées, utilisez `--shared --install-prefix build/install-shared`.
Les deux bibliothèques doivent alors être partagées. Pour Android ARM64, utilisez
`python scripts/build_android.py` avec un NDK installé ; `--run-tests` nécessite un appareil
connecté. Cette commande ne lance pas des tests de bureau.

Pour mesurer l’application et ses opérations par lots, activez l’intégration optionnelle
de [traçage CyInsightLib](doc:tracing).

## Lier votre application {#cmake}

Ajoutez les deux préfixes installés au `CMAKE_PREFIX_PATH` de votre application :

```cmake
find_package(CySkalyr 0.11 CONFIG REQUIRED)
target_link_libraries(app PRIVATE CySkalyr::CySkalyr)
```

La cible propage C++20, les inclusions, CySokl et l’option de contraction flottante. Déployez
les bibliothèques partagées avec votre application selon la plateforme. Conservez une seule
copie de chaque bibliothèque par processus, sans mélanger variantes statiques et partagées.

## Premier calcul {#first-calculation}

```cpp
#include <cyskalyr/CySkalyr.h>

int main() {
    using namespace cyskalyr;
    static_assert(cross(Vec3::forward(), Vec3::right()) == Vec3::up());
    const Quat yaw = toQuat(Rotator::fromDegrees(0.0f, 90.0f, 0.0f));
    const Vec3 direction = rotate(yaw, Vec3::forward());
    return nearlyEqual(direction, Vec3::right(), 1.0e-6f, 0.0f) ? 0 : 1;
}
```

Ce programme renvoie zéro lorsqu’un lacet positif tourne l’avant vers la droite. Poursuivez
avec les [conventions](doc:conventions) et la [composition](doc:transforms#composition).
