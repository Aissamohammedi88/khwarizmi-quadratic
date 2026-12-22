<div align="center">

# Khwarizmi Quadratic

### Résoudre une équation du second degré, étape par étape

**Fortran 2018 · Complétion du carré · Arithmétique fixe Q24.40**

<br>

## `x² + 10x = 39`

### `(x + 5)² = 64`

## `x = 3` ou `x = -13`

</div>

---

Cette démonstration présente la résolution de l’équation `x² + 10x = 39` selon la méthode d’Al-Khwarizmi par complétion du carré, puis une variante annoncée par le projet comme Q24.40, sans FPU, avec un discriminant exact et des résidus exacts pour cet exemple.

## Exemple Q24.40

Les coefficients fournis au programme représentent :

```text
1x² + 10x + 0 = 0x² + 0x + 39
```

Après réorganisation :

```text
x² + 10x - 39 = 0
```

Discriminant :

```text
Δ = B² - 4AC
Δ = 10² - 4 × 1 × (-39)
Δ = 256
√Δ = 8

x₁ = (-10 - 8) / 2 = -13
x₂ = (-10 + 8) / 2 = 3
```

Le journal complet fourni pour la sortie Q24.40 est dans [`examples/demo-q2440.txt`](examples/demo-q2440.txt). Le journal initial en double précision est conservé dans [`examples/demo.txt`](examples/demo.txt).

## Compilation et exécution

Le code source n’était pas inclus dans les éléments fournis avec cette mise à jour. Une fois `khwarizmi_q2440.f90` ajouté à la racine du dépôt, l’exemple annoncé pourra être compilé et lancé ainsi :

```bash
gfortran -std=f2018 -O2 -o khwarizmi_q khwarizmi_q2440.f90
./khwarizmi_q 1 10 0 0 0 39
```

## Portée

Ce dépôt documente actuellement des **sorties fournies**, pas une validation indépendante de tous les cas Q24.40. Il faut encore ajouter les sources, des tests de débordement, des cas fractionnaires, des discriminants négatifs ou non carrés, et des résultats sur plusieurs compilateurs avant de présenter la stabilité comme une propriété générale.
