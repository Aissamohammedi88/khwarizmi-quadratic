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

Cette démonstration présente la résolution de l’équation `x² + 10x = 39` selon la méthode d’Al-Khwarizmi par complétion du carré, puis une variante Q24.40 à arithmétique entière, sans FPU. Le module et son test autonome sont maintenant inclus.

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

Le journal Q24.40 est dans [`examples/demo-q2440.txt`](examples/demo-q2440.txt), et la sortie initiale en double précision dans [`examples/demo.txt`](examples/demo.txt).

## Module et test

[`natan_kfs_q24_40_v3.f90`](natan_kfs_q24_40_v3.f90) fournit le type Q24.40, les opérations de base, une racine carrée entière, le solveur spécialisé pour `x² + p·x = q` et une vérification du résidu. [`test_natan_kfs_v3.f90`](test_natan_kfs_v3.f90) vérifie l’exemple `(p,q)=(10,39)`, un argument négatif à la racine carrée et le signalement d’un dépassement dans `from_int`.

Compilez et exécutez le test avec gfortran :

```bash
gfortran -std=f2018 -Wall -Wextra -fcheck=all -O0 \
  -o test_natan_kfs_v3 natan_kfs_q24_40_v3.f90 test_natan_kfs_v3.f90
./test_natan_kfs_v3
```

Le journal de démonstration du programme CLI mentionne `khwarizmi_q2440.f90`, mais ce fichier CLI n’est pas encore inclus; le module et le test ci-dessus sont les sources Fortran présents dans ce dépôt.

## Portée

Les tests inclus couvrent quelques cas ciblés, pas toutes les limites de l’arithmétique Q24.40. Des tests supplémentaires sont nécessaires pour les valeurs fractionnaires, les discriminants négatifs ou non carrés, et les limites de débordement des opérations avant de conclure à une exactitude générale.
