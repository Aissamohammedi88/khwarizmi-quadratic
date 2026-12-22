<div align="center">

# Khwarizmi Quadratic

### Résoudre une équation du second degré, étape par étape

**Fortran 2018 · Complétion du carré · Vérification numérique**

<br>

## `x² + 10x = 39`

### `(x + 5)² = 64`

## `x = 3` ou `x = -13`

</div>

---

Cette démonstration présente la résolution de l’équation `x² + 10x = 39` selon deux approches : la méthode d’Al-Khwarizmi par complétion du carré, puis une méthode numérique annoncée comme stable, avec vérification des racines par leur résidu relatif.

## Exemple présenté

Les coefficients fournis au programme représentent :

```text
1x² + 10x + 0 = 0x² + 0x + 39
```

Après réorganisation :

```text
x² + 10x - 39 = 0
```

Complétion du carré :

```text
x² + 10x = 39
(x + 5)² = 39 + 25
(x + 5)² = 64
x + 5 = ±8
x = 3 ou x = -13
```

Le journal complet fourni pour cet exemple est dans [`examples/demo.txt`](examples/demo.txt).

## Compilation et exécution

Le code source `khwarizmi.f90` n’était pas inclus dans les éléments fournis pour cette publication. Une fois ajouté à la racine du dépôt, l’exemple pourra être compilé et lancé ainsi :

```bash
gfortran -std=f2018 -O2 -o khwarizmi khwarizmi.f90
./khwarizmi 1 10 0 0 0 39
```

## Portée

Ce dépôt documente **un exemple de sortie** et sa démonstration mathématique. Il ne contient pas encore le programme Fortran, et cet exemple seul ne constitue pas une validation de toutes les entrées ni une preuve de stabilité numérique pour tous les cas limites. Le code et des tests pourront être ajoutés au fur et à mesure du développement.
