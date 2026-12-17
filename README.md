# Green Computing : matmul, Gauss et Cholesky sur matrices brutes, zfp et SZ3

Squelette C du projet (mesure d'énergie avec PowerJoular). Trois noyaux en double précision, une couche de compression commune (aucune, zfp, SZ3), un lecteur de blocs SDRBench, des tests de justesse et des scripts de campagne.

## Arborescence

```
src/matrix.[ch]     matrices, lecture SDRBench, construction SPD, normes
src/algos.[ch]      matmul naïf O(n³), Gauss pivot partiel, Cholesky
src/compress.[ch]   couche none / zfp / SZ3 (bloc entier ou tuiles)
src/bench.c         programme de mesure gc_bench (une ligne CSV par run)
tests/test_correctness.c   tests n = 64, 128, 256, 512
scripts/smoke_test.sh      vérifie chaque algo x compresseur compilé
scripts/measure.sh         un run sous PowerJoular
scripts/campaign.sh        campagne complète (10 runs, runs de base)
scripts/summarize.py       énergie par répétition, moyenne et écart-type
```

## Compilation

```bash
make            # détecte /usr/include/zfp.h et /usr/local/include/SZ3c/sz3c.h
make test       # tests de justesse + smoke test
```

La fin de `make` affiche `zfp=1 sz3=1` si les deux compresseurs sont liés. Autres cas :

```bash
make ZFP=0 SZ3=0                       # sans compresseur
make SZ3_PREFIX=/opt/sz3 ZFP_PREFIX=/usr   # installations ailleurs
```

Un changement d'option recompile tout automatiquement. Si `libSZ3c.so` n'est pas trouvée à l'exécution, lancer `sudo ldconfig` (le Makefile ajoute aussi un rpath vers `$(SZ3_PREFIX)/lib`).

Options de compilation : `-O2` sans `-march=native`, pour garder le même binaire d'un run à l'autre. Si vous changez les options, refaites toute la campagne.

## Exécution

```bash
./bin/gc_bench -a gauss -n 256 -c zfp -e 1e-4 -r 10
./bin/gc_bench -a cholesky -n 512 -c sz3 -T 5          # répète au moins 5 s
./bin/gc_bench -a matmul -n 256 -c zfp --strategy tiles --tile 64 --check
./bin/gc_bench -a gauss -n 512 -i CLDHGH_1_1800_3600.f32 --dims 3600,1800 --offset 1000,500
```

| Option | Rôle |
|---|---|
| `-a matmul\|gauss\|cholesky` | algorithme |
| `-n N` | taille du bloc |
| `-c none\|zfp\|sz3` | compresseur |
| `-e E` | borne d'erreur relative à l'étendue des valeurs (défaut 1e-4) |
| `--zfp-rate R` | zfp en taux fixe (R bits par valeur) au lieu de la précision fixe |
| `--strategy full\|tiles`, `--tile T` | voir « Stratégies » |
| `-i F --dims NX,NY[,NZ] --offset X,Y[,Z]` | bloc SDRBench (NX = dimension la plus rapide) ; sans `-i`, champ synthétique |
| `-r R` | répétitions (0 = run de base, préparation seule) |
| `-T S` | répète au moins S secondes |
| `--delay S` | attend S s avant de démarrer (PowerJoular a le temps de s'attacher) |
| `--shift S` | Gauss : résout (A + S·I) au lieu du bloc brut |
| `--check` | matmul : compare au produit brut (coûte un produit de plus, hors boucle) |
| `--csv F --header` | ajoute la ligne de résultat à F |

Colonnes de sortie : temps de préparation, de boucle, par répétition, de compression, de décompression et de calcul ; taux de compression ; erreur max et PSNR de la matrice décompressée ; résidu relatif ; ‖x − 1‖∞ ; erreur relative du produit (`--check`) ; statut (`ok`, `singular`, `not_spd`, `comp_error`).

## Ce qu'un run fait

1. **Préparation (hors boucle)** : lecture du bloc n×n float32, normalisation par max|a|, construction de A, puis b = A·(1,…,1).
   - matmul : A = bloc, calcul C = A·A.
   - Gauss : A = bloc (+ `shift`·I si demandé).
   - Cholesky : A = BᵀB + n·I, avec B le bloc.
   A est ensuite stockée en float32 : c'est ce tableau qui est compressé.
2. **Boucle mesurée, répétée** : compression de A, décompression, conversion en double, calcul.
3. **Qualité (après la boucle)** : on compare la matrice décompressée à l'originale, puis la solution à x = 1.

Le second membre b vient toujours de la matrice **non compressée**. ‖x − 1‖ mesure donc ce que la compression coûte en précision. Le résidu, lui, est calculé sur la matrice réellement résolue : il vérifie le solveur.

## Stratégies de compression

- **full** (par défaut, les trois algos) : on compresse et décompresse le bloc entier à chaque répétition, puis on calcule sur la copie décompressée. Le coût mesuré inclut donc (dé)compression et calcul.
- **tiles** (matmul seulement) : la matrice est découpée en tuiles T×T compressées séparément, et C = A·A décompresse deux tuiles à la volée pour chaque produit de tuiles. La mémoire reste petite (A compressée + 2 tuiles), mais on fait 2·(n/T)³ décompressions. C'est la façon de « calculer sur des blocs compressés » avec l'API publique des deux compresseurs. Le calcul directement dans le domaine compressé de zfp n'est pas fait ici.

Mêmes réglages pour les deux compresseurs : borne absolue = `e` × (max − min) de la matrice compressée. zfp utilise `zfp_stream_set_accuracy`, SZ3 utilise `SZ_compress_args` en mode `ABS`. `--zfp-rate` donne le mode taux fixe de zfp, qui ne garantit pas de borne d'erreur.

## Mesure d'énergie avec PowerJoular

PowerJoular prend un échantillon par seconde : un run trop court ne donne rien. D'où les répétitions `-T`.

```bash
sudo ./scripts/measure.sh results/essai -a gauss -n 512 -c zfp -T 5
# results/essai : bench.csv, pj.csv (machine), pj-<PID>.csv (processus), meta.txt

sudo RUNS=10 MIN_TIME=5 ./scripts/campaign.sh results/synthetique
sudo INPUT=data/CLDHGH_1_1800_3600.f32 DIMS=3600,1800 OFFSET=1000,500 ./scripts/campaign.sh results/cesm
python3 scripts/summarize.py results/cesm    # runs.csv et summary.csv
```

Méthode : chaque mesure (`-r 1 -T 5`) est suivie d'un run de base (`-r 0`) qui fait la même préparation sans calcul. Énergie par répétition = (E_mesure − moyenne des E_base) / répétitions. Ainsi la construction de BᵀB (O(n³) pour Cholesky) et la lecture du fichier sortent du résultat.

Durée : la campagne par défaut fait 4 tailles × 3 algos × 3 méthodes × 10 runs × 2, soit 720 runs, environ 2 à 3 h. Pour un premier essai : `RUNS=3 SIZES="128 512"`.

Conseils pour des mesures stables : machine sur secteur, gouverneur `performance` (`sudo cpupower frequency-set -g performance`), aucune autre application ouverte. Gardez `meta.txt` et `cpuinfo.txt` pour le rapport.

## Données SDRBench

Les fichiers SDRBench sont des tableaux float32 bruts, little-endian, la dimension x variant le plus vite. Exemples (voir sdrbench.github.io) :
- CESM-ATM : champs 2D 1800 × 3600 → `--dims 3600,1800` ;
- Hurricane Isabel : 100 × 500 × 500 → `--dims 500,500,100 --offset X,Y,Z` ;
- Nyx : 512³ → `--dims 512,512,512`.

Notez dans le rapport le jeu, le champ, l'offset du bloc et la valeur `scale` (colonne de sortie, max|a| avant normalisation). Le lecteur signale un fichier dont la taille ne correspond pas aux dimensions, et refuse un bloc qui dépasse ou qui contient des NaN.

## Hypothèses et points à surveiller

1. **Gauss sur un bloc brut peut être presque singulier.** Les champs scientifiques sont lisses, donc souvent de rang numérique faible. Sur le champ synthétique, avec n = 512, ‖x − 1‖ vaut ~2e-11 sans compression, mais 2e-2 avec zfp et 0,3 avec SZ3 (e = 1e-4). C'est un vrai résultat à analyser, pas un bug. `--shift` permet une variante mieux conditionnée, à présenter à part. Le sujet demande le bloc brut, donc c'est le défaut.
2. **La compression casse la symétrie de A pour Cholesky.** Le code n'utilise que le triangle inférieur, et une borne d'erreur trop large peut rendre A non définie positive (statut `not_spd`). Cela aussi mérite d'être mesuré.
3. Les calculs se font en double, la compression sur des float32 (format des données SDRBench).
4. matmul calcule A·A avec le même bloc, pour n'avoir qu'une matrice à compresser.
5. La borne d'erreur est relative à l'étendue de **la matrice compressée** (A = BᵀB + nI pour Cholesky, pas le bloc d'origine).
6. PowerJoular attribue au processus une part de la puissance CPU proportionnelle à sa charge. C'est une estimation, pas une mesure directe ; RAPL ne mesure pas la mémoire sur toutes les machines.
7. Validé ici sur Ubuntu 24.04, gcc 13, zfp 1.0.1 et SZ3 3.4 compilés depuis leurs sources, PowerJoular simulé (pas de RAPL dans le conteneur). Non testé sur votre machine (gcc 15). Si votre `sz3c.h` est ancien (sans `free_buf`), le Makefile le détecte.
