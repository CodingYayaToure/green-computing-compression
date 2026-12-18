<div align="center">

# Green Computing : énergie du calcul sur matrices compressées

**Combien coûte, en joules, le fait de calculer sur des données scientifiques compressées avec zfp ou SZ3 ?**

Produit matriciel, Gauss et Cholesky en C, mesurés avec PowerJoular sur des blocs réels de SDRBench.

[![CI](https://github.com/CodingYayaToure/green-computing-compression/actions/workflows/ci.yml/badge.svg)](https://github.com/CodingYayaToure/green-computing-compression/actions/workflows/ci.yml)
![C](https://img.shields.io/badge/langage-C11-00599C?logo=c&logoColor=white)
![GCC](https://img.shields.io/badge/compilateur-gcc%2013%20%C3%A0%2015-A42E2B?logo=gnu&logoColor=white)
![zfp](https://img.shields.io/badge/zfp-1.0.1-1f6feb)
![SZ3](https://img.shields.io/badge/SZ3-3.4-ff5a1f)
![PowerJoular](https://img.shields.io/badge/PowerJoular-2.0.0-2ea44f)
![RAPL](https://img.shields.io/badge/%C3%A9nergie-RAPL%20Intel%20%7C%20AMD-0071C5?logo=intel&logoColor=white)
![Python](https://img.shields.io/badge/analyse-Python%203-3776AB?logo=python&logoColor=white)
![Make](https://img.shields.io/badge/automatisation-GNU%20Make-427819?logo=gnu&logoColor=white)
![Linux](https://img.shields.io/badge/plateforme-Ubuntu-E95420?logo=ubuntu&logoColor=white)
![SDRBench](https://img.shields.io/badge/donn%C3%A9es-SDRBench%20CESM--ATM-8957e5)
[![Licence MIT](https://img.shields.io/badge/licence-MIT-2ea44f)](LICENSE)
[![LinkedIn](https://img.shields.io/badge/LinkedIn-Yaya%20Toure-0A66C2?logo=linkedin&logoColor=white)](https://www.linkedin.com/in/yaya-toure-8251a4280/)

<img src="docs/animation.gif" alt="Animation du déroulé du projet : données, compression, décompression, calcul, mesure et résultats" width="100%">

<sub>Le déroulé complet en une minute et demie : du bloc SDRBench jusqu'aux joules mesurés.</sub>

</div>

---

## Sommaire

- [Le projet en bref](#le-projet-en-bref)
- [Résultats clés](#résultats-clés)
- [Démarrage rapide](#démarrage-rapide)
- [Utilisation de `gc_bench`](#utilisation-de-gc_bench)
- [Méthode de mesure](#méthode-de-mesure)
- [Figures](#figures)
- [Reproduire la campagne](#reproduire-la-campagne)
- [Arborescence](#arborescence)
- [Limites connues](#limites-connues)
- [Auteur et contact](#auteur-et-contact)

## Le projet en bref

Les simulations scientifiques produisent des volumes de données que l'on compresse avec perte (zfp, SZ3) pour les stocker et les transférer. Ce projet mesure ce que coûte cette compression **au moment du calcul** : énergie, temps et précision.

| | |
|---|---|
| **Algorithmes** | produit matriciel naïf O(n³), élimination de Gauss avec pivot partiel, factorisation de Cholesky |
| **Compresseurs** | aucun (référence), zfp (précision fixe), SZ3 (borne absolue), même borne d'erreur relative `e = 1e-4` |
| **Données** | blocs n × n extraits du champ CLDHGH de CESM-ATM (SDRBench), n = 64, 128, 256, 512 |
| **Mesure** | PowerJoular 2.0.0 sur compteurs RAPL, énergie attribuée au processus, 10 runs par configuration |
| **Campagne** | 720 runs, 0 échec, plus 480 runs complémentaires (bornes 1e-6 à 1e-2, Gauss régularisé), analyse en Python (pandas, matplotlib) |

```mermaid
flowchart LR
    A[Bloc SDRBench<br/>float32 n × n] --> B[Compression<br/>zfp ou SZ3]
    B --> C[Décompression]
    C --> D[Calcul en double<br/>matmul, Gauss, Cholesky]
    D --> E[PowerJoular + RAPL<br/>énergie du processus]
    D --> F[Précision<br/>PSNR, ‖x − 1‖∞]
```

## Résultats clés

Campagne complète, bloc CESM-ATM CLDHGH, **n = 512**, moyenne de 10 runs. Le surcoût est le rapport entre l'énergie compressée et l'énergie brute.

| Algorithme | Brut | zfp | SZ3 | Taux zfp / SZ3 | Erreur ‖x − 1‖∞ zfp / SZ3 |
|---|---:|---:|---:|---:|---:|
| Produit matriciel | 5,44 J | **× 1,00** | **× 1,05** | 2,7 / 5,0 | PSNR 105 dB / 85 dB |
| Gauss | 0,233 J | × 1,48 | × 1,28 | 2,7 / 5,0 | 37 / 150 |
| Cholesky | 0,167 J | × 1,60 | × 1,48 | 4,5 / 14,1 | 9e-4 / 1,6e-2 |

**À retenir**

- **La compression coûte O(n²), le calcul O(n³)** : le surcoût baisse quand n grandit. Pour le produit matriciel, il devient négligeable dès n = 256 (2 à 3 % du temps de boucle à n = 512).
- **La puissance du processus reste entre 3,5 et 7,6 W** : sur cette machine, l'énergie suit le temps de calcul.
- **Gauss sur un bloc brut compressé ne donne plus aucun chiffre exact.** Le bloc est mal conditionné (κ de 3e6 à 2e9), l'erreur de compression est amplifiée. Le résidu reste à 1e-16 : le solveur est stable, il résout simplement un autre système.
- **À borne égale, zfp privilégie la précision et SZ3 le taux.** Sur Cholesky, zfp est 6 à 18 fois plus précis, SZ3 compresse 1,5 à 3,8 fois mieux.
- **À PSNR égal, la même erreur.** En balayant la borne de 1e-6 à 1e-2, l'erreur de Cholesky de zfp et de SZ3 tombe sur une même courbe : à précision égale, SZ3 compresse 1,2 à 4,6 fois mieux.
- **L'erreur suit la borne, le coût aussi.** L'erreur croît à peu près comme `e` ; une borne serrée coûte plus cher (Cholesky, n = 512 : surcoût × 1,24 à × 1,27 à e = 1e-2, × 1,51 à × 1,72 à e = 1e-6). Le produit matriciel garde une erreur relative de `e/50` (zfp) à `e/10` (SZ3).
- **Gauss redevient utilisable sur une matrice bien conditionnée.** Sur A + n·I, l'erreur tombe à 1e-4 à 1e-2 pour un surcoût de × 1,25 à × 1,29 à n = 512.

## Démarrage rapide

**Prérequis** : Linux, gcc, GNU Make, cmake, zfp et SZ3. PowerJoular et un processeur avec RAPL (Intel ou AMD) pour les mesures d'énergie.

```bash
# 1. zfp (paquet Ubuntu)
sudo apt install build-essential cmake libzfp-dev

# 2. SZ3 depuis les sources
git clone --depth 1 --branch v3.4.0 https://github.com/szcompressor/SZ3.git
cmake -S SZ3 -B SZ3/build -DCMAKE_BUILD_TYPE=Release
cmake --build SZ3/build -j"$(nproc)" && sudo cmake --install SZ3/build && sudo ldconfig

# 3. Compilation et tests
git clone https://github.com/CodingYayaToure/green-computing-compression.git
cd green-computing-compression
make          # doit afficher zfp=1 sz3=1
make test     # tests de justesse n = 64 à 512 + smoke test
```

D'autres installations sont possibles :

```bash
make ZFP=0 SZ3=0                            # sans compresseur
make SZ3_PREFIX=/opt/sz3 ZFP_PREFIX=/usr    # installations ailleurs
```

Un changement d'option recompile tout automatiquement. La compilation se fait en `-O2` sans `-march=native`, pour garder le même binaire d'un run à l'autre.

## Utilisation de `gc_bench`

```bash
./bin/gc_bench -a gauss -n 256 -c zfp -e 1e-4 -r 10
./bin/gc_bench -a cholesky -n 512 -c sz3 -T 5          # répète au moins 5 s
./bin/gc_bench -a matmul -n 256 -c zfp --strategy tiles --tile 64 --check
./bin/gc_bench -a gauss -n 512 -i data/CLDHGH_1_1800_3600.f32 --dims 3600,1800 --offset 1000,500
```

<details>
<summary><b>Toutes les options</b></summary>

| Option | Rôle |
|---|---|
| `-a matmul\|gauss\|cholesky` | algorithme |
| `-n N` | taille du bloc |
| `-c none\|zfp\|sz3` | compresseur |
| `-e E` | borne d'erreur relative à l'étendue des valeurs (défaut 1e-4) |
| `--zfp-rate R` | zfp en taux fixe (R bits par valeur) au lieu de la précision fixe |
| `--strategy full\|tiles`, `--tile T` | compression du bloc entier ou par tuiles |
| `-i F --dims NX,NY[,NZ] --offset X,Y[,Z]` | bloc SDRBench (NX = dimension la plus rapide) ; sans `-i`, champ synthétique |
| `-r R` | répétitions (0 = run de base, préparation seule) |
| `-T S` | répète au moins S secondes |
| `--delay S` | attend S s avant de démarrer (PowerJoular a le temps de s'attacher) |
| `--shift S` | Gauss : résout (A + S·I) au lieu du bloc brut |
| `--check` | matmul : compare au produit brut (hors boucle) |
| `--csv F --header` | ajoute la ligne de résultat à F |

Colonnes de sortie : temps de préparation, de boucle, par répétition, de compression, de décompression et de calcul ; taux de compression ; erreur max et PSNR de la matrice décompressée ; résidu relatif ; ‖x − 1‖∞ ; erreur relative du produit (`--check`) ; statut (`ok`, `singular`, `not_spd`, `comp_error`).

</details>

## Méthode de mesure

**Ce qu'un run fait**

1. **Préparation, hors boucle** : lecture du bloc n × n float32, normalisation par max|a|, construction de A, puis b = A·(1, …, 1).
   - Produit matriciel : A = bloc, calcul de C = A·A.
   - Gauss : A = bloc (+ `shift`·I si demandé).
   - Cholesky : A = BᵀB + n·I, avec B le bloc, pour garantir une matrice symétrique définie positive.
2. **Boucle mesurée, répétée** : compression de A, décompression, conversion en double, calcul.
3. **Qualité, après la boucle** : comparaison de la matrice décompressée à l'originale, puis de la solution à x = 1.

Le second membre b vient toujours de la matrice **non compressée** : ‖x − 1‖ mesure donc ce que la compression coûte en précision, et le résidu vérifie le solveur.

**Stratégies de compression**

- `full` (par défaut) : on compresse et décompresse le bloc entier à chaque répétition, puis on calcule sur la copie décompressée.
- `tiles` (produit matriciel) : tuiles T × T compressées séparément, décompressées à la volée pour chaque produit de tuiles. La mémoire reste petite, au prix de 2·(n/T)³ décompressions.

Mêmes réglages pour les deux compresseurs : borne absolue = `e` × (max − min) de la matrice compressée. zfp utilise `zfp_stream_set_accuracy`, SZ3 utilise le mode `ABS`.

**Énergie**

PowerJoular prend un échantillon par seconde, d'où les répétitions `-T 5`. Chaque mesure est suivie d'un run de base (`-r 0`) qui fait la même préparation sans calcul. Énergie par répétition = (E<sub>mesure</sub> − moyenne des E<sub>base</sub>) / répétitions.

## Figures

<table>
  <tr>
    <td><img src="docs/figures/fig1_energie_vs_n.png" alt="Énergie par répétition en fonction de n"><br><sub><b>Fig. 1</b> Énergie par répétition</sub></td>
    <td><img src="docs/figures/fig4_surcout_vs_n.png" alt="Surcoût énergétique compressé sur brut"><br><sub><b>Fig. 4</b> Surcoût énergétique compressé / brut</sub></td>
  </tr>
  <tr>
    <td><img src="docs/figures/fig3_erreur_vs_n.png" alt="Erreur de la solution en fonction de n"><br><sub><b>Fig. 3</b> Précision de la solution</sub></td>
    <td><img src="docs/figures/fig5_ratio_vs_psnr.png" alt="Taux de compression en fonction du PSNR"><br><sub><b>Fig. 5</b> Taux de compression et PSNR</sub></td>
  </tr>
</table>

<details>
<summary><b>Autres figures</b></summary>

<img src="docs/figures/fig2_temps_vs_n.png" alt="Temps par répétition" width="100%">
<img src="docs/figures/fig6_repartition_temps.png" alt="Répartition du temps de boucle" width="100%">
<img src="docs/figures/fig7_puissance_moyenne.png" alt="Puissance moyenne du processus" width="100%">
<img src="docs/figures/fig8_distribution_runs.png" alt="Distribution des 10 runs par configuration" width="100%">
<img src="docs/figures/fig9_bornes_qualite.png" alt="Effet de la borne d'erreur sur le taux et la précision" width="100%">
<img src="docs/figures/fig10_bornes_cout.png" alt="Surcoût en temps selon la borne" width="100%">
<img src="docs/figures/fig11_gauss_regularise.png" alt="Gauss sur la matrice régularisée" width="100%">

</details>

## Reproduire la campagne

```bash
# Données : champ CLDHGH de CESM-ATM (SDRBench), placé dans data/
#   tableau float32 brut, little-endian, 1800 × 3600 → --dims 3600,1800

# Conditions conseillées : secteur branché, aucune autre application
sudo cpupower frequency-set -g performance

# Un run sous PowerJoular
sudo ./scripts/measure.sh results/essai -a gauss -n 512 -c zfp -T 5

# Campagne complète (720 runs, 2 à 3 h)
sudo INPUT=data/CLDHGH_1_1800_3600.f32 DIMS=3600,1800 OFFSET=1000,500 ./scripts/campaign.sh results/cesm

# Agrégation puis figures
python3 scripts/summarize.py results/cesm
python3 scripts/plot_figures.py results/cesm/summary.csv results/cesm/runs.csv docs/figures

# Campagne complémentaire (480 runs, environ 1 h 30) puis figures 9 à 11
sudo bash scripts/complements.sh
python3 scripts/plot_complements.py docs/donnees/summary.csv docs/donnees/complements docs/figures
```

Pour un premier essai rapide : `RUNS=3 SIZES="128 512"`. Les données agrégées de la campagne présentée ici sont dans [`docs/donnees/`](docs/donnees).

**Environnement de mesure** : portable HP 15s, Ubuntu, gcc 15, PowerJoular 2.0.0, zfp 1.0.1, SZ3 3.4, gouverneur `performance`. L'intégration continue compile et teste le code sur Ubuntu 24.04 avec gcc 13.

## Arborescence

```
src/
├── matrix.[ch]      matrices, lecture SDRBench, construction SPD, normes
├── algos.[ch]       produit matriciel naïf, Gauss pivot partiel, Cholesky
├── compress.[ch]    couche none / zfp / SZ3 (bloc entier ou tuiles)
└── bench.c          programme de mesure gc_bench (une ligne CSV par run)
tests/
└── test_correctness.c   tests n = 64, 128, 256, 512
scripts/
├── smoke_test.sh    vérifie chaque couple algorithme × compresseur
├── measure.sh       un run sous PowerJoular
├── campaign.sh      campagne complète (10 runs + runs de base)
├── complements.sh   bornes 1e-2 à 1e-6, erreur du produit, Gauss régularisé
├── summarize.py     énergie par répétition, moyenne et écart-type
├── plot_figures.py  figures 1 à 8 et tableau des chiffres clés
└── plot_complements.py  figures 9 à 11 (bornes, Gauss régularisé)
docs/
├── animation.gif    déroulé animé du projet
├── figures/         figures de la campagne CESM
└── donnees/         runs.csv, summary.csv, chiffres_cles.csv, complements/
```

## Limites connues

1. **Runs de base trop courts.** Les runs `-r 0` durent moins d'une milliseconde et PowerJoular n'enregistre rien : le coût fixe du processus n'est pas soustrait. Les rapports compressé / brut restent valables, les joules absolus sont sans doute surestimés. Correction prévue : mesurer deux durées de boucle (5 s et 10 s) et prendre la différence.
2. **Gauss sur bloc brut** : résultat attendu vu le conditionnement, pas un bogue. La variante `--shift n` (A + n·I) est mesurée dans la campagne complémentaire.
3. **Cholesky** : la compression peut casser la symétrie ou la définie positivité de A (statut `not_spd`). Le code n'utilise que le triangle inférieur.
4. **PowerJoular estime** la part du processus à partir de sa charge CPU ; RAPL ne mesure pas la mémoire sur toutes les machines.
5. **Erreur du produit** : mesurée à part avec `--check`, sans PowerJoular (le produit de référence fausserait l'énergie).
6. **Deux sessions de mesure** : la puissance diffère de 15 à 35 % entre la campagne principale et la campagne complémentaire. Les bornes sont comparées en temps, l'énergie seulement à l'intérieur d'une même campagne.

## Auteur et contact

**Yaya Toure**, Master 2 Calcul Haute Performance et Simulation (CHPS), Université de Perpignan Via Domitia.
Projet encadré par **Pr Matthieu Martel**.

Pour toute question ou collaboration, contactez-moi sur LinkedIn :

[![LinkedIn](https://img.shields.io/badge/LinkedIn-Yaya%20Toure-0A66C2?logo=linkedin&logoColor=white)](https://www.linkedin.com/in/yaya-toure-8251a4280/)

## Licence

Distribué sous licence MIT. Voir [LICENSE](LICENSE).

Les données SDRBench restent soumises aux conditions de leurs auteurs ; zfp (LLNL) et SZ3 (Argonne) sont utilisés comme bibliothèques externes.
