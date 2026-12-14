# Rapport exploratoire de découverte de biomarqueurs

Date de génération : 2026-12-07 21:11 UTC

## Objectif et données

Comparer les abondances protéiques de tissus mammaires tumoraux et normaux
appariés dans le dataset **PXD008408**.

- Patients : **8**
- Échantillons tissulaires : **16**
- Protéines analysées : **299**
- Source quantitative : data sheet 1.xlsx — Table S6
- Source clinique : data sheet 1.xlsx — Table S1

Les répétitions de mesure ne sont pas considérées comme des patients
indépendants. L'unité d'appariement est le patient.

## Préparation des données

Les sommes des colonnes de Table S6 sont égales, ce qui est compatible avec
la normalisation TAS décrite dans l'article. Aucune normalisation
supplémentaire n'a été appliquée.

Les trois runs I/II/III ont été résumés par leur médiane dans chaque bloc,
puis les trois blocs ont été résumés par leur médiane pour chaque échantillon.
Cette agrégation en deux étapes est un choix du projet ; sa reproduction
exacte dans l'article n'est pas établie.

Les abondances agrégées ont ensuite été transformées en log2, sans pseudocompte.

Correction de nom documentée :
- `BTUM_15C_2-I.1` → `BTUM_15C_2-II`

Cette correction a été vérifiée dans le notebook par proportionnalité
des intensités avec le fichier source correspondant au run II.
Les fichiers Excel sources n'ont pas été modifiés.

## Classement et analyse statistique

Le sélecteur classe les protéines selon la valeur absolue de la médiane des
différences appariées **BTUM − BTIS**, sur l'échelle log2.

Le validateur applique un test t apparié bilatéral, implémenté comme un
test t à un échantillon des différences contre zéro. Le test porte sur
la **moyenne** des différences, tandis que le classement descriptif utilise
leur **médiane**.

La correction Benjamini–Hochberg porte sur les **299 tests**,
sans filtrage préalable sur le classement. Le seuil retenu est
**p ajustée BH < 0.05**. Aucun seuil supplémentaire de taille d'effet
n'est appliqué.

Cette correction BH diffère de la correction FDR par permutations décrite
dans l'article. Le pipeline ne constitue pas une reproduction exacte
de l'analyse publiée.

## Résultats

- Protéines avec p brute < 0.05 : **74**
- Protéines avec p ajustée BH < 0.05 : **0**
- Plus petite p ajustée BH : **0.0734055**

Aucune protéine ne franchit le seuil de p ajustée BH < 0.05. Les résultats ne permettent donc pas de déclarer une protéine statistiquement significative selon ce protocole. Cela ne démontre pas l'absence de différences biologiques.

### Dix premières protéines selon la p ajustée

Ce tableau présente les résultats les mieux classés, même si aucun ne
franchit le seuil. Il ne constitue pas une liste de biomarqueurs validés.

| Uniprot ID | Différence log2 médiane | Différence log2 moyenne | p brute | p ajustée BH | Significative après BH |
| --- | --- | --- | --- | --- | --- |
| P07602 | 2.14804 | 1.97902 | 0.000319305 | 0.0734055 | Non |
| P61978 | 1.99372 | 1.96572 | 0.000540325 | 0.0734055 | Non |
| P22626 | 0.703545 | 0.821448 | 0.000972965 | 0.0734055 | Non |
| P23528 | 1.6994 | 1.96321 | 0.00101982 | 0.0734055 | Non |
| P05387 | 1.94344 | 1.82216 | 0.00140343 | 0.0734055 | Non |
| Q9P1F3 | 1.98946 | 2.00304 | 0.00163766 | 0.0734055 | Non |
| P16104 | 1.92788 | 1.71399 | 0.00186046 | 0.0734055 | Non |
| P14174 | 2.38842 | 2.12072 | 0.00254959 | 0.0734055 | Non |
| P60660 | 1.55315 | 1.46523 | 0.00273298 | 0.0734055 | Non |
| O60240 | -1.43583 | -1.12327 | 0.00290841 | 0.0734055 | Non |

Une différence log2 positive indique une abondance plus élevée dans le
tissu tumoral ; une différence négative indique une abondance plus faible.
Les p-values ne représentent pas la probabilité qu'une protéine soit
un biomarqueur diagnostique.

## Classification exploratoire des tissus

Une régression logistique régularisée (C = 1) utilise les 299 protéines.
À chacun des huit tours, la standardisation et le modèle sont ajustés sur sept
patients. Les deux tissus du patient restant servent au test. Les annotations
cliniques et le classement global des protéines ne servent pas à l'entraînement.

### Matrice de confusion

| Tissu réel | Prédit tumoral (BTUM) | Prédit normal (BTIS) |
|---|---:|---:|
| Tumoral (BTUM) | 7 | 1 |
| Normal (BTIS) | 1 | 7 |

**Sensibilité** : 7/8 tissus tumoraux reconnus (87.5 %).
**Spécificité** : 7/8 tissus normaux reconnus (87.5 %).

Cette évaluation interne concerne le type de tissu chez des patients déjà
atteints de cancer. Sa portée diagnostique reste à étudier sur une cohorte indépendante.

### Signature exploratoire de cinq protéines

La taille de cinq protéines a été fixée avant cette comparaison. Dans chaque tour,
les sept patients d’entraînement déterminent le classement selon la valeur absolue
de la différence médiane appariée BTUM − BTIS. Les cinq premières protéines servent
à ajuster la standardisation et la même régression logistique. Les deux tissus du
huitième patient sont ensuite classés.

| Modèle | Tissus tumoraux reconnus | Tissus normaux reconnus | Total correct |
|---|---:|---:|---:|
| 299 protéines | 7/8 | 7/8 | 14/16 |
| 5 protéines sélectionnées par tour | 7/8 | 7/8 | 14/16 |

| Protéine | Tours où elle a été sélectionnée |
|---|---:|
| P08123 | 8/8 |
| P02452 | 5/8 |
| P31949 | 4/8 |
| P05387 | 4/8 |
| P61978 | 4/8 |
| P14174 | 4/8 |
| P07602 | 4/8 |
| P04264 | 3/8 |
| P13645 | 2/8 |
| P62805 | 2/8 |

Les groupes d’entraînement se recouvrent. Ces fréquences décrivent la stabilité
du choix dans cette cohorte. Le score évalue la procédure de sélection et de
classification. Un panel fixe demanderait une évaluation indépendante.

## Limites

- Seulement huit patients ; les estimations et conclusions restent exploratoires.
- Le test t suppose une distribution approximativement normale des différences
  entre tissus et l'indépendance entre patients. Les contrôles de format
  des données ne vérifient pas ces hypothèses.
- Le contrôle FDR par BH repose sur l'indépendance ou certaines dépendances
  positives entre tests ; une dépendance quelconque n'est pas couverte.
- La sensibilité à l'agrégation des répétitions et aux observations influentes
  reste à évaluer.
- Les intervalles à 95 % du fichier statistique concernent la moyenne des
  différences et ne sont pas corrigés pour les comparaisons multiples.
- Aucune évaluation sur une cohorte indépendante.
- Les annotations cliniques proviennent de Table S1 ; aucune donnée clinique
  supplémentaire n'a été déduite ou inventée.

## Traçabilité

- Préparation : `data/processed/preparation_notes.json`
- Classement descriptif : `data/results/feature_ranking.csv`
- Différences appariées : `data/results/paired_log2_differences.csv`
- Résultats statistiques complets : `data/results/statistical_validation.csv`
- Candidats au seuil retenu : `data/results/candidate_biomarkers.csv`
- Résumé statistique : `data/results/statistical_summary.json`

## Sources

- Dataset : https://www.ebi.ac.uk/pride/archive/projects/PXD008408
- Article : https://doi.org/10.3389/fmolb.2026.1739472

Rapport généré automatiquement à partir des résultats du pipeline,
sans utilisation de LLM ni d'API externe.
