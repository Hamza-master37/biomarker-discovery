from pathlib import Path
from datetime import datetime, timezone
import json

import numpy as np
import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def markdown_table(frame):
    """Build a Markdown table without an additional dependency."""
    def format_value(value):
        if pd.isna(value):
            return ""
        if isinstance(value, (float, np.floating)):
            return f"{value:.6g}"
        return str(value).replace("|", r"\|").replace("\n", " ")

    lines = [
        "| " + " | ".join(map(str, frame.columns)) + " |",
        "| " + " | ".join(["---"] * len(frame.columns)) + " |",
    ]
    for row in frame.itertuples(index=False, name=None):
        lines.append("| " + " | ".join(format_value(v) for v in row) + " |")
    return "\n".join(lines)


def run_report(project_root=PROJECT_ROOT):
    """Generate a descriptive report from saved statistical results."""
    project_root = Path(project_root)
    results_dir = project_root / "data" / "results"
    processed_dir = project_root / "data" / "processed"

    validation_path = results_dir / "statistical_validation.csv"
    summary_path = results_dir / "statistical_summary.json"
    preparation_path = processed_dir / "preparation_notes.json"

    for path in [validation_path, summary_path, preparation_path]:
        if not path.is_file():
            raise FileNotFoundError(f"Fichier introuvable : {path}")

    validation = pd.read_csv(validation_path)
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    preparation = json.loads(preparation_path.read_text(encoding="utf-8"))

    # Check consistency before writing the report.
    required_columns = {
        "Uniprot ID",
        "n_pairs",
        "median_paired_log2_difference",
        "mean_paired_log2_difference",
        "p_value",
        "p_adjusted_bh",
    }
    require(
        required_columns.issubset(validation.columns),
        "Colonnes manquantes dans les résultats statistiques.",
    )
    require(summary["status"] == "success", "Validation statistique non réussie.")
    require(
        len(validation) == summary["n_proteins_tested"]
        and len(validation) == preparation["proteins"]
        and validation["Uniprot ID"].notna().all()
        and validation["Uniprot ID"].is_unique,
        "Nombre de protéines ou identifiants incohérents.",
    )

    alpha = float(summary["alpha"])
    require(0 < alpha < 1, "Seuil statistique invalide.")

    pvalues = validation[["p_value", "p_adjusted_bh"]].to_numpy(dtype=float)
    require(
        np.isfinite(pvalues).all()
        and ((pvalues >= 0) & (pvalues <= 1)).all(),
        "P-values invalides.",
    )
    require(
        summary["n_patients"] == preparation["patients"]
        and validation["n_pairs"].eq(summary["n_patients"]).all(),
        "Nombre de patients incohérent.",
    )

    significant = validation["p_adjusted_bh"].lt(alpha)
    n_significant = int(significant.sum())
    n_uncorrected = int(validation["p_value"].lt(alpha).sum())

    require(
        n_significant == summary["n_significant_bh"]
        and n_uncorrected == summary["n_p_below_alpha_uncorrected"],
        "Résumé incompatible avec les résultats : relancer Agent 3.",
    )

    # The displayed list is exploratory, not a new selection threshold.
    top = validation.sort_values(
        ["p_adjusted_bh", "p_value", "Uniprot ID"]
    ).head(10)[
        [
            "Uniprot ID",
            "median_paired_log2_difference",
            "mean_paired_log2_difference",
            "p_value",
            "p_adjusted_bh",
        ]
    ].copy()
    top["Significative après BH"] = np.where(
        top["p_adjusted_bh"] < alpha, "Oui", "Non"
    )
    top = top.rename(columns={
        "median_paired_log2_difference": "Différence log2 médiane",
        "mean_paired_log2_difference": "Différence log2 moyenne",
        "p_value": "p brute",
        "p_adjusted_bh": "p ajustée BH",
    })

    if n_significant == 0:
        conclusion = (
            f"Aucune protéine ne franchit le seuil de p ajustée BH < {alpha}. "
            "Les résultats ne permettent donc pas de déclarer une protéine "
            "statistiquement significative selon ce protocole. "
            "Cela ne démontre pas l'absence de différences biologiques."
        )
    else:
        conclusion = (
            f"{n_significant} protéines franchissent le seuil de p ajustée "
            f"BH < {alpha}. Elles constituent des candidats exploratoires "
            "selon ce protocole et nécessitent une validation indépendante."
        )

    created_at = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    corrections = "\n".join(
        f"- `{old}` → `{new}`"
        for old, new in preparation["name_correction"].items()
    )

    predictions = pd.DataFrame(summary["tissue_classification"]["predictions"])
    matrix = pd.crosstab(predictions["groupe"], predictions["prediction"]).reindex(
        index=["BTUM", "BTIS"], columns=["BTUM", "BTIS"], fill_value=0
    )
    tumor_correct, tumor_missed = matrix.loc["BTUM"]
    normal_missed, normal_correct = matrix.loc["BTIS"]
    tumor_total = tumor_correct + tumor_missed
    normal_total = normal_correct + normal_missed
    small_model = summary["tissue_classification"]["five_protein_model"]
    small_correct = small_model["correct_by_tissue"]
    stability_rows = "\n".join(
        f"| {protein} | {count}/8 |" for protein, count in small_model["selection_counts"].items()
    )

    report = f"""# Rapport exploratoire de découverte de biomarqueurs

Date de génération : {created_at}

## Objectif et données

Comparer les abondances protéiques de tissus mammaires tumoraux et normaux
appariés dans le dataset **{preparation["dataset"]}**.

- Patients : **{preparation["patients"]}**
- Échantillons tissulaires : **{preparation["samples"]}**
- Protéines analysées : **{len(validation)}**
- Source quantitative : {preparation["quantitative_source"]}
- Source clinique : {preparation["clinical_source"]}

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
{corrections}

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

La correction Benjamini–Hochberg porte sur les **{len(validation)} tests**,
sans filtrage préalable sur le classement. Le seuil retenu est
**p ajustée BH < {alpha}**. Aucun seuil supplémentaire de taille d'effet
n'est appliqué.

Cette correction BH diffère de la correction FDR par permutations décrite
dans l'article. Le pipeline ne constitue pas une reproduction exacte
de l'analyse publiée.

## Résultats

- Protéines avec p brute < {alpha} : **{n_uncorrected}**
- Protéines avec p ajustée BH < {alpha} : **{n_significant}**
- Plus petite p ajustée BH : **{validation["p_adjusted_bh"].min():.6g}**

{conclusion}

### Dix premières protéines selon la p ajustée

Ce tableau présente les résultats les mieux classés, même si aucun ne
franchit le seuil. Il ne constitue pas une liste de biomarqueurs validés.

{markdown_table(top)}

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
| Tumoral (BTUM) | {tumor_correct} | {tumor_missed} |
| Normal (BTIS) | {normal_missed} | {normal_correct} |

**Sensibilité** : {tumor_correct}/{tumor_total} tissus tumoraux reconnus ({100*tumor_correct/tumor_total:.1f} %).
**Spécificité** : {normal_correct}/{normal_total} tissus normaux reconnus ({100*normal_correct/normal_total:.1f} %).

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
| 299 protéines | {tumor_correct}/8 | {normal_correct}/8 | {tumor_correct + normal_correct}/16 |
| 5 protéines sélectionnées par tour | {small_correct['BTUM']}/8 | {small_correct['BTIS']}/8 | {sum(small_correct.values())}/16 |

| Protéine | Tours où elle a été sélectionnée |
|---|---:|
{stability_rows}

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
"""

    output_dir = project_root / "reports" / "generated_reports"
    output_dir.mkdir(parents=True, exist_ok=True)
    report_path = output_dir / "biomarker_report.md"
    report_path.write_text(report, encoding="utf-8")

    return {
        "status": "success",
        "n_proteins_tested": len(validation),
        "n_significant_bh": n_significant,
        "report_path": str(report_path),
    }


if __name__ == "__main__":
    result = run_report()
    print(json.dumps(result, ensure_ascii=False, indent=2))
