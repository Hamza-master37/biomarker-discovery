from pathlib import Path
from collections import Counter
import json

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import LeaveOneGroupOut, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


PROJECT_ROOT = Path(__file__).resolve().parents[1]
EXPECTED_PATIENTS = {"5", "7", "8", "11", "12", "15", "19", "20"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def evaluate_tissue_classification(processed_dir):
    matrix = pd.read_csv(processed_dir / "protein_abundance_log2.csv", index_col="Sample")
    metadata = pd.read_csv(processed_dir / "sample_metadata.csv", index_col="Sample",
                           dtype={"patient_id": str}).loc[matrix.index]
    groups = metadata["patient_id"]
    labels = metadata["groupe"]
    counts = pd.crosstab(groups, labels)
    require(matrix.shape == (16, 299) and matrix.index.is_unique
            and set(groups) == EXPECTED_PATIENTS and set(counts.columns) == {"BTIS", "BTUM"}
            and counts.eq(1).all().all(), "Paires de tissus invalides pour la classification.")
    model = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=2000))
    predictions = cross_val_predict(model, matrix, labels, groups=groups, cv=LeaveOneGroupOut())
    scores = metadata.assign(prediction=predictions, correct=predictions == labels)
    paired = matrix.set_index([groups, labels])
    differences = paired.xs("BTUM", level="groupe") - paired.xs("BTIS", level="groupe")
    selections = {}
    frequencies = Counter()
    reduced = scores.copy()
    for train, test in LeaveOneGroupOut().split(matrix, labels, groups):
        patients = groups.iloc[train].unique()
        effects = differences.loc[patients].median().abs().sort_index()
        proteins = effects.nlargest(5).index.tolist()
        selections[groups.iloc[test[0]]] = proteins
        frequencies.update(proteins)
        model.fit(matrix.iloc[train][proteins], labels.iloc[train])
        reduced.loc[matrix.index[test], "prediction"] = model.predict(matrix.iloc[test][proteins])
    reduced["correct"] = reduced["prediction"] == labels
    return {
        "five_protein_model": {
            "selection_by_held_out_patient": selections,
            "selection_counts": dict(frequencies.most_common()),
            "correct_by_tissue": reduced.groupby("groupe")["correct"].sum().astype(int).to_dict(),
            "predictions": reduced[["patient_id", "groupe", "prediction"]].reset_index().to_dict("records"),
        },
        "correct_by_tissue": scores.groupby("groupe")["correct"].sum().astype(int).to_dict(),
        "predictions": scores[["patient_id", "groupe", "prediction"]].reset_index().to_dict("records"),
    }


def run_statistical_validation(project_root=PROJECT_ROOT, alpha=0.05):
    """Test all paired protein differences and adjust p-values with BH."""
    require(0 < alpha < 1, "Alpha doit être compris entre 0 et 1.")

    project_root = Path(project_root)
    results_dir = project_root / "data" / "results"

    differences_path = results_dir / "paired_log2_differences.csv"
    ranking_path = results_dir / "feature_ranking.csv"

    for path in [differences_path, ranking_path]:
        if not path.is_file():
            raise FileNotFoundError(f"Fichier introuvable : {path}")

    # 1. Load all 299 proteins, without selecting only the highest ranks.
    differences = pd.read_csv(
        differences_path,
        index_col="patient_id",
        dtype={"patient_id": "string"},
    )
    ranking = pd.read_csv(ranking_path, dtype={"Uniprot ID": "string"})

    require(
        differences.shape == (8, 299),
        "Dimensions attendues : 8 patients et 299 protéines.",
    )
    require(
        differences.index.is_unique
        and differences.columns.is_unique
        and set(differences.index) == EXPECTED_PATIENTS,
        "Patients ou protéines incohérents ou dupliqués.",
    )
    require(
        ranking["Uniprot ID"].is_unique
        and set(ranking["Uniprot ID"]) == set(differences.columns),
        "Les protéines du classement et des différences ne correspondent pas.",
    )

    differences = differences.apply(pd.to_numeric, errors="raise")
    values = differences.to_numpy(dtype=float)

    require(
        np.isfinite(values).all(),
        "Les différences contiennent des valeurs manquantes ou infinies.",
    )

    # Confirm that the ranking describes the same differences.
    ordered_ranking = ranking.set_index("Uniprot ID").loc[differences.columns]
    require(
        np.allclose(
            ordered_ranking["median_paired_log2_difference"].to_numpy(),
            differences.median(axis=0).to_numpy(),
            rtol=1e-8,
            atol=1e-10,
        ),
        "Classement incompatible : relancer Agent 2.",
    )

    # 2. A paired t-test is a one-sample t-test on paired differences.
    standard_deviations = differences.std(axis=0, ddof=1)
    constant_proteins = standard_deviations.eq(0)

    require(
        not constant_proteins.any(),
        "Variance nulle pour certaines protéines ; examiner avant de tester : "
        + ", ".join(standard_deviations.index[constant_proteins].tolist()),
    )

    test = stats.ttest_1samp(
        values,
        popmean=0,
        axis=0,
        alternative="two-sided",
        nan_policy="raise",
    )
    confidence_interval = test.confidence_interval(confidence_level=0.95)

    require(
        np.isfinite(test.statistic).all()
        and np.isfinite(test.pvalue).all(),
        "Résultat statistique non fini.",
    )

    # 3. Apply BH jointly to the full family of 299 tests.
    adjusted_pvalues = stats.false_discovery_control(
        test.pvalue,
        method="bh",
    )

    statistics = pd.DataFrame({
        "Uniprot ID": differences.columns,
        "n_pairs": len(differences),
        "mean_paired_log2_difference": differences.mean(axis=0).to_numpy(),
        "sd_paired_log2_difference": standard_deviations.to_numpy(),
        "t_statistic": test.statistic,
        "degrees_of_freedom": test.df,
        "p_value": test.pvalue,
        "p_adjusted_bh": adjusted_pvalues,
        "significant_bh": adjusted_pvalues < alpha,
        "mean_difference_ci95_low": confidence_interval.low,
        "mean_difference_ci95_high": confidence_interval.high,
    })

    validated = ranking.merge(
        statistics,
        on="Uniprot ID",
        how="inner",
        validate="one_to_one",
    ).sort_values(
        ["p_adjusted_bh", "p_value", "rank"],
        ascending=True,
    )

    # 4. Save all results and a separate exploratory candidate list.
    candidates = validated.loc[validated["significant_bh"]].copy()

    validation_path = results_dir / "statistical_validation.csv"
    candidates_path = results_dir / "candidate_biomarkers.csv"
    summary_path = results_dir / "statistical_summary.json"

    validated.to_csv(validation_path, index=False, encoding="utf-8-sig")
    candidates.to_csv(candidates_path, index=False, encoding="utf-8-sig")

    summary = {
        "tissue_classification": evaluate_tissue_classification(project_root / "data" / "processed"),
        "status": "success",
        "n_patients": len(differences),
        "n_proteins_tested": len(validated),
        "test": "Two-sided paired t-test on log2 abundances",
        "implementation": "One-sample t-test of paired differences against zero",
        "multiple_testing": "Benjamini-Hochberg across all 299 proteins",
        "alpha": alpha,
        "n_p_below_alpha_uncorrected": int((test.pvalue < alpha).sum()),
        "n_significant_bh": len(candidates),
        "candidate_rule": "BH-adjusted p-value < alpha; no effect-size threshold",
        "confidence_intervals": (
            "Pointwise 95% intervals for mean paired log2 differences; "
            "not adjusted for multiple comparisons."
        ),
        "limitations": [
            "Exploratory analysis based on eight paired patients.",
            "The t-test assumes approximately normal patient-level differences "
            "and independence between patients; these are not established "
            "by the input checks.",
            "BH control relies on independence or suitable positive dependence "
            "between tests; arbitrary dependence is not covered.",
            "Aggregation uses the project's two-stage median procedure.",
            "BH is not the permutation-based FDR procedure used in the article.",
            "Statistical significance is not clinical biomarker validation.",
            "Tissue classification has only been evaluated internally on eight patients.",
        ],
        "output_files": {
            "all_results": str(validation_path),
            "candidates": str(candidates_path),
            "summary": str(summary_path),
        },
    }

    summary_path.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )

    return summary


if __name__ == "__main__":
    result = run_statistical_validation()
    print(json.dumps(result, ensure_ascii=False, indent=2))
