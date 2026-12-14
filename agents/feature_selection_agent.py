from pathlib import Path

import numpy as np
import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def run_feature_selection(project_root=PROJECT_ROOT):
    """Rank proteins by the magnitude of their paired log2 differences."""
    project_root = Path(project_root)
    processed_dir = project_root / "data" / "processed"

    matrix_path = processed_dir / "protein_abundance_log2.csv"
    metadata_path = processed_dir / "sample_metadata.csv"

    for path in [matrix_path, metadata_path]:
        if not path.is_file():
            raise FileNotFoundError(f"Fichier introuvable : {path}")

    # 1. Load the sample matrix and its metadata.
    matrix = pd.read_csv(matrix_path, index_col="Sample")
    metadata = pd.read_csv(
        metadata_path,
        index_col="Sample",
        dtype={"patient_id": "string"},
    )

    require(
        matrix.index.is_unique
        and matrix.columns.is_unique
        and metadata.index.is_unique,
        "Samples ou protéines dupliqués.",
    )
    require(
        set(matrix.index) == set(metadata.index),
        "Les samples de la matrice et des métadonnées diffèrent.",
    )

    metadata = metadata.loc[matrix.index]
    matrix = matrix.apply(pd.to_numeric, errors="raise")

    require(matrix.shape == (16, 299), "Dimensions inattendues.")
    require(
        np.isfinite(matrix.to_numpy()).all(),
        "La matrice contient des valeurs manquantes ou infinies.",
    )
    require(
        metadata[["patient_id", "groupe"]].notna().all().all(),
        "Identifiant patient ou groupe manquant.",
    )
    require(
        set(metadata["groupe"]) == {"BTIS", "BTUM"},
        "Groupes inattendus.",
    )

    pair_counts = pd.crosstab(metadata["patient_id"], metadata["groupe"])
    require(
        len(pair_counts) == 8 and pair_counts.eq(1).all().all(),
        "Chaque patient doit avoir exactement un BTIS et un BTUM.",
    )

    # 2. Align tumor and normal samples by patient, not by row position.
    def matrix_for_group(group):
        selected = metadata.loc[metadata["groupe"].eq(group)]
        group_matrix = matrix.loc[selected.index].copy()
        group_matrix.index = pd.Index(
            selected["patient_id"].to_numpy(),
            name="patient_id",
        )
        return group_matrix

    normal = matrix_for_group("BTIS")
    tumor = matrix_for_group("BTUM").loc[normal.index]

    paired_differences = tumor - normal

    # 3. Describe the effect and its direction across patients.
    median_difference = paired_differences.median(axis=0)
    n_higher = paired_differences.gt(0).sum(axis=0)
    n_lower = paired_differences.lt(0).sum(axis=0)
    n_equal = paired_differences.eq(0).sum(axis=0)

    ranking = pd.DataFrame({
        "median_paired_log2_difference": median_difference,
        "abs_median_paired_log2_difference": median_difference.abs(),
        "n_patients_higher_in_tumor": n_higher,
        "n_patients_lower_in_tumor": n_lower,
        "n_patients_equal": n_equal,
    })
    ranking.index.name = "Uniprot ID"

    ranking["direction"] = np.select(
        [median_difference.gt(0), median_difference.lt(0)],
        ["higher_in_tumor", "lower_in_tumor"],
        default="zero_median_difference",
    )

    ranking = (
        ranking.reset_index()
        .sort_values(
            ["abs_median_paired_log2_difference", "Uniprot ID"],
            ascending=[False, True],
        )
        .reset_index(drop=True)
    )
    ranking.insert(0, "rank", np.arange(1, len(ranking) + 1))

    # 4. Save all proteins; no significance filtering at this stage.
    output_dir = project_root / "data" / "results"
    output_dir.mkdir(parents=True, exist_ok=True)

    ranking_path = output_dir / "feature_ranking.csv"
    differences_path = output_dir / "paired_log2_differences.csv"

    ranking.to_csv(ranking_path, index=False, encoding="utf-8-sig")
    paired_differences.to_csv(differences_path, encoding="utf-8-sig")

    return {
        "status": "success",
        "n_patients": len(paired_differences),
        "n_proteins_ranked": len(ranking),
        "ranking_method": "Absolute median of paired log2 differences",
        "output_files": {
            "ranking": str(ranking_path),
            "paired_differences": str(differences_path),
        },
    }


if __name__ == "__main__":
    import json

    result = run_feature_selection()
    print(json.dumps(result, ensure_ascii=False, indent=2))