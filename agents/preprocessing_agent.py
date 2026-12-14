from pathlib import Path
import json

import numpy as np
import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parents[1]
PATIENT_IDS = {"5", "7", "8", "11", "12", "15", "19", "20"}
NAME_CORRECTION = {"BTUM_15C_2-I.1": "BTUM_15C_2-II"}


def require(condition, message):
    """Stop processing when an expected condition is not met."""
    if not condition:
        raise ValueError(message)


def run_preprocessing(project_root=PROJECT_ROOT):
    """Prepare protein matrices and metadata from supplementary tables."""
    project_root = Path(project_root)
    source = project_root / "data" / "raw" / "data sheet 1.xlsx"
    output_dir = project_root / "data" / "processed"

    if not source.is_file():
        raise FileNotFoundError(f"Fichier introuvable : {source}")

    # 1. Read quantitative and clinical tables.
    with pd.ExcelFile(source, engine="openpyxl") as workbook:
        s6 = pd.read_excel(workbook, sheet_name="Table S6", header=3)
        clinical = pd.read_excel(
            workbook,
            sheet_name="Table S1",
            skiprows=4,
            header=None,
            names=["Sample", "ER", "PR", "HER2", "T", "N", "M", "pTNM"],
        )

    protein_ids = s6["Uniprot ID"].astype("string").str.strip()
    require(
        protein_ids.notna().all()
        and protein_ids.ne("").all()
        and protein_ids.is_unique,
        "Identifiants UniProt manquants ou dupliqués.",
    )

    measurement_columns = [
        column for column in s6.columns
        if str(column).startswith(("BTIS_", "BTUM_"))
    ]

    values = s6[measurement_columns].apply(pd.to_numeric, errors="raise")
    require(values.shape == (299, 144), "Dimensions inattendues dans S6.")
    require(
        np.isfinite(values.to_numpy()).all()
        and (values.to_numpy() > 0).all(),
        "Les intensités doivent être positives et finies.",
    )

    totals = values.sum(axis=0)
    require(
        np.allclose(totals, totals.iloc[0], rtol=1e-8, atol=0),
        "Les sommes de S6 ne correspondent plus au contrôle TAS attendu.",
    )

    # 2. Preserve original names and apply the previously verified correction.
    metadata = pd.DataFrame({"mesure_originale": measurement_columns})
    metadata["mesure"] = metadata["mesure_originale"].replace(NAME_CORRECTION)
    require(metadata["mesure"].is_unique, "Noms de mesures dupliqués.")

    identity = metadata["mesure"].str.extract(
        r"^(?P<groupe>BTIS|BTUM)_(?P<patient_id>\d+)(?P<tissu>P|C)"
    )
    repetitions = metadata["mesure"].str.extract(
        r"[_-](?P<bloc>[123])[_-](?P<run>III|II|I)$"
    )
    metadata = pd.concat([metadata, identity, repetitions], axis=1)

    require(
        metadata[["groupe", "patient_id", "tissu", "bloc", "run"]]
        .notna().all().all(),
        "Un nom de mesure ne peut pas être interprété.",
    )
    require(
        set(metadata["patient_id"]) == PATIENT_IDS,
        "Liste de patients inattendue.",
    )
    require(
        metadata["groupe"].eq(metadata["tissu"].map({"P": "BTIS", "C": "BTUM"}))
        .all(),
        "Incohérence entre groupe et tissu.",
    )
    metadata["Sample"] = metadata["patient_id"] + metadata["tissu"]

    counts = pd.crosstab(
        [metadata["Sample"], metadata["bloc"]],
        metadata["run"],
    ).reindex(columns=["I", "II", "III"], fill_value=0)

    require(
        len(counts) == 48
        and counts.eq(1).all().all()
        and counts.groupby(level="Sample").size().eq(3).all(),
        "Organisation des répétitions inattendue.",
    )

    # 3. Join clinical metadata without losing measurement order.
    expected_samples = {
        patient + tissue
        for patient in PATIENT_IDS
        for tissue in ["P", "C"]
    }
    clinical["Sample"] = clinical["Sample"].astype("string").str.strip()
    selected = clinical.loc[clinical["Sample"].isin(expected_samples)].copy()

    require(
        len(selected) == 16
        and selected["Sample"].is_unique
        and set(selected["Sample"]) == expected_samples,
        "Échantillons cliniques manquants ou dupliqués.",
    )

    metadata = metadata.merge(
        selected,
        on="Sample",
        how="left",
        sort=False,
        validate="many_to_one",
        indicator=True,
    )
    require(metadata["_merge"].eq("both").all(), "Correspondance clinique absente.")
    metadata = metadata.drop(columns="_merge")

    # 4. Build the measurement-by-protein matrix.
    runs = values.copy()
    runs.index = pd.Index(protein_ids, name="Uniprot ID")
    runs = runs.T.rename(index=NAME_CORRECTION)
    runs.index.name = "mesure"

    require(
        runs.index.tolist() == metadata["mesure"].tolist(),
        "Ordre différent entre matrice et métadonnées.",
    )

    groups = metadata.set_index("mesure")[["Sample", "bloc"]]
    blocks = (
        runs.join(groups, validate="one_to_one")
        .groupby(["Sample", "bloc"], sort=False)
        .median()
    )

    # Project choice: median within blocks, then median across blocks.
    samples = blocks.groupby(level="Sample", sort=False).median()
    log2_samples = np.log2(samples)

    sample_metadata = (
        metadata[["Sample", "patient_id", "groupe"]]
        .drop_duplicates()
        .set_index("Sample")
        .join(selected.set_index("Sample"), validate="one_to_one")
        .loc[samples.index]
    )

    pairs = pd.crosstab(
        sample_metadata["patient_id"], sample_metadata["groupe"]
    ).reindex(columns=["BTIS", "BTUM"], fill_value=0)

    require(
        samples.shape == (16, 299)
        and np.isfinite(log2_samples.to_numpy()).all()
        and len(pairs) == 8
        and pairs.eq(1).all().all(),
        "La matrice finale ou les paires de patients sont invalides.",
    )

    # 5. Save only after all checks have passed.
    output_dir.mkdir(parents=True, exist_ok=True)

    tables = {
        "protein_abundance_samples.csv": samples,
        "protein_abundance_log2.csv": log2_samples,
        "sample_metadata.csv": sample_metadata,
        "measurement_metadata.csv": metadata.set_index("mesure"),
    }

    paths = {}
    for filename, table in tables.items():
        destination = output_dir / filename
        table.to_csv(destination, encoding="utf-8-sig")
        paths[filename] = str(destination)

    notes = {
        "dataset": "PXD008408",
        "quantitative_source": f"{source.name} — Table S6",
        "clinical_source": f"{source.name} — Table S1",
        "patients": 8,
        "samples": 16,
        "proteins": 299,
        "normalization": (
            "Equal column sums in S6, consistent with reported TAS. "
            "No additional normalization applied."
        ),
        "aggregation": (
            "Median of I/II/III within each block, then median of "
            "three blocks per sample. Project choice, not an explicitly "
            "documented reproduction of the article's aggregation."
        ),
        "name_correction": NAME_CORRECTION,
        "correction_evidence": (
            "Previously verified in the exploration notebook: S6 values "
            "are proportional to original 15C1_2-II.wiff across 299 proteins."
        ),
        "transformation": "log2 after aggregation, without pseudocount",
        "analysis_design": "Eight paired patients; 16 tissue samples",
    }

    notes_path = output_dir / "preparation_notes.json"
    notes_path.write_text(
        json.dumps(notes, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    paths[notes_path.name] = str(notes_path)

    return {
        "status": "success",
        "n_patients": 8,
        "n_samples": len(samples),
        "n_proteins": samples.shape[1],
        "output_files": paths,
    }


if __name__ == "__main__":
    result = run_preprocessing()
    print(json.dumps(result, ensure_ascii=False, indent=2))