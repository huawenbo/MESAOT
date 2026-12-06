"""Run MESA-OT on a cohort and export its scores."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from . import score
from .data import load_cohort


def main():
    parser = argparse.ArgumentParser(description="Score a cohort with MESA-OT")
    parser.add_argument("-d", "--dataset", required=True, help="Dataset folder name")
    parser.add_argument("--data-root", type=Path, default=Path("."), help="Directory containing data/ and PPI/")
    parser.add_argument("-s", "--species", help="Directory name under PPI/ for the species-wide database")
    parser.add_argument("-o", "--output", type=Path, help="Output directory (default results/DATASET)")
    parser.add_argument("--stages", nargs="+", help="Retain these stages in source order, starting with healthy")
    preprocessing = parser.add_argument_group("source preprocessing")
    preprocessing.add_argument("--prepare", action="store_true", help="Build the gene panel and PPI from source files")
    preprocessing.add_argument("--ppi-level", type=float, help="Override the PPI confidence cutoff for gene selection")
    args = parser.parse_args()

    if not args.prepare and args.ppi_level is not None:
        parser.error("--ppi-level requires --prepare")

    try:
        expression, stages, groups, edges = load_cohort(
            args.data_root, args.dataset, args.stages,
            prepare=args.prepare, species=args.species, ppi_level=args.ppi_level,
        )
        contributions = score(expression.to_numpy(dtype=float), groups, edges)
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))

    disease_stages = stages[1:]
    totals = contributions.sum(axis=1)
    maximum = totals.max()
    normalized = totals / maximum if maximum > 0 else np.zeros_like(totals)
    peaks = (maximum > 0) & np.isclose(normalized, 1, rtol=1e-12, atol=1e-12)
    stage_scores = pd.DataFrame({
        "stage": disease_stages,
        "n_samples": [len(group) for group in groups[1:]],
        "score": totals,
        "normalized_score": normalized,
        "is_peak": peaks,
    })
    gene_scores = []
    for stage, values in zip(disease_stages, contributions):
        ranking = pd.DataFrame({"stage": stage, "gene": expression.index, "contribution": values})
        ranking["rank"] = ranking["contribution"].rank(method="max", ascending=False).astype(int)
        gene_scores.append(ranking.sort_values("contribution", ascending=False, kind="stable"))

    output = args.output or Path("results") / args.dataset
    output.mkdir(parents=True, exist_ok=True)
    stage_scores.to_csv(output / "stage_scores.csv", index=False)
    pd.concat(gene_scores, ignore_index=True).to_csv(output / "gene_scores.csv", index=False)
    peak_names = ", ".join(stage_scores.loc[peaks, "stage"])
    print(f"{args.dataset} peak stage(s) {peak_names or 'none'}")
    print(f"Results written to {output}")


if __name__ == "__main__":
    main()
