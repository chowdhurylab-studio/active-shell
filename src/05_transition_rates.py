#!/usr/bin/env python3
"""05 - Remodeling/convergence transition rates and bootstrap intervals.

Conditional probabilities are estimated on a complete pairwise score table:

    C = sequence identity >= 80% and full/15A TM-score >= 0.8
    D = sequence identity <= 20% and full/15A TM-score <= 0.4

    p_remodel  = P(shell score <= 0.4 | C)
    p_converge = P(shell score >= 0.8 | D)
    A          = p_remodel / p_converge

Confidence intervals use a structure-level (cluster) bootstrap, resampling PDB
IDs rather than pairs.  With zero convergence events, A is reported as
infinite with a lower bound from a one-sided Clopper-Pearson upper bound.

Example
-------
python src/05_transition_rates.py \
  --input data/examples/demo_pair_scores.csv.gz \
  --output demo_output/transition_rates.csv
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import beta


RADII = ("5A", "10A", "15A")
SEQUENCE_ALIASES = (
    "needle_sequence_similarity_percent", "Needle sequence similarity%",
    "sequence_similarity_percent", "sequence_identity_percent",
)
FULL_ALIASES = (
    "usalign_15A_tm_score", "US align length normalized TM-score 15A",
    "usalign_full_tm_score", "US align length normalized TM-score full-structure",
    "full_structure_tm_score",
)
STEM_TO_METHOD = {
    "usalign": "US-align",
    "us_align": "US-align",
    "foldseek_lolalign": "Foldseek LoL-align",
    "pocketmatch_pmin": "PocketMatch P-min",
    "pocketmatch_pmax": "PocketMatch P-max",
    "jaccard_ca": "Cα distogram Jaccard",
    "jaccard_cb": "Cβ distogram Jaccard",
    "cad_score": "Voronota CAD scores",
    "surface_align_cad_score": "Surface-align CAD (proxy)",
}
OUTPUT_COLUMNS = [
    "shell_radius", "full_structure_score", "threshold_rule", "method",
    "n_pairs", "n_C_pairs", "n_D_pairs", "n_C_remodel_events",
    "n_D_converge_events", "p_remodel", "p_remodel_ci_lo", "p_remodel_ci_hi",
    "p_converge", "p_converge_ci_lo", "p_converge_ci_hi", "asymmetry_A",
    "asymmetry_A_ci_lo", "asymmetry_A_ci_hi", "asymmetry_ci_basis",
    "seq_high", "seq_low", "tm_high", "tm_low", "shell_low", "shell_high",
]


def first_column(frame: pd.DataFrame, aliases: tuple[str, ...]) -> str:
    for name in aliases:
        if name in frame.columns:
            return name
    raise ValueError(f"None of these columns were found: {aliases}")


def detect_metrics(frame: pd.DataFrame) -> dict[tuple[str, str], str]:
    metrics: dict[tuple[str, str], str] = {}
    for stem, method in STEM_TO_METHOD.items():
        for radius in RADII:
            candidates = (f"{stem}_{radius}", f"{stem}_{radius}_tm_score",
                          f"{stem}_{radius}_tm")
            for column in candidates:
                if column in frame.columns:
                    metrics[(method, radius)] = column
                    break
    return metrics


def clopper_pearson_upper(events: int, trials: int, level: float = 0.95) -> float:
    if trials <= 0:
        return 1.0
    if events >= trials:
        return 1.0
    return float(beta.ppf(level, events + 1, trials - events))


def cluster_bootstrap(codes_a: np.ndarray, codes_b: np.ndarray, events: np.ndarray,
                      n_clusters: int, n_boot: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    draws = np.full((n_boot, events.shape[0]), np.nan)
    for index in range(n_boot):
        sampled = rng.integers(0, n_clusters, n_clusters)
        counts = np.bincount(sampled, minlength=n_clusters).astype(np.float64)
        weights = counts[codes_a] * counts[codes_b]
        total = weights.sum()
        if total > 0:
            draws[index] = weights @ events.T / total
    return draws


def summarise(point: float, draws: np.ndarray, events: int, trials: int,
              floor: float) -> tuple[float, float, float]:
    draws = draws[np.isfinite(draws)]
    if draws.size == 0:
        return point, floor, floor
    lo, hi = np.quantile(draws, [0.025, 0.975])
    if events == 0:
        lo, hi = 0.0, clopper_pearson_upper(0, trials)
    return point, max(lo, 0.0), min(hi, 1.0)


def estimate_radius(frame: pd.DataFrame, radius: str,
                    metric_columns: dict[str, str], args) -> list[dict]:
    seq_col = first_column(frame, SEQUENCE_ALIASES)
    full_col = args.full_column or first_column(frame, FULL_ALIASES)
    in_c = ((frame[seq_col] >= args.seq_high)
            & (frame[full_col] >= args.tm_high)).to_numpy()
    in_d = ((frame[seq_col] <= args.seq_low)
            & (frame[full_col] <= args.tm_low)).to_numpy()
    if not in_c.any() or not in_d.any():
        print(f"[{radius}] No C or D pairs; skipping radius.", flush=True)
        return []

    methods = list(metric_columns)
    all_columns = list(metric_columns.values())
    sub_c, sub_d = frame.loc[in_c], frame.loc[in_d]
    universe = pd.Index(sorted(
        set(sub_c["pdb_1"]) | set(sub_c["pdb_2"])
        | set(sub_d["pdb_1"]) | set(sub_d["pdb_2"])
    ))
    lookup = pd.Series(np.arange(len(universe)), index=universe)
    codes = (
        lookup.loc[sub_c["pdb_1"]].to_numpy(np.int32),
        lookup.loc[sub_c["pdb_2"]].to_numpy(np.int32),
        lookup.loc[sub_d["pdb_1"]].to_numpy(np.int32),
        lookup.loc[sub_d["pdb_2"]].to_numpy(np.int32),
    )
    remodel = np.vstack([
        (sub_c[column].to_numpy(dtype=float) <= args.shell_low) for column in all_columns
    ])
    converge = np.vstack([
        (sub_d[column].to_numpy(dtype=float) >= args.shell_high) for column in all_columns
    ])
    boot_remodel = cluster_bootstrap(codes[0], codes[1], remodel, len(universe),
                                     args.n_boot, args.seed)
    boot_converge = cluster_bootstrap(codes[2], codes[3], converge, len(universe),
                                      args.n_boot, args.seed + 1)

    rows = []
    for index, method in enumerate(methods):
        n_remodel = int(remodel[index].sum())
        n_converge = int(converge[index].sum())
        pr, pr_lo, pr_hi = summarise(
            remodel[index].mean(), boot_remodel[:, index], n_remodel, len(sub_c), args.floor)
        pc, pc_lo, pc_hi = summarise(
            converge[index].mean(), boot_converge[:, index], n_converge, len(sub_d), args.floor)
        with np.errstate(divide="ignore", invalid="ignore"):
            finite = boot_remodel[:, index] / boot_converge[:, index]
        finite = finite[np.isfinite(finite)]
        if pc > 0 and finite.size:
            asym, asym_lo, asym_hi = pr / pc, *np.quantile(finite, [0.025, 0.975])
            basis = "cluster-bootstrap percentile interval"
        else:
            cp_upper = clopper_pearson_upper(n_converge, len(sub_d))
            asym, asym_lo, asym_hi = np.inf, pr / cp_upper, np.inf
            basis = "lower bound from one-sided 95% p_converge upper bound"
        rows.append({
            "shell_radius": radius,
            "full_structure_score": "15A" if "15A" in full_col else "full",
            "threshold_rule": "fixed 0.4/0.8 pocket-similarity zones",
            "method": method,
            "n_pairs": len(frame),
            "n_C_pairs": len(sub_c),
            "n_D_pairs": len(sub_d),
            "n_C_remodel_events": n_remodel,
            "n_D_converge_events": n_converge,
            "p_remodel": pr, "p_remodel_ci_lo": pr_lo, "p_remodel_ci_hi": pr_hi,
            "p_converge": pc, "p_converge_ci_lo": pc_lo, "p_converge_ci_hi": pc_hi,
            "asymmetry_A": asym, "asymmetry_A_ci_lo": asym_lo,
            "asymmetry_A_ci_hi": asym_hi, "asymmetry_ci_basis": basis,
            "seq_high": args.seq_high, "seq_low": args.seq_low,
            "tm_high": args.tm_high, "tm_low": args.tm_low,
            "shell_low": args.shell_low, "shell_high": args.shell_high,
        })
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path("transition_rates.csv"))
    parser.add_argument("--config", type=Path, default=Path("config/thresholds.yaml"))
    parser.add_argument("--full-column", help="Override full/15A structure score column.")
    parser.add_argument("--seq-high", type=float)
    parser.add_argument("--seq-low", type=float)
    parser.add_argument("--tm-high", type=float)
    parser.add_argument("--tm-low", type=float)
    parser.add_argument("--shell-high", type=float)
    parser.add_argument("--shell-low", type=float)
    parser.add_argument("--n-boot", type=int)
    parser.add_argument("--seed", type=int)
    parser.add_argument("--floor", type=float, default=1e-5)
    args = parser.parse_args()

    config = yaml.safe_load(args.config.read_text()) if args.config.is_file() else {}
    accessibility = config.get("accessibility", {})
    sequence = config.get("sequence", {})
    structure = config.get("structure", {})
    args.seq_high = args.seq_high if args.seq_high is not None else float(
        accessibility.get("set_c_sequence_min_percent", sequence.get("high_min_percent", 80.0)))
    args.seq_low = args.seq_low if args.seq_low is not None else float(
        accessibility.get("set_d_sequence_max_percent", sequence.get("low_max_percent", 20.0)))
    args.tm_high = args.tm_high if args.tm_high is not None else float(
        accessibility.get("set_c_full_structure_min", structure.get("high_min", 0.8)))
    args.tm_low = args.tm_low if args.tm_low is not None else float(
        accessibility.get("set_d_full_structure_max", structure.get("low_max", 0.4)))
    args.shell_high = args.shell_high if args.shell_high is not None else float(
        accessibility.get("shell_converge_min", 0.8))
    args.shell_low = args.shell_low if args.shell_low is not None else float(
        accessibility.get("shell_remodel_max", 0.4))
    args.n_boot = args.n_boot or int(accessibility.get("bootstrap_resamples", 1000))
    args.seed = args.seed or int(accessibility.get("bootstrap_seed", 20261118))

    frame = pd.read_csv(args.input, low_memory=False)
    missing = [name for name in ("pdb_1", "pdb_2") if name not in frame]
    if missing:
        raise SystemExit(f"Input needs pdb_1 and pdb_2 columns; missing {missing}.")
    metrics = detect_metrics(frame)
    if not metrics:
        raise SystemExit("No supported metric columns were detected in the input table.")

    rows = []
    for radius in RADII:
        radius_metrics = {method: column for (method, r), column in metrics.items()
                          if r == radius}
        if radius_metrics:
            rows.extend(estimate_radius(frame, radius, radius_metrics, args))

    output = pd.DataFrame(rows, columns=OUTPUT_COLUMNS)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    output.to_csv(args.output, index=False)
    print(f"Detected {len(metrics)} metric/radius columns.")
    print(f"Wrote {len(output):,} rows to {args.output}")
    if output.empty:
        print("No C/D pairs were available; no transition rates were estimated.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
