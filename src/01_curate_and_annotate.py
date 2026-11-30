#!/usr/bin/env python3
"""01 - Curate hydrolase entries and annotate catalytic residues.

This script reproduces the tabular part of the curation workflow.  It accepts
an RCSB/CLEAN snapshot (or the published Supplementary Data 1), applies the
E.C. class 3 and CLEAN-confidence filters, and normalizes the columns used by
the rest of the repository.

Production runs queried RCSB for E.C. class 3 polymer entities and merged
CLEAN confidence, CATH/SCOP fold annotations, and RCSB/InterPro catalytic
residues.  Those upstream snapshots are intentionally kept outside this
minimal repository; point the options below at equivalent tables to rebuild
the catalog.

Example
-------
python src/01_curate_and_annotate.py \
  --base-csv data/examples/catalog.csv \
  --output demo_output/curated_catalog.csv
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
import yaml


ALIASES = {
    "pdb_id": ("PDB_ID", "pdb_id", "entry_id"),
    "ec_number": ("EC_number", "ec_number", "EC", "ec"),
    "ec_confidence": ("EC_confidence", "EC_number_confidence", "clean_confidence"),
    "fold_class": ("SCOP_CATH_fold_class", "fold_class", "cath_class"),
    "fold_type": ("SCOP_CATH_fold_type", "fold_type", "cath_fold"),
    "chain_count": ("Chain_count", "num_polymer_chains", "chain_count"),
    "pocket": ("Pocket_classification", "pocket_classification"),
    "positions": ("Annotated_catalytic_residue_numbers", "active_site_positions"),
    "chain_id": ("chain_id", "chain_auth_asym_id", "chain"),
    "sequence": ("sequence", "protein_sequence", "Sequence"),
    "organism": ("organism", "Organism"),
}

OUTPUT_COLUMNS = [
    "PDB_ID", "EC_number", "EC_confidence", "SCOP_CATH_fold_class",
    "SCOP_CATH_fold_type", "Chain_count", "Pocket_classification",
    "Annotated_catalytic_residue_numbers", "chain_id", "sequence", "organism",
]


def first_column(frame: pd.DataFrame, key: str) -> str | None:
    for name in ALIASES[key]:
        if name in frame.columns:
            return name
    return None


def parse_positions(value: object) -> list[int]:
    if pd.isna(value) or not str(value).strip():
        return []
    positions = []
    for token in str(value).replace(";", ",").split(","):
        token = token.strip()
        if token:
            positions.append(int(float(token)))
    return sorted(set(positions))


def merge_chain_positions(chain_csv: Path) -> pd.Series:
    chains = pd.read_csv(chain_csv, low_memory=False)
    pdb_col = first_column(chains, "pdb_id")
    pos_col = first_column(chains, "positions")
    if pdb_col is None or pos_col is None:
        raise ValueError("--chain-sites needs PDB_ID and active_site_positions columns.")

    def union(values: pd.Series) -> str:
        positions = sorted({p for value in values for p in parse_positions(value)})
        return ",".join(str(p) for p in positions)

    return chains.groupby(pdb_col)[pos_col].apply(union)


def normalize(base: pd.DataFrame, args: argparse.Namespace) -> pd.DataFrame:
    out = pd.DataFrame(index=base.index)
    pdb_col = first_column(base, "pdb_id")
    if pdb_col is None:
        raise ValueError("Input has no PDB_ID column.")
    out["PDB_ID"] = base[pdb_col].astype(str).str.strip().str.upper()
    if out["PDB_ID"].duplicated().any():
        raise ValueError("Input contains duplicate PDB_ID values.")

    for key, target in (
        ("ec_number", "EC_number"), ("ec_confidence", "EC_confidence"),
        ("fold_class", "SCOP_CATH_fold_class"),
        ("fold_type", "SCOP_CATH_fold_type"),
        ("chain_count", "Chain_count"),
        ("pocket", "Pocket_classification"),
        ("positions", "Annotated_catalytic_residue_numbers"),
        ("chain_id", "chain_id"), ("sequence", "sequence"),
        ("organism", "organism"),
    ):
        source = first_column(base, key)
        out[target] = base[source] if source else pd.NA

    out["EC_number"] = out["EC_number"].astype("string").str.strip()
    out["EC_confidence"] = pd.to_numeric(out["EC_confidence"], errors="coerce")

    # E.C. class 3 only.  Rows without an E.C. number are kept but flagged by
    # an empty EC_number so that the filter is explicit in the output.  Multi-EC
    # strings are retained when any semicolon-separated accession is class 3.
    ec = out["EC_number"].fillna("")
    keep_ec = ec.map(
        lambda value: any(part.strip().startswith(str(args.ec_class_prefix))
                          for part in str(value).split(";") if part.strip())
    )
    if args.require_ec:
        out = out[keep_ec].copy()
    else:
        out = out[keep_ec | (ec == "")].copy()

    if args.chain_sites:
        merged = merge_chain_positions(args.chain_sites)
        recomputed = out["PDB_ID"].map(merged)
        out["Annotated_catalytic_residue_numbers"] = recomputed.where(
            recomputed.notna(), out["Annotated_catalytic_residue_numbers"]
        )

    out["Annotated_catalytic_residue_numbers"] = out[
        "Annotated_catalytic_residue_numbers"
    ].fillna("").astype(str).map(
        lambda value: ",".join(str(p) for p in parse_positions(value))
    )

    if args.clean_confidence_min is not None:
        confidence = out["EC_confidence"]
        # Missing confidence cannot pass a confidence filter.
        out = out[confidence.notna() & (confidence >= args.clean_confidence_min)].copy()

    out["Pocket_classification"] = (
        out["Pocket_classification"].fillna("none").astype(str).str.strip().str.lower()
    )
    out.loc[
        ~out["Pocket_classification"].isin({"self-contained", "shared", "none"}),
        "Pocket_classification",
    ] = "none"
    out["Chain_count"] = pd.to_numeric(out["Chain_count"], errors="coerce").astype("Int64")
    out["EC_confidence"] = out["EC_confidence"].round(6)

    for column in OUTPUT_COLUMNS:
        if column not in out:
            out[column] = pd.NA
    return out[OUTPUT_COLUMNS].sort_values("PDB_ID").reset_index(drop=True)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base-csv", type=Path, required=True,
                        help="RCSB/CLEAN snapshot or Supplementary Data 1.")
    parser.add_argument("--chain-sites", type=Path,
                        help="Optional per-chain active_site_positions table.")
    parser.add_argument("--config", type=Path, default=Path("config/thresholds.yaml"))
    parser.add_argument("--clean-confidence-min", type=float,
                        help="Override the CLEAN confidence cutoff.")
    parser.add_argument("--ec-class-prefix", default=None,
                        help="E.C. class prefix (default from config, '3').")
    parser.add_argument("--require-ec", action="store_true",
                        help="Drop rows without an E.C. number.")
    parser.add_argument("--output", type=Path, default=Path("curated_catalog.csv"))
    args = parser.parse_args()

    config = {}
    if args.config.is_file():
        config = yaml.safe_load(args.config.read_text()) or {}
    curation = config.get("curation", {})
    if args.clean_confidence_min is None:
        args.clean_confidence_min = float(curation.get("clean_confidence_min", 0.3))
    if args.ec_class_prefix is None:
        args.ec_class_prefix = str(curation.get("ec_class_prefix", "3"))

    base = pd.read_csv(args.base_csv, low_memory=False)
    table = normalize(base, args)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output, index=False)

    print(f"Wrote {len(table):,} curated entries to {args.output}")
    print(table["Pocket_classification"].value_counts().to_string())
    print(f"With catalytic residue numbers: "
          f"{(table['Annotated_catalytic_residue_numbers'] != '').sum():,}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
