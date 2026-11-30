#!/usr/bin/env python3
"""02 - Extract 5, 10, and 15 A heavy-atom active shells.

For every catalog entry the annotated catalytic positions are mapped to the
selected coordinate chain (direct residue numbering when possible, otherwise a
global sequence alignment).  All residues with at least one heavy atom within
5, 10, or 15 A of any catalytic heavy atom are written as separate shell PDB
files.

Example
-------
python src/02_extract_active_shells.py \
  --catalog data/examples/catalog.csv \
  --structures data/examples/structures \
  --output demo_output/pockets
"""
from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import pandas as pd
import yaml
from Bio.Align import PairwiseAligner
from Bio.PDB import NeighborSearch, PDBIO, PDBParser, Select, is_aa
from Bio.PDB.PDBExceptions import PDBConstructionWarning
from Bio.SeqUtils import seq1


def parse_positions(value: object) -> list[int]:
    if pd.isna(value) or not str(value).strip():
        return []
    return sorted({int(float(token)) for token in str(value).replace(";", ",").split(",")
                   if token.strip()})


def protein_residues(chain) -> list:
    return [residue for residue in chain
            if is_aa(residue, standard=True) and "CA" in residue]


def map_positions(annotation_sequence: str, positions: list[int], chain) -> list:
    """Map one-based annotation positions to coordinate residues."""
    residues = protein_residues(chain)
    if not residues:
        return []

    # Prefer sequence alignment: annotation positions are sequence positions,
    # which need not equal PDB residue numbers.  Fall back to residue numbering
    # only when no annotation sequence is available.
    annotation_sequence = "".join(str(annotation_sequence or "").split()).upper()
    if not annotation_sequence:
        by_number = {residue.id[1]: residue for residue in residues}
        if all(position in by_number for position in positions):
            return [by_number[position] for position in positions]
        return []

    chain_sequence = "".join(seq1(residue.get_resname()) for residue in residues)
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    try:
        alignment = aligner.align(annotation_sequence, chain_sequence)[0]
    except (IndexError, ValueError):
        return []

    mapped: dict[int, object] = {}
    for (ann_start, ann_end), (chain_start, _) in zip(*alignment.aligned):
        for offset in range(ann_end - ann_start):
            annotation_index = ann_start + offset + 1
            chain_index = chain_start + offset
            if annotation_index in positions and chain_index < len(residues):
                mapped[annotation_index] = residues[chain_index]
    return [mapped[position] for position in positions if position in mapped]


class ShellSelect(Select):
    def __init__(self, residue_keys: set[tuple[str, tuple]]) -> None:
        self.residue_keys = residue_keys

    def accept_residue(self, residue) -> bool:
        key = (residue.get_parent().id, residue.id)
        return key in self.residue_keys

    def accept_atom(self, atom) -> bool:
        return atom.element.upper() != "H"


def catalytic_distance(residues: list) -> float | None:
    """Minimum heavy-atom distance between annotated catalytic residues."""
    atoms = [atom for residue in residues for atom in residue
             if atom.element.upper() != "H"]
    if len(atoms) < 2:
        return None
    best = None
    for index, left in enumerate(atoms):
        for right in atoms[index + 1:]:
            distance = float(left - right)
            if best is None or distance < best:
                best = distance
    return best


def extract_entry(row, structures: Path, output_root: Path, radii, include_hetero: bool,
                  self_contained_cutoff: float) -> dict:
    pdb_id = str(row["PDB_ID"]).strip().upper()
    chain_id = str(row.get("chain_id", "") or "").strip()
    positions = parse_positions(row.get("Annotated_catalytic_residue_numbers"))
    summary = {
        "PDB_ID": pdb_id, "chain_id": chain_id, "status": "ok",
        "annotation_positions": ",".join(map(str, positions)),
        "mapped_positions": "", "min_catalytic_distance_angstrom": None,
        "pocket_classification": "none",
    }
    for radius in radii:
        summary[f"pocket_{radius}A_residues"] = 0

    if not positions:
        summary.update(status="no_annotation", error="No catalytic positions.")
        return summary

    path = structures / f"{pdb_id}.pdb"
    if not path.is_file():
        summary.update(status="missing_structure", error=str(path))
        return summary

    warnings.simplefilter("ignore", PDBConstructionWarning)
    structure = PDBParser(QUIET=True).get_structure(pdb_id, str(path))
    model = next(structure.get_models(), None)
    if model is None:
        summary.update(status="no_model", error="No coordinate model.")
        return summary
    chains = {chain.id.strip(): chain for chain in model.get_chains()}
    if chain_id not in chains:
        if len(chains) == 1 and not chain_id:
            chain_id = next(iter(chains))
        else:
            summary.update(status="missing_chain", error=f"Chain {chain_id!r} not found.")
            return summary

    chain = chains[chain_id]
    residues = map_positions(row.get("sequence", ""), positions, chain)
    if not residues:
        summary.update(status="unmapped", error="Could not map catalytic positions.")
        return summary
    summary["mapped_positions"] = ",".join(str(residue.id[1]) for residue in residues)

    distance = catalytic_distance(residues)
    summary["min_catalytic_distance_angstrom"] = (
        None if distance is None else round(distance, 3)
    )
    summary["pocket_classification"] = (
        "self-contained" if distance is None or distance <= self_contained_cutoff
        else "shared"
    )

    catalytic_atoms = [atom for residue in residues for atom in residue
                       if atom.element.upper() != "H"]
    search_atoms = []
    for residue in chain:
        if residue.get_resname() in {"HOH", "WAT", "DOD"}:
            continue
        if not include_hetero and residue.id[0] != " ":
            continue
        for atom in residue:
            if atom.element.upper() != "H":
                search_atoms.append(atom)
    neighbor_search = NeighborSearch(search_atoms)

    io = PDBIO()
    io.set_structure(structure)
    for radius in radii:
        keys = set()
        for center in catalytic_atoms:
            for atom in neighbor_search.search(center.get_coord(), float(radius)):
                residue = atom.get_parent()
                keys.add((residue.get_parent().id, residue.id))
        summary[f"pocket_{radius}A_residues"] = len(keys)
        directory = output_root / f"pockets_{radius}A"
        directory.mkdir(parents=True, exist_ok=True)
        output_path = directory / f"pocket_{pdb_id}_{chain_id or 'blank'}.pdb"
        io.save(str(output_path), select=ShellSelect(keys))
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalog", type=Path, required=True)
    parser.add_argument("--structures", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path("pockets"))
    parser.add_argument("--config", type=Path, default=Path("config/thresholds.yaml"))
    parser.add_argument("--radii", nargs="+", type=float, default=None)
    parser.add_argument("--no-hetero", action="store_true")
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()

    config = yaml.safe_load(args.config.read_text()) if args.config.is_file() else {}
    shells = config.get("shells", {})
    radii = args.radii or shells.get("radii_angstrom", [5, 10, 15])
    radii = [int(radius) if float(radius).is_integer() else radius for radius in radii]
    include_hetero = bool(shells.get("include_hetero", True)) and not args.no_hetero
    cutoff = float(config.get("curation", {}).get(
        "self_contained_max_distance_angstrom", 10.0))

    catalog = pd.read_csv(args.catalog, low_memory=False)
    required = {"PDB_ID", "Annotated_catalytic_residue_numbers"}
    missing = required.difference(catalog.columns)
    if missing:
        parser.error(f"Catalog is missing columns: {sorted(missing)}")
    if args.limit:
        catalog = catalog.head(args.limit)

    rows = []
    for _, row in catalog.iterrows():
        try:
            rows.append(extract_entry(row, args.structures, args.output, radii,
                                      include_hetero, cutoff))
        except Exception as error:  # keep a per-entry audit trail
            rows.append({
                "PDB_ID": str(row["PDB_ID"]).upper(), "status": "error",
                "chain_id": row.get("chain_id", ""), "error": str(error)[:500],
            })
    summary = pd.DataFrame(rows)
    args.output.mkdir(parents=True, exist_ok=True)
    summary_path = args.output / "shell_extraction_summary.csv"
    summary.to_csv(summary_path, index=False)

    ok = summary["status"].eq("ok")
    print(f"Extracted active shells for {int(ok.sum()):,}/{len(summary):,} entries.")
    print(f"Summary: {summary_path}")
    return 0 if ok.any() else 1


if __name__ == "__main__":
    raise SystemExit(main())
