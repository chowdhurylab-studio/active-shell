#!/usr/bin/env python3
"""04 - Geometric active-shell similarity.

Implemented in this repository
------------------------------
Continuous normalized CA/CB distogram Jaccard similarity.  The 64-residue
normalized distance vectors are compared with

    J = sum(min(p_i, q_i)) / sum(max(p_i, q_i))

for each shell radius (5, 10, 15 A).

PocketMatch and external wrappers
---------------------------------
--pocketmatch-descriptors DIR
    Scores PocketMatch P_min/P_max with the in-repository pure-Python
    ``src/pocketmatch`` reader.  Descriptors are generated once with the
    legacy PocketMatch v2.0 Step0 tools (see
    ``scripts/make_pocketmatch_descriptors.sh``).  For radius R, a descriptor
    is looked up under ``DIR/R/*<PDB_ID>*.cabbage`` or, when DIR itself is the
    radius directory, ``DIR/*<PDB_ID>*.cabbage``.  Each file must contain one
    descriptor unit.  Missing descriptors leave the PocketMatch columns empty
    and set ``pocketmatch_status=missing``.
--pocketmatch-runner PATH
    Backward-compatible external wrapper: calls
    ``PATH pocket_a.pdb pocket_b.pdb`` and expects two whitespace-separated
    floats (P_min, P_max) on stdout.  Prefer --pocketmatch-descriptors.
--voronota-cadscore PATH
    Runs Voronota CAD-score as ``PATH -t target.pdb -m model.pdb``.  Production
    first renumbered the model to the US-align correspondence; supply those
    renumbered shells when calling this wrapper.

Example
-------
python src/04_score_geometric.py \
  --pairs data/examples/demo_pairs.tsv \
  --pocket-root demo_output/pockets \
  --pocketmatch-descriptors data/examples/pocketmatch_descriptors \
  --output demo_output/geometric_scores.tsv
"""
from __future__ import annotations

import argparse
import re
import subprocess
import warnings
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from Bio.PDB import PDBParser, is_aa
from Bio.PDB.PDBExceptions import PDBConstructionWarning
from scipy.spatial.distance import pdist


def read_pairs(path: Path) -> pd.DataFrame:
    separator = "\t" if path.suffix.lower() in {".tsv", ".tab"} else ","
    pairs = pd.read_csv(path, sep=separator, low_memory=False)
    left = next((name for name in ("pdb_1", "pdb_a", "PDB_1") if name in pairs), None)
    right = next((name for name in ("pdb_2", "pdb_b", "PDB_2") if name in pairs), None)
    if left is None or right is None:
        raise ValueError("Pair table needs pdb_1/pdb_2 or pdb_a/pdb_b columns.")
    return pd.DataFrame({
        "pdb_1": pairs[left].astype(str).str.strip().str.upper(),
        "pdb_2": pairs[right].astype(str).str.strip().str.upper(),
    })


def virtual_cb(n: np.ndarray, ca: np.ndarray, c: np.ndarray) -> np.ndarray:
    b = ca - n
    cc = c - ca
    a = np.cross(b, cc)
    return -0.58273431 * a + 0.56802827 * b - 0.54067466 * cc + ca


def pocket_distograms(path: Path, grid_size: int) -> tuple[np.ndarray, np.ndarray]:
    warnings.simplefilter("ignore", PDBConstructionWarning)
    structure = PDBParser(QUIET=True).get_structure(path.stem, str(path))
    model = next(structure.get_models(), None)
    if model is None:
        raise ValueError(f"No model in {path}")
    chain = next(model.get_chains(), None)
    if chain is None:
        raise ValueError(f"No chain in {path}")

    ca_coords, cb_coords = [], []
    for residue in chain:
        if not is_aa(residue, standard=True) or "CA" not in residue:
            continue
        ca = residue["CA"].get_coord().astype(np.float64)
        if "CB" in residue:
            cb = residue["CB"].get_coord().astype(np.float64)
        elif all(atom in residue for atom in ("N", "C")):
            cb = virtual_cb(residue["N"].get_coord().astype(np.float64), ca,
                            residue["C"].get_coord().astype(np.float64))
        else:
            cb = ca
        ca_coords.append(ca)
        cb_coords.append(cb)

    ca = np.asarray(ca_coords, dtype=np.float64).reshape(-1, 3)
    cb = np.asarray(cb_coords, dtype=np.float64).reshape(-1, 3)
    if len(ca) < 2:
        raise ValueError(f"{path} has fewer than two standard CA residues.")
    indices = np.rint(np.linspace(0, len(ca) - 1, grid_size)).astype(int)
    ca_distances = pdist(ca[indices])
    cb_distances = pdist(cb[indices])
    max_ca, max_cb = float(ca_distances.max()), float(cb_distances.max())
    if not np.isfinite(max_ca) or max_ca <= 0 or not np.isfinite(max_cb) or max_cb <= 0:
        raise ValueError(f"Invalid maximum CA/CB distance in {path}.")
    return (ca_distances / max_ca).astype(np.float32), (cb_distances / max_cb).astype(np.float32)


def jaccard(left: np.ndarray, right: np.ndarray) -> float:
    denominator = float(np.maximum(left, right).sum())
    return float(np.minimum(left, right).sum() / denominator) if denominator > 0 else np.nan


def locate(pdb_id: str, pocket_root: Path, radius: str) -> Path:
    radius = radius if radius.endswith("A") else f"{radius}A"
    matches = sorted((pocket_root / f"pockets_{radius}").glob(f"pocket_{pdb_id}_*.pdb"))
    if not matches:
        raise FileNotFoundError(f"No {radius}A shell for {pdb_id} under {pocket_root}")
    return matches[0]


def locate_descriptor(pdb_id: str, descriptor_root: Path, radius: str) -> Path | None:
    """Find the PocketMatch cabbage file for one structure and radius."""
    radius = radius if radius.endswith("A") else f"{radius}A"
    pdb_id = pdb_id.upper()
    radius_dir = descriptor_root / radius
    radius_pattern = re.compile(rf"(?<![0-9]){re.escape(radius)}(?![0-9])", re.IGNORECASE)
    matches: list[Path] = []

    if radius_dir.is_dir():
        matches.extend(
            path for path in radius_dir.iterdir()
            if path.is_file() and path.suffix.lower() == ".cabbage"
            and pdb_id in path.name.upper()
        )
    if descriptor_root.name.casefold() == radius.casefold():
        matches.extend(
            path for path in descriptor_root.iterdir()
            if path.is_file() and path.suffix.lower() == ".cabbage"
            and pdb_id in path.name.upper()
        )
    elif descriptor_root.is_dir():
        matches.extend(
            path for path in descriptor_root.iterdir()
            if path.is_file() and path.suffix.lower() == ".cabbage"
            and pdb_id in path.name.upper() and radius_pattern.search(path.name)
        )

    unique = sorted(set(matches))
    if len(unique) > 1:
        raise ValueError(
            f"Multiple {radius} PocketMatch descriptors match {pdb_id}: "
            + ", ".join(path.name for path in unique)
        )
    return unique[0] if unique else None


@lru_cache(maxsize=256)
def read_descriptor(path: Path):
    """Read one single-unit PocketMatch descriptor from the in-repo package."""
    from pocketmatch.core import read_cabbage

    descriptors = read_cabbage(path)
    if len(descriptors) != 1:
        raise ValueError(
            f"{path} contains {len(descriptors)} PocketMatch descriptors; expected one"
        )
    return descriptors[0]


def descriptor_score(path_a: Path, path_b: Path) -> tuple[float, float]:
    """Score two single-unit cabbage descriptors with the in-repo Python code."""
    from pocketmatch.core import score_pair

    comparison = score_pair(read_descriptor(path_a), read_descriptor(path_b))
    if comparison.p_min is None or comparison.p_max is None:
        raise ValueError(f"PocketMatch returned an undefined score for {path_a}, {path_b}")
    return comparison.p_min, comparison.p_max


def voronota_cadscore(executable: Path, target: Path, model: Path,
                      timeout: int) -> float:
    process = subprocess.run(
        [str(executable), "-t", str(target), "-m", str(model)],
        capture_output=True, text=True, timeout=timeout, check=False,
    )
    if process.returncode != 0:
        raise RuntimeError((process.stderr or process.stdout or "CAD-score failed.")[:500])
    fields = process.stdout.split()
    if len(fields) < 6:
        raise RuntimeError("CAD-score output did not contain a score field.")
    return float(fields[4])


def pocketmatch_score(runner: Path, pocket_a: Path, pocket_b: Path,
                      timeout: int) -> tuple[float, float]:
    process = subprocess.run(
        [str(runner), str(pocket_a), str(pocket_b)],
        capture_output=True, text=True, timeout=timeout, check=False,
    )
    if process.returncode != 0:
        raise RuntimeError((process.stderr or process.stdout or "PocketMatch failed.")[:500])
    values = [float(token) for token in process.stdout.split()[:2]]
    if len(values) != 2:
        raise RuntimeError("PocketMatch runner must print P_min and P_max.")
    return values[0], values[1]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pairs", type=Path, required=True)
    parser.add_argument("--pocket-root", type=Path, required=True)
    parser.add_argument("--config", type=Path, default=Path("config/thresholds.yaml"))
    parser.add_argument("--radii", nargs="+", default=None)
    parser.add_argument("--voronota-cadscore", type=Path)
    parser.add_argument("--pocketmatch-descriptors", type=Path)
    parser.add_argument("--pocketmatch-runner", type=Path)
    parser.add_argument("--timeout", type=int, default=300)
    parser.add_argument("--output", type=Path, default=Path("geometric_scores.tsv"))
    args = parser.parse_args()

    if args.pocketmatch_descriptors and args.pocketmatch_runner:
        parser.error("choose --pocketmatch-descriptors or --pocketmatch-runner, not both")
    if args.pocketmatch_descriptors and not args.pocketmatch_descriptors.is_dir():
        parser.error(f"PocketMatch descriptor directory not found: {args.pocketmatch_descriptors}")

    config = yaml.safe_load(args.config.read_text()) if args.config.is_file() else {}
    radii = args.radii or config.get("shells", {}).get("radii_angstrom", [5, 10, 15])
    radii = [f"{int(radius) if float(radius).is_integer() else radius}A" for radius in radii]
    grid_size = int(config.get("distogram", {}).get("grid_size", 64))

    pairs = read_pairs(args.pairs)
    rows = []
    for pair_index, pair in pairs.iterrows():
        for radius in radii:
            row = {
                "pair_index": pair_index, "pdb_1": pair["pdb_1"],
                "pdb_2": pair["pdb_2"], "radius": radius,
                "jaccard_ca": None, "jaccard_cb": None, "cad_score": None,
                "pocketmatch_pmin": None, "pocketmatch_pmax": None,
                "pocketmatch_status": "not_requested",
                "status": "ok", "error": "",
            }
            try:
                path_a = locate(pair["pdb_1"], args.pocket_root, radius)
                path_b = locate(pair["pdb_2"], args.pocket_root, radius)
                ca_a, cb_a = pocket_distograms(path_a, grid_size)
                ca_b, cb_b = pocket_distograms(path_b, grid_size)
                row["jaccard_ca"] = round(jaccard(ca_a, ca_b), 8)
                row["jaccard_cb"] = round(jaccard(cb_a, cb_b), 8)
                if args.voronota_cadscore:
                    row["cad_score"] = round(voronota_cadscore(
                        args.voronota_cadscore, path_a, path_b, args.timeout), 8)
                if args.pocketmatch_descriptors:
                    descriptor_a = locate_descriptor(
                        pair["pdb_1"], args.pocketmatch_descriptors, radius)
                    descriptor_b = locate_descriptor(
                        pair["pdb_2"], args.pocketmatch_descriptors, radius)
                    if descriptor_a is None or descriptor_b is None:
                        row["pocketmatch_status"] = "missing"
                    else:
                        p_min, p_max = descriptor_score(descriptor_a, descriptor_b)
                        row["pocketmatch_pmin"] = round(p_min, 8)
                        row["pocketmatch_pmax"] = round(p_max, 8)
                        row["pocketmatch_status"] = "ok"
                elif args.pocketmatch_runner:
                    p_min, p_max = pocketmatch_score(
                        args.pocketmatch_runner, path_a, path_b, args.timeout)
                    row["pocketmatch_pmin"] = round(p_min, 8)
                    row["pocketmatch_pmax"] = round(p_max, 8)
                    row["pocketmatch_status"] = "ok"
            except Exception as error:
                row.update(status="error", error=str(error)[:500])
            rows.append(row)

    output = pd.DataFrame(rows)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    output.to_csv(args.output, sep="\t", index=False)
    print(f"Wrote {len(output):,} geometric scores to {args.output}")
    print(output.groupby(["radius", "status"]).size().to_string())
    if args.pocketmatch_descriptors or args.pocketmatch_runner:
        print("PocketMatch status:")
        print(output["pocketmatch_status"].value_counts().to_string())
    return 0 if output["status"].eq("ok").any() else 1


if __name__ == "__main__":
    raise SystemExit(main())
