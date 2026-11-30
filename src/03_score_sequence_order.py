#!/usr/bin/env python3
"""03 - Sequence and sequence-order-dependent structural similarity.

Methods
-------
needle
    EMBOSS Needle global alignment of the catalog sequences.  If Needle is not
    installed, --allow-biopython-fallback computes a global alignment with
    Biopython and reports the aligned identity as an approximation.
usalign
    US-align on full structures or on extracted shell PDBs::

        USalign A.pdb B.pdb -mol prot -outfmt 2

foldseek
    Foldseek structure alignment on the same files.  Production runs used the
    dedicated ``foldseek lolalign`` workflow with exact TM rescoring; this
    minimal wrapper calls ``foldseek structurealign`` and keeps the same
    length-normalized TM-score thresholding.

Example
-------
python src/03_score_sequence_order.py \
  --pairs data/examples/demo_pairs.tsv \
  --catalog data/examples/catalog.csv \
  --method needle --allow-biopython-fallback \
  --output demo_output/sequence_scores.tsv
"""
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import pandas as pd
from Bio.Align import PairwiseAligner


SIMILARITY_RE = re.compile(
    r"^# Similarity:\s+\d+/\d+\s+\(\s*([-+]?\d+(?:\.\d+)?)%\)", re.MULTILINE)
IDENTITY_RE = re.compile(
    r"^# Identity:\s+\d+/\d+\s+\(\s*([-+]?\d+(?:\.\d+)?)%\)", re.MULTILINE)
OUTPUT_COLUMNS = [
    "pair_index", "method", "pdb_1", "pdb_2", "radius", "score", "status", "error",
]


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


def read_sequences(path: Path) -> dict[str, str]:
    table = pd.read_csv(path, low_memory=False)
    pdb_col = next((name for name in ("PDB_ID", "pdb_id") if name in table), None)
    seq_col = next((name for name in ("sequence", "protein_sequence", "Sequence")
                    if name in table), None)
    if pdb_col is None or seq_col is None:
        raise ValueError("Sequence/catalog table needs PDB_ID and sequence columns.")
    table = table.dropna(subset=[pdb_col, seq_col]).drop_duplicates(pdb_col)
    return {
        str(row[pdb_col]).strip().upper(): "".join(str(row[seq_col]).split()).upper()
        for _, row in table.iterrows()
    }


def needle_similarity(needle: Path, sequence_a: str, sequence_b: str,
                      timeout: int) -> tuple[float, str]:
    with tempfile.TemporaryDirectory(prefix="needle_") as temporary:
        directory = Path(temporary)
        fasta_a, fasta_b = directory / "a.fasta", directory / "b.fasta"
        fasta_a.write_text(f">a\n{sequence_a}\n", encoding="utf-8")
        fasta_b.write_text(f">b\n{sequence_b}\n", encoding="utf-8")
        process = subprocess.run(
            [str(needle), "-auto", "-stdout", "-aformat3", "pair",
             "-asequence", str(fasta_a), "-bsequence", str(fasta_b),
             "-gapopen", "10.0", "-gapextend", "0.5"],
            capture_output=True, text=True, timeout=timeout, check=False,
        )
    if process.returncode != 0:
        raise RuntimeError((process.stderr or process.stdout or "Needle failed.")[:500])
    match = SIMILARITY_RE.search(process.stdout) or IDENTITY_RE.search(process.stdout)
    if match is None:
        raise RuntimeError("Needle output had no similarity or identity percentage.")
    return float(match.group(1)), "emboss_needle"


def biopython_similarity(sequence_a: str, sequence_b: str) -> float:
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    alignment = aligner.align(sequence_a, sequence_b)[0]
    matches = aligned = 0
    for (a_start, a_end), (b_start, _) in zip(*alignment.aligned):
        for offset in range(a_end - a_start):
            aligned += 1
            matches += sequence_a[a_start + offset] == sequence_b[b_start + offset]
    return 100.0 * matches / aligned if aligned else 0.0


def usalign_score(executable: Path, path_a: Path, path_b: Path,
                  timeout: int) -> float:
    process = subprocess.run(
        [str(executable), str(path_a), str(path_b), "-mol", "prot", "-outfmt", "2"],
        capture_output=True, text=True, timeout=timeout, check=False,
    )
    if process.returncode != 0:
        raise RuntimeError((process.stderr or process.stdout or "US-align failed.")[:500])
    scores = []
    for line in process.stdout.splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) < 4:
            continue
        try:
            tm_a, tm_b = float(fields[2]), float(fields[3])
        except ValueError:
            continue
        if 0.0 <= tm_a <= 1.0 and 0.0 <= tm_b <= 1.0:
            scores.append(max(tm_a, tm_b))
    if not scores:
        raise RuntimeError("US-align returned no parseable TM-score.")
    return max(scores)


def foldseek_score(executable: Path, path_a: Path, path_b: Path,
                   timeout: int) -> float:
    """Minimal Foldseek structure-alignment wrapper.

    Production used ``foldseek lolalign`` with an exact candidate database and
    ``convertalis --exact-tmscore 1``.  The single-pair wrapper below is useful
    for smoke tests and uses the same reported length-normalized TM-scores.
    """
    process = subprocess.run(
        [str(executable), "structurealign", str(path_a), str(path_b), "-outfmt", "2"],
        capture_output=True, text=True, timeout=timeout, check=False,
    )
    if process.returncode != 0:
        raise RuntimeError((process.stderr or process.stdout or "Foldseek failed.")[:500])
    scores = []
    for line in process.stdout.splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 5:
            continue
        try:
            values = [float(value) for value in fields[2:5]]
        except ValueError:
            continue
        if all(0.0 <= value <= 1.0 for value in values):
            scores.append(max(values[0], values[1]))
    if not scores:
        raise RuntimeError("Foldseek returned no parseable TM-score.")
    return max(scores)


def locate(pdb_id: str, structures: Path, pocket_root: Path | None,
           radius: str) -> Path | None:
    if pocket_root is not None:
        radius = radius if radius.endswith("A") else f"{radius}A"
        matches = sorted((pocket_root / f"pockets_{radius}").glob(f"pocket_{pdb_id}_*.pdb"))
        return matches[0] if matches else None
    path = structures / f"{pdb_id}.pdb"
    return path if path.is_file() else None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pairs", type=Path, required=True)
    parser.add_argument("--catalog", type=Path,
                        help="Catalog with PDB_ID and sequence columns.")
    parser.add_argument("--structures", type=Path, default=Path("structures"))
    parser.add_argument("--pocket-root", type=Path,
                        help="Root containing pockets_5A/, pockets_10A/, pockets_15A/.")
    parser.add_argument("--radius", default="full",
                        help="full, 5A, 10A, or 15A (for structural methods).")
    parser.add_argument("--method", action="append", choices=("needle", "usalign", "foldseek"),
                        default=None)
    parser.add_argument("--needle", type=Path)
    parser.add_argument("--usalign", type=Path)
    parser.add_argument("--foldseek", type=Path)
    parser.add_argument("--allow-biopython-fallback", action="store_true")
    parser.add_argument("--timeout", type=int, default=300)
    parser.add_argument("--output", type=Path, default=Path("sequence_order_scores.tsv"))
    args = parser.parse_args()

    methods = args.method or ["needle"]
    pairs = read_pairs(args.pairs)
    sequences = read_sequences(args.catalog) if args.catalog else {}
    needle = args.needle or (Path(shutil.which("needle")) if shutil.which("needle") else None)
    usalign = args.usalign or (Path(shutil.which("USalign")) if shutil.which("USalign") else None)
    foldseek = args.foldseek or (Path(shutil.which("foldseek")) if shutil.which("foldseek") else None)

    rows = []
    for pair_index, pair in pairs.iterrows():
        for method in methods:
            row = {
                "pair_index": pair_index, "method": method,
                "pdb_1": pair["pdb_1"], "pdb_2": pair["pdb_2"],
                "radius": "full" if method == "needle" else args.radius,
                "score": None, "status": "ok", "error": "",
            }
            try:
                if method == "needle":
                    if pair["pdb_1"] not in sequences or pair["pdb_2"] not in sequences:
                        raise KeyError("Missing sequence for one or both PDB IDs.")
                    if needle is not None:
                        row["score"] = needle_similarity(
                            needle, sequences[pair["pdb_1"]], sequences[pair["pdb_2"]],
                            args.timeout)
                    elif args.allow_biopython_fallback:
                        row["score"] = biopython_similarity(
                            sequences[pair["pdb_1"]], sequences[pair["pdb_2"]])
                    else:
                        raise FileNotFoundError("EMBOSS needle not found; use --needle or "
                                                "--allow-biopython-fallback.")
                else:
                    path_a = locate(pair["pdb_1"], args.structures, args.pocket_root,
                                    args.radius)
                    path_b = locate(pair["pdb_2"], args.structures, args.pocket_root,
                                    args.radius)
                    if path_a is None or path_b is None:
                        raise FileNotFoundError("Missing structure/shell PDB file.")
                    if method == "usalign":
                        if usalign is None:
                            raise FileNotFoundError("US-align executable not found.")
                        row["score"] = usalign_score(usalign, path_a, path_b, args.timeout)
                    else:
                        if foldseek is None:
                            raise FileNotFoundError("Foldseek executable not found.")
                        row["score"] = foldseek_score(foldseek, path_a, path_b,
                                                      args.timeout)
                row["score"] = round(float(row["score"]), 6)
            except Exception as error:
                row.update(status="error", error=str(error)[:500])
            rows.append(row)

    output = pd.DataFrame(rows, columns=OUTPUT_COLUMNS)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    output.to_csv(args.output, sep="\t", index=False)
    print(f"Wrote {len(output):,} scores to {args.output}")
    print(output.groupby(["method", "status"]).size().to_string())
    return 0 if output["status"].eq("ok").any() else 1


if __name__ == "__main__":
    raise SystemExit(main())
