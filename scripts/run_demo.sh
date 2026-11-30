#!/usr/bin/env bash
# End-to-end smoke test on the small example set (target: < 2 minutes).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
PYTHON="${PYTHON:-python3}"
OUT="${1:-demo_output}"

rm -rf "$OUT"
mkdir -p "$OUT"

echo "[1/5] Curating example catalog"
"$PYTHON" src/01_curate_and_annotate.py \
  --base-csv data/examples/catalog.csv \
  --config config/thresholds.yaml \
  --output "$OUT/curated_catalog.csv"

echo "[2/5] Extracting 5/10/15 A active shells"
"$PYTHON" src/02_extract_active_shells.py \
  --catalog "$OUT/curated_catalog.csv" \
  --structures data/examples/structures \
  --config config/thresholds.yaml \
  --output "$OUT/pockets"

echo "[3/5] Scoring sequence-order similarity"
"$PYTHON" src/03_score_sequence_order.py \
  --pairs data/examples/demo_pairs.tsv \
  --catalog "$OUT/curated_catalog.csv" \
  --method needle \
  --allow-biopython-fallback \
  --output "$OUT/sequence_scores.tsv"

echo "[4/5] Scoring geometric (CA/CB distogram Jaccard + PocketMatch) similarity"
"$PYTHON" src/04_score_geometric.py \
  --pairs data/examples/demo_pairs.tsv \
  --pocket-root "$OUT/pockets" \
  --pocketmatch-descriptors data/examples/pocketmatch_descriptors \
  --config config/thresholds.yaml \
  --output "$OUT/geometric_scores.tsv"

echo "[5/5] Estimating transition rates with structure-level bootstrap"
"$PYTHON" src/05_transition_rates.py \
  --input data/examples/demo_pair_scores.csv.gz \
  --config config/thresholds.yaml \
  --output "$OUT/transition_rates.csv"

"$PYTHON" - "$OUT" <<'PY'
import sys
from pathlib import Path
import pandas as pd

out = Path(sys.argv[1])
shells = pd.read_csv(out / "pockets/shell_extraction_summary.csv")
assert shells["status"].eq("ok").sum() == 6, "expected six extracted example shells"
for radius in (5, 10, 15):
    assert (out / f"pockets/pockets_{radius}A").is_dir(), f"missing {radius}A directory"
    assert (shells[f"pocket_{radius}A_residues"] > 0).all(), f"empty {radius}A shell"

sequence = pd.read_csv(out / "sequence_scores.tsv", sep="\t")
assert len(sequence) == 2 and sequence["status"].eq("ok").all(), "sequence scoring failed"

geometric = pd.read_csv(out / "geometric_scores.tsv", sep="\t")
assert len(geometric) == 6 and geometric["status"].eq("ok").all(), "geometric scoring failed"
assert geometric["jaccard_ca"].between(0, 1).all(), "Jaccard outside [0, 1]"
assert geometric.loc[geometric["radius"] == "5A", "pocketmatch_status"].eq("ok").all(), \
    "5A PocketMatch descriptors did not score"
assert geometric.loc[geometric["radius"] != "5A", "pocketmatch_status"].eq("missing").all(), \
    "unexpected PocketMatch descriptor status outside 5A"

rates = pd.read_csv(out / "transition_rates.csv")
assert len(rates) > 0, "no transition-rate rows"
print("\nDemo verification passed.")
print(f"  example shells : {len(shells)}")
print(f"  sequence pairs : {len(sequence)}")
print(f"  geometric rows : {len(geometric)}")
print(f"  PocketMatch 5A : {int(geometric['pocketmatch_status'].eq('ok').sum())}")
print(f"  rate rows      : {len(rates)}")
print(f"  output         : {out}")
PY

echo "Done: $OUT"
