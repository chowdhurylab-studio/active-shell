#!/usr/bin/env bash
# Generate one PocketMatch v2 cabbage descriptor per extracted shell.
#
# Usage:
#   scripts/make_pocketmatch_descriptors.sh POCKET_ROOT OUTPUT_DIR [STEP0_CABBAGE_CORE]
#
# POCKET_ROOT is the stage-02 output directory (pockets_5A/, pockets_10A/,
# pockets_15A/).  The legacy PocketMatch v2.0 Step0 generator is required;
# set STEP0_CABBAGE_CORE or PocketMatch_HOME to locate it.  Descriptor scoring
# itself is done by the pure-Python src/pocketmatch package.
set -euo pipefail

if [[ $# -lt 2 || $# -gt 3 ]]; then
  echo "usage: $0 POCKET_ROOT OUTPUT_DIR [STEP0_CABBAGE_CORE]" >&2
  exit 2
fi

POCKET_ROOT="$1"
OUTPUT_DIR="$2"
GENERATOR="${3:-${STEP0_CABBAGE_CORE:-${POCKETMATCH_HOME:-}/alpha-file_maker/Step0-cabbage-core}}"

if [[ ! -x "$GENERATOR" ]]; then
  echo "error: PocketMatch Step0 generator not executable: $GENERATOR" >&2
  echo "Set STEP0_CABBAGE_CORE=/path/to/Step0-cabbage-core" >&2
  exit 1
fi
if [[ ! -d "$POCKET_ROOT" ]]; then
  echo "error: pocket root not found: $POCKET_ROOT" >&2
  exit 1
fi

mkdir -p "$OUTPUT_DIR"

shopt -s nullglob
for radius_dir in "$POCKET_ROOT"/pockets_*A; do
  radius="$(basename "$radius_dir")"
  radius="${radius#pockets_}"
  mkdir -p "$OUTPUT_DIR/$radius"
  count=0
  for pocket in "$radius_dir"/pocket_*.pdb; do
    name="$(basename "$pocket")"
    descriptor="$OUTPUT_DIR/$radius/$name.cabbage"
    "$GENERATOR" "$pocket" > "$descriptor"
    printf 'END-FILE' >> "$descriptor"
    python3 - "$descriptor" <<'PY'
import struct
import sys

with open(sys.argv[1], "ab") as handle:
    handle.write(struct.pack("<ii", 2_147_483_647, 2_147_483_647))
PY
    count=$((count + 1))
  done
  echo "$radius: $count descriptors -> $OUTPUT_DIR/$radius"
done
