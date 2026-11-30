# PocketMatch v2.0 Step3 scorer

`pocketmatch` is the pure-Python PocketMatch reader and scorer used for the
PocketMatch P_min/P_max columns in this repository.  It implements **only**
PocketMatch v2.0 `Step3-PM_serial`: it reads concatenated binary `.cabbage`
descriptors, scores each unique pair in file order, and writes
native-compatible `PocketMatch_score.txt` and `PocketMatch_pairs.txt` output.

It does **not** create descriptors from PDB files.  Descriptor generation still
uses the legacy PocketMatch v2.0 `Step0` tools; see
`scripts/make_pocketmatch_descriptors.sh` and the main repository README.

## Usage

Run from the repository root without installation:

```bash
PYTHONPATH=src python -m pocketmatch descriptors.cabbage \
  --scores scores.txt --pairs pairs.txt
```

Or install the package and use the console script:

```bash
python -m pip install -e .
pypm-pocketmatch descriptors.cabbage --scores scores.txt --pairs pairs.txt
```

The CLI refuses to overwrite either output path unless `--force` is supplied.
It also rejects identical score/pair paths.

## Compatibility scope

The reader validates the legacy 32-bit little-endian layout: each descriptor
has a 4-byte unit length, a 32-byte name, 90 signed 32-bit bin counts, then
16-byte (`double`, `int`, `int`) elements and an `INT_MIN` unit terminator.
The concatenation ends with the exact `END-FILE` plus two `INT_MAX` sentinel
values. Distances within each bin must be sorted, as required by native greedy
matching.

Scoring preserves the v2 serial implementation's strict `abs(distance
difference) < 0.5` cutoff, greedy order, P-min/P-max denominators, and
SUMA hash collision/tie behavior. `PocketMatch_pairs.txt` remains a binary
sequence of 704-byte fixed-size records and has no line separators, exactly
as the original program writes it.

No PDB preprocessing, MPI behavior, or support for descriptors from a
different endian/ABI is included.

## Tests

`tests/test_pocketmatch.py` reproduces native `Step3-PM_serial` output for the
two bundled 5 Å example descriptors.  Expected score and pair files were
written by the native 32-bit PocketMatch v2.0 executable.

```bash
python -m unittest discover -s tests -v
```
