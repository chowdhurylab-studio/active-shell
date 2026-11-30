# Example data

Six hydrolase structures used in the figure panels:

| PDB | Chain | E.C. | Catalytic residues (sequence positions) | Role |
| --- | --- | --- | --- | --- |
| 1OSS | A | 3.4.21.4 | 37, 82, 172 | serine protease |
| 1ST2 | A | 3.4.21.14 | 32, 64, 221 | subtilisin |
| 1A3H | A | 3.2.1.4 | 136, 225 | endoglucanase |
| 1G01 | A | 3.2.1.4 | 153, 265 | endoglucanase |
| 3AJ8 | A | 3.4.21.64 | 39, 69, 224 | proteinase K |
| 1T7C | A | 3.4.21.1 | 57, 102, 195 | thrombin |

`catalog.csv` supplies the metadata and sequences consumed by stages 01 and
02.  `demo_pairs.tsv` contains the 1A3H–1G01 and 1ST2–3AJ8 pairs.
`demo_pair_scores.csv.gz` is a 15,591-row sample of real pair scores from the
full analysis, used only to exercise stage 05 without the full pair matrix.

`pocketmatch_descriptors/5A/` contains PocketMatch v2.0 cabbage descriptors
for the six 5 Å example shells.  They let the demo score P_min/P_max with the
in-repository pure-Python scorer.  The descriptors were generated with the
legacy PocketMatch v2.0 `Step0-cabbage-core` executable and reproduce the
native `Step3-PM_serial` output in `tests/test_pocketmatch.py`.  Descriptors
for 10 Å and 15 Å are not bundled because they are much larger; regenerate all
radii with:

```bash
STEP0_CABBAGE_CORE=/path/to/PocketMatch_v2.0/alpha-file_maker/Step0-cabbage-core \
  bash scripts/make_pocketmatch_descriptors.sh demo_output/pockets pocketmatch_descriptors
```

Note that sequence positions are not necessarily PDB residue numbers.  Stage
02 maps them by global sequence alignment; for example, 1A3H positions 136 and
225 map to PDB residues 139 and 228.
