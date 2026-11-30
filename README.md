# Hydrolase Active Shell analysis

Runnable companion repository for the curated hydrolase dataset,
active-shell extraction, multi-method similarity scoring, and the
convergence/remodeling asymmetry analysis.

Maintained by ChowdhuryLab at Iowa State University: https://chowdhurylab.github.io/

The repository includes published supplementary tables, structural representatives, similarity analysises, configuration thresholds, and
notebooks that reproduce the figure-level summaries.  Large upstream snapshots
(RCSB, InterPro XML, MMseqs2 pair lists, full pairwise score matrices) are not
bundled; the scripts accept them as explicit inputs.

## Quick start

```bash
conda env create -f environment.yml
conda activate active-shell

# Optional external tools (not needed for the demo):
#   EMBOSS needle, US-align, Foldseek, Voronota, PocketMatch v2.0 Step0

bash scripts/run_demo.sh
```

`scripts/run_demo.sh` runs all five stages on `data/examples/` in about five
seconds and writes `demo_output/`:

- `curated_catalog.csv` — curated example metadata
- `pockets/pockets_{5,10,15}A/` — extracted heavy-atom active shells
- `sequence_scores.tsv` — global sequence similarity (Biopython fallback when
  EMBOSS Needle is unavailable)
- `geometric_scores.tsv` — CA/CB distogram Jaccard at 5, 10, and 15 Å, plus
  PocketMatch P_min/P_max at 5 Å from the bundled cabbage descriptors and the
  in-repository pure-Python scorer
- `transition_rates.csv` — conditional rates and bootstrap intervals from the
  bundled example pair-score table

The demo ends with assertions on the number of shells, score rows, PocketMatch
status, and transition-rate rows.

## Repository layout

```text
active-shell/
├── README.md
├── LICENSE
├── environment.yml
├── pyproject.toml
├── config/thresholds.yaml
├── src/
│   ├── 01_curate_and_annotate.py
│   ├── 02_extract_active_shells.py
│   ├── 03_score_sequence_order.py
│   ├── 04_score_geometric.py
│   ├── 05_transition_rates.py
│   └── pocketmatch/          # pure-Python PocketMatch v2 Step3 scorer
├── notebooks/
│   ├── fig2_fig3_dataset_landscape.ipynb
│   ├── fig4_fig5_fig6_zones_and_radial_scaling.ipynb
│   ├── fig7_fig8_geometric_and_asymmetry.ipynb
│   └── supp_figs_S1_S2_S3.ipynb
├── data/
│   ├── Supplementary_Data_1_hydrolase_catalog.csv.gz
│   ├── Supplementary_Data_2_discordant_zones.csv.gz
│   ├── Supplementary_Data_3_bootstrap_summary.csv
│   └── examples/
│       └── pocketmatch_descriptors/5A/
├── tests/
│   ├── test_pocketmatch.py
│   └── data/pocketmatch/
└── scripts/
    ├── run_demo.sh
    └── make_pocketmatch_descriptors.sh
```

## Data

### Supplementary Data 1 — curated hydrolase catalog

`data/Supplementary_Data_1_hydrolase_catalog.csv.gz` contains one row per
unique hydrolase experimental coordinate model:

| Column | Meaning |
| --- | --- |
| `PDB_ID` | RCSB entry identifier |
| `EC_number` | E.C. number |
| `EC_confidence` | CLEAN confidence |
| `SCOP_CATH_fold_class` | CATH class |
| `SCOP_CATH_fold_type` | CATH fold |
| `Chain_count` | polymer chain count |
| `Pocket_classification` | `self-contained`, `shared`, or `none` |
| `Annotated_catalytic_residue_numbers` | comma-separated one-based positions |

### Supplementary Data 2 — discordant-zone pair catalog

`data/Supplementary_Data_2_discordant_zones.csv.gz` is the complete Zones 1–5
pair table.  It reports Needle sequence similarity, US-align full-structure
and 5/10/15 Å shell TM-scores, Foldseek LoL-align TM-scores, surface-align
CAD-scores, PocketMatch P_min/P_max, and Cα/Cβ distogram Jaccard values.

### Supplementary Data 3 — bootstrap summary

`data/Supplementary_Data_3_bootstrap_summary.csv` contains the convergence,
remodeling, asymmetry ratio, and 95% confidence intervals for every radius and
metric.

### Examples

`data/examples/structures/` contains `1OSS`, `1ST2`, `1A3H`, `1G01`, `3AJ8`,
and `1T7C`.  `catalog.csv` gives their chains, catalytic positions, sequences,
and metadata.  `demo_pair_scores.csv.gz` contains 15,591 real pair-score rows
sampled from the full analysis for exercising stage 05.
`pocketmatch_descriptors/5A/` holds PocketMatch cabbage descriptors for the six
5 Å example shells, used by the demo and by the native regression test.

## Pipeline

All thresholds are in `config/thresholds.yaml`.  Paths below are examples; use
your own RCSB/CLEAN snapshots and structures for the full dataset.

### 1. Curate and annotate

```bash
python src/01_curate_and_annotate.py \
  --base-csv data/Supplementary_Data_1_hydrolase_catalog.csv.gz \
  --chain-sites path/to/active_sites_by_chain.csv \
  --output curated_catalog.csv
```

The production input was an RCSB query restricted to E.C. class 3, merged with
CLEAN confidence, CATH/SCOP annotations, and RCSB/InterPro catalytic residues.
`01` applies the CLEAN confidence cutoff (default 0.30), normalizes the
catalog, and can recompute the union of per-chain catalytic positions.

### 2. Extract active shells

```bash
python src/02_extract_active_shells.py \
  --catalog curated_catalog.csv \
  --structures path/to/full_structures \
  --output pockets
```

Catalytic positions are mapped to the selected coordinate chain by residue
numbering, or by global sequence alignment when numbering differs.  Every
residue with a heavy atom within 5, 10, or 15 Å of a catalytic heavy atom is
written to `pockets_{R}A/pocket_<PDB>_<chain>.pdb`.  `shell_extraction_summary.csv`
records mapped positions, shell sizes, and self-contained/shared status.

### 3. Sequence and sequence-order-dependent scores

```bash
# EMBOSS Needle
python src/03_score_sequence_order.py \
  --pairs pairs.tsv --catalog curated_catalog.csv \
  --method needle --needle /path/to/needle \
  --output needle_scores.tsv

# US-align on full structures or one shell radius
python src/03_score_sequence_order.py \
  --pairs pairs.tsv --pocket-root pockets --radius 5A \
  --method usalign --usalign /path/to/USalign \
  --output usalign_5A.tsv
```

`--method foldseek` provides a single-pair Foldseek wrapper.  Production used
the dedicated `foldseek lolalign` workflow with exact candidate databases and
`convertalis --exact-tmscore 1`; the per-pair wrapper here is intended for
smoke tests and preserves the same length-normalized TM-score thresholding.

### 4. Geometric scores

```bash
python src/04_score_geometric.py \
  --pairs pairs.tsv --pocket-root pockets \
  --pocketmatch-descriptors pocketmatch_descriptors \
  --output geometric_scores.tsv
```

The built-in metric is the continuous Jaccard similarity of normalized 64-bin
CA/CB distance distograms at each radius.  PocketMatch P_min/P_max are scored
by the in-repository pure-Python `src/pocketmatch` implementation.  It reads
legacy PocketMatch v2.0 `.cabbage` descriptors, which are still generated once
with the external Step0 tools:

```bash
STEP0_CABBAGE_CORE=/path/to/PocketMatch_v2.0/alpha-file_maker/Step0-cabbage-core \
  bash scripts/make_pocketmatch_descriptors.sh pockets pocketmatch_descriptors
```

For radius R, stage 04 looks for `DIR/R/*<PDB_ID>*.cabbage` (or
`DIR/*<PDB_ID>*.cabbage` when `DIR` is the radius directory).  Descriptors
that are absent leave the PocketMatch columns blank and set
`pocketmatch_status=missing`; malformed descriptors fail the row.  A
backward-compatible `--pocketmatch-runner` wrapper remains available for an
external PDB-to-score command.

The optional Voronota CAD-score executable is called with
`--voronota-cadscore`.  The production Voronota step renumbered the model to
the US-align correspondence before scoring; supply renumbered shells to that
wrapper.

### 5. Transition rates

```bash
python src/05_transition_rates.py \
  --input pair_scores.csv.gz \
  --output transition_rates.csv
```

The script auto-detects metric columns for US-align, Foldseek LoL-align,
PocketMatch P_min/P_max, Cα/Cβ distogram Jaccard, Voronota CAD, and
surface-align CAD at 5/10/15 Å.  It computes:

```text
C = sequence identity >= 80% and full/15 Å TM >= 0.8
D = sequence identity <= 20% and full/15 Å TM <= 0.4
p_remodel  = P(shell score <= 0.4 | C)
p_converge = P(shell score >= 0.8 | D)
A          = p_remodel / p_converge
```

Confidence intervals use a structure-level cluster bootstrap (1,000
resamples).  If no convergence event is observed, `A` is infinite and its
lower bound comes from a one-sided Clopper–Pearson upper bound.

## PocketMatch implementation

`src/pocketmatch/` is a Python-standard-library implementation of PocketMatch
v2.0 `Step3-PM_serial` scoring.  It validates the legacy 32-bit little-endian
cabbage layout, performs the same greedy distance-bin matching, and reproduces
native P_min/P_max denominators and SUMA residue pairs.  The output formatters
match `PocketMatch_score.txt` and the fixed-width `PocketMatch_pairs.txt`
byte-for-byte.  It does not build descriptors from PDB files.

Run the scorer directly:

```bash
PYTHONPATH=src python -m pocketmatch descriptors.cabbage \
  --scores scores.txt --pairs pairs.txt
```

Install the optional console script with `python -m pip install -e .`:

```bash
pypm-pocketmatch descriptors.cabbage --scores scores.txt --pairs pairs.txt
```

The regression test compares the two bundled 5 Å example descriptors against
expected output written by the native `Step3-PM_serial` executable:

```bash
python -m unittest discover -s tests -v
```

## Similarity zones

Zones use `(sequence, full-structure, active-shell)` high/moderate/low profiles:

| Zone | Sequence | Full structure | 5 Å shell | Interpretation |
| ---: | --- | --- | --- | --- |
| 1 | high | moderate | moderate | Fold switching / conformational plasticity |
| 2 | low | high | high | Distant homology / deep divergence |
| 3 | low | low | high | Convergent evolution (analogous active sites) |
| 4 | high | high | low | Catalytic-site promiscuity / specificity switching |
| 5 | low | high | low | Functional divergence in shared scaffolds |

High: sequence ≥ 80%, TM ≥ 0.8.  Low: sequence ≤ 20%, TM ≤ 0.4.  Moderate:
TM strictly between 0.4 and 0.8.  Missing scores are never imputed; a pair
without a required score is excluded from that classification.

## Figures and notebooks

- `notebooks/fig2_fig3_dataset_landscape.ipynb` — organism, fold, E.C., chain
  count, and pocket-organization summaries from Supplementary Data 1.
- `notebooks/fig4_fig5_fig6_zones_and_radial_scaling.ipynb` — sequence versus
  structure similarity, zone demarcation, radial shell distributions, and
  US-align/Foldseek zone agreement from Supplementary Data 2.
- `notebooks/fig7_fig8_geometric_and_asymmetry.ipynb` — CAD, PocketMatch, and
  distogram distributions plus asymmetry summary from Supplementary Data 2/3.
- `notebooks/supp_figs_S1_S2_S3.ipynb` — dataset and bootstrap summary
  diagnostics.

The production analysis ran at the scale of ~1.6 million common hydrolase
pairs.  The published tables preserve the scores; the scripts here reproduce
the statistics and figures from those tables and can be run at full scale with
the upstream pair list.

## External software

| Tool | Used for | Notes |
| --- | --- | --- |
| EMBOSS Needle | global sequence similarity | `needle -auto -stdout`; Biopython fallback in demo |
| US-align | full-structure and shell TM-scores | `-mol prot -outfmt 2` |
| Foldseek | LoL-align structural correspondences | production used `lolalign` plus exact TM rescoring |
| Voronota | CAD-score of shell surfaces | production used US-align-renumbered models |
| PocketMatch v2.0 Step0 | cabbage descriptor generation | `Step0-cabbage-core`; scoring is handled by the in-repo Python package |

The demo does not require any of these tools.

## Reproducibility notes

- RCSB, InterPro, CLEAN, CATH, and MMseqs2 snapshots change over time.  Record
  retrieval dates and database releases for archival reproduction.
- The published zone labels are hypotheses about mechanism, not validated
  functional annotations.
- Scores from different methods share a numeric range but are not calibrated
  to one another.  Keep missing values blank rather than substituting zero.
- PocketMatch descriptors use the legacy 32-bit little-endian v2 layout.
  Regenerate them with the same Step0 build before comparing P_min/P_max
  values across runs.
- The package versions used for the published tables are in `environment.yml`;
  external tool versions should be pinned alongside a full rerun.

## License

MIT.  See `LICENSE`.
