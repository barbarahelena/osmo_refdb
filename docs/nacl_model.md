# NaCl-max model

This model predicts the highest NaCl concentration (% w/v) at which a salt-out prokaryote grows,
from `osmotool annotate` output alone. It is trained here on the BacDive phenotype-validation set
(`modules/local/bacdive/analyze/templates/`). It ships in the release as `nacl_model/` so that osmotool can
apply it to new genomes.

The model is tied to the release it was trained on: family counts depend on that release's HMM
cutoffs. The current model was trained on **v11** and must be used with
`osmotool annotate --method hmm` against v11, with osmotool >= 0.12.6.

## Files

| file                         | role                                                                                                                                                                      |
| ---------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `features.py`              | Builds the features from `<prefix>.gene_counts.tsv` / `.systems.tsv`. Stdlib only; osmotool's reference.                                                              |
| `train.py`                 | Training table, hyperparameter search, nested CV, ablations, final model, intervals, salt-in detector, `feature_schema.json`.                                           |
| `explain.py`               | SHAP importance, stability, interactions, ridge reference, plots, and the README shipped with the model.                                                                  |
| `predict.py`               | Reference inference on annotate output (osmotool's test oracle).                                                                                                          |
| `../package_nacl_model.py` | Copies the build into `<release>/nacl_model/` with checksums and `self_check.json`: the model's raw output for 5 training genomes, which osmotool recomputes on load. |

## Running

```bash
# environment: xgboost >= 3.1, scikit-learn, pandas, scipy, matplotlib (all in environment.yml).
# xgboost < 3.1 loads the saved model without error but misreads its base score
# (0.48 instead of 5.92), so every prediction is off; osmotool and predict.py refuse it.
python3.11 -m venv .venv-nacl && .venv-nacl/bin/pip install xgboost scikit-learn pandas scipy matplotlib

# in the pipeline: NACL_MODEL, with --bacdive_full
nextflow run main.nf --outdir <v11 folder> --release v11 -resume --bacdive_full
# = train.py + explain.py + package_nacl_model.py: ~9 min in all on v11 (process_high)

# predict, on osmotool >= 0.8.0 annotate output (header has gc and n_contigs)
.venv-nacl/bin/python modules/local/nacl/model/templates/nacl_model/predict.py <v11 folder>/nacl_model out/genomeA out/genomeB
```

On macOS, set `MPLCONFIGDIR` to a writable directory if `~/.matplotlib` is not writable.

## Design

**Features.** Everything comes from the annotate output, with no taxonomy. The model reads only what
`osmotool annotate` reports, as the release's `osmo_refdb.annotate_report_levels.tsv` decides it
(`train.py --annotate-report-levels`; the pipeline passes it):

- `total_proteins`, `gc`, `n_contigs`;
- the `raw_count` of each family at report level `gene`;
- one summed `raw_count` per unit at level `group`: on v11, `opu_permease` = opuAB + opuBB + opuCB.
  These are `family_groups` in `feature_schema.json`, which is then schema version 2. osmotool >= 0.12.6
  applies such a model, and an older osmotool refuses it;
- nothing for a family at level `none`. On v11 there are 11: opuAA, opuAC, opuBA, opuBC, opuCA, opuCC,
  mrpC, mrpD, trkH, ktrB and ktrD. Their labels can't be called reliably, so a SHAP value on them
  can't be read as the gene. `feature_schema.json` lists them under `families_not_reported`.

On v11 that is 34 features: the three genome features, 30 families and `opu_permease`. A family that
is zero in every Set A strain is left out too. The v10 and v11 models built before this change read
every family present in the training set (47 features on v11).

Tested and left out, because they add nothing in genus- or family-blocked CV (`cv_results.tsv`):

- `genome_mb`: also, osmotool counts N's in `genome_bp` and the training data does not;
- the breadth summaries `n_families_present` and `total_osmo_copies`;
- the `systems.tsv` calls.

Leaving them out also stops correlated features from splitting the SHAP credit.

**Target.** `nacl_max_pct` of the 6,262 BacDive salt-out strains with a quantitative value. Salt-in
strains are not in the training set; they are covered by a separate warning (see below).

Tested and not adopted:

- a sqrt target: higher Spearman, higher RMSE;
- 1/sqrt(n_genus) weights;
- dropping the 326 censored labels.

None of these changed the results meaningfully.

**Algorithm.** XGBoost regression trees; the hyperparameters come from a random search scored by
genus-blocked CV. XGBoost fits about as well as sklearn's HistGradientBoosting (the existing CV in
`analyze_extended.py`), and clearly better than ridge. It was chosen for two practical reasons:

- it computes exact TreeSHAP itself (`pred_contribs`), so osmotool needs no `shap` package;
- it stores the model as portable JSON instead of a pickle.

**Validation.** Nested CV:

- outer loop: 5 folds blocked by genus, and separately by taxonomic family;
- inner loop: the hyperparameter search is rerun within each training fold.

The numbers therefore apply to genomes from genera (or families) the model has never seen.

**Uncertainty.** The intervals are split-conformal: the 10th/90th percentiles of the
genus-blocked OOF residuals, in 4 bins of the predicted value.

**Salt-in warning.** A logistic regression (salt-in vs salt-out, 84 vs 6,548 strains, same
features) sets `flags=salt_in_like` when p reaches its threshold. `train.py` picks the threshold:
the lowest with precision ≥ 0.8 in genus-blocked CV (0.7 on v11).

## Results (v11, 2026-11-29)

34 features, osmotool 0.12.6. The 47-feature v11 model built before the switch to annotate's
reporting units reached genus-blocked Spearman 0.674 and family-blocked 0.654.

|                                                                              | genus-blocked            | family-blocked |
| ---------------------------------------------------------------------------- | ------------------------ | -------------- |
| Spearman                                                                     | 0.671                    | 0.654          |
| MAE (% NaCl)                                                                 | 2.55                     | 2.68           |
| R²                                                                          | 0.48                     | 0.41           |
| HGB baseline (Spearman)                                                      | 0.662                    | 0.632          |
| ridge baseline (Spearman)                                                    | 0.624                    | 0.606          |
| baseline model, total_proteins + gc only, own nested search (Spearman / R²) | 0.209 / 0.05             | 0.114 / −0.03 |
| 80% interval coverage                                                        | 80.0% (calibrated on it) | 78.6%          |

- **Range compression.** Per bin of the true value (genus-blocked):

  - strains with ≤1% average a prediction of 3.3%;
  - strains with >15% (mean 21.9%) average 13.3%.

  So the model works as a ranking plus a rough level. It does not report a tolerance class,
  because one derived from the prediction would be wrong for most low and extreme strains.
- **What it weighs** (mean |SHAP|, in % NaCl):

  - `betL` (1.19; more copies → higher);
  - `total_proteins` (0.75; larger genome → lower);
  - `opu_permease` (0.44; higher);
  - `kdpA` (0.43; present → lower);
  - the K+ uptake genes trkA and ktrA (0.41 / 0.32; higher);
  - `ectA` / `ectC` (0.41 / 0.23; higher);
  - `mscS` (0.36; higher);
  - the mrp subunits, led by mrpE and mrpB (higher).

  Per group, the strongest is compatible-solute uptake, then genome size/GC, synthesis, K+
  uptake and Na+/H+ antiport. The ranking is stable over the genus folds (ρ 0.90–0.97);
  `opu_permease` ranks 3–5 in every fold. It matches the within-genus correlations of the BacDive
  validation (betL, ectA/ectC, mrp positive; kdpA negative). See `<release>/nacl_model/README.md`
  and `explain/`.
- **Salt-in strains** (72 with a label): median true 29.6%, median prediction 7.5%. This is out
  of domain, and the detector reaches precision 0.88 and recall 0.96 in genus-blocked CV at
  p ≥ 0.7. Its 11 false alarms are:

  - anaerobic Firmicutes (Natranaerobius, Alkaliphilus, Clostridium, Peptoclostridium);
  - Rubrobacter (3);
  - two Actinobacteria (Agromyces, Pseudonocardia);
  - Aliidiomarina;
  - one non-halophilic archaeon (Methanomassiliicoccus).
- **Parity** (checked on v10). osmotool 0.8.0 on raw genomes (20 BacDive strains,
  `releases/v10/nacl_model_build/parity/`) gives features identical to the training table:
  protein count, GC, contig count and all family and system counts.
- **Reproducibility** (checked on v10). Refitting with the same seed gives a byte-identical model.
- **Test genomes** (osmotool 0.12.6 `predict-nacl` on the real-genome validation genomes; their
  genera are in the training data):

  | genome           | prediction               |
  | ---------------- | ------------------------ |
  | Collinsella      | 1.3%                     |
  | E. faecalis      | 5.4%                     |
  | R. baltica       | 5.6%                     |
  | E. coli          | 5.7%                     |
  | L. monocytogenes | 8.2%                     |
  | B. subtilis      | 8.7%                     |
  | S. aureus        | 9.1%                     |
  | H. elongata      | 14.9%                    |
  | H. volcanii      | flagged `salt_in_like` |
