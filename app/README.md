# Fish Toxicity Explorer

An interactive page where you pick a chemical and the model calls it toxic or not
toxic to fish. Everything runs client-side: the prediction is Python (NumPy) in
Pyodide, so the page can be opened from any static host with no backend.

## Files

| File | What it is |
| --- | --- |
| `export_model.py` | Trains the model on the ADORE t-F2F data and writes `data/*.json`. Run it again whenever the model changes. |
| `toxicity-app.js` | The UI plus the Python predictor source that runs in Pyodide. |
| `toxicity-app.css` | Styling. |
| `fonts/` | Self-hosted Atkinson Hyperlegible Next (variable WOFF2, SIL Open Font License) used by the stylesheet. |
| `index.html` | Plain-HTML version of the page. |
| `toxicity-explorer.qmd` | Quarto version of the same page, for rendering alongside the rest of the course material. |
| `data/model.json` | Exported gradient-boosted trees + preprocessing parameters (158 KB). |
| `data/chemicals.json` | 1 905 chemicals with descriptors and the 140 MACCS bits the model uses (566 KB). |
| `data/holdout.json` | Predictions and measured values for the 4 133 held-out tests, used for the accuracy panel. |
| `data/meta.json` | Feature options and test-set metrics. |

## Running it

The page fetches JSON, so it needs to be served over http — opening
`index.html` straight from the file system will not work.

```bash
python3 -m http.server 8765 --directory app
```

Then open <http://localhost:8765/>.

With Quarto:

```bash
quarto render app/toxicity-explorer.qmd
quarto preview app/toxicity-explorer.qmd
```

## Retraining / re-exporting

```bash
.venv/bin/python app/export_model.py
```

This refits the pipeline from `src/t-f2f.ipynb` — same data, same
`split_occurrence` train/test split, same features and the same `std >= 0.1`
MACCS-bit filter — prints the test-set metrics, writes the four JSON files and
asserts that the exported trees reproduce scikit-learn's own predictions to
within 1e-6.

**Which model this is.** GradientBoostingRegressor with 200 trees, depth 4,
learning rate 0.1: the best gradient-boosting setting from the notebook's own
grid search (`src/grid_results.csv`). That is not the same as the winner of the
notebook's final comparison table, and the difference is worth knowing:

| | CV RMSE | Test RMSE | Notes |
| --- | --- | --- | --- |
| SVR (default params) | not tuned | **0.986** | tops the notebook's final table; its grid was commented out |
| Gradient Boosting (tuned) | 0.999 | **0.990** | what this app ships |
| Random Forest (tuned) | **0.978** | — | best on CV; not exported |
| Gradient Boosting (default) | — | 1.051 | the number in the notebook's table |

The notebook's final comparison cell fits every model with *default*
hyperparameters, so its table and its grid search disagree about the winner.
Gradient boosting was exported because 200 shallow trees serialise to 158 KB and
re-evaluate exactly in NumPy. A 300-tree unpruned random forest would be tens of
megabytes, and an SVR would mean shipping its support vectors and doing RBF
kernel evaluations in the browser. On the test set the three are within 0.005
RMSE of each other, so this costs essentially nothing in accuracy.

It needs `adore_dataset/processed/t-F2F_mortality.csv`, which is gitignored
because of its size.

## How the verdict works

The model predicts log10 LC50 in mol/L (`result_conc1_mean_mol_log`). **Lower is
more toxic** — it is the concentration that kills, so a small number means a small
dose suffices. A chemical is called toxic when the prediction is at or below the
threshold, which you can set on either scale:

- **Molar** — one fixed log10 mol/L line for every chemical (slider, default -5.43).
- **Mass** — ADORE's own mg/L bands, converted per chemical using its molar mass. When the prediction sits closer to the cut-off than the model's
mean absolute error (0.74 log units), the page says so instead of pretending the
call is solid.

**Where the thresholds come from.** ADORE's bands are mass-based. Lou et al.
(2025, *ACS Omega* 10:37549) describe them as five classes at (-inf, 0.1),
(0.1, 1), (1, 10), (10, 100) and (100, +inf) mg/L, with the first two counted as
"more toxic". That 1 mg/L split is exactly ADORE's `result_conc1_mean_binary`
column: the rule `result_conc1_mean <= 1` reproduces it on all 26,114 rows.

No single molar threshold can match a mass threshold, because molar mass spans
41-578 g/mol here, so 1 mg/L is anywhere from -4.61 to -5.76 log10 mol/L. The
molar default of **-5.43** is the value that agrees with ADORE's label most
often (97.7%), computed by `export_model.py` and stored in `meta.adore_match`.

The mg/L conversion used here (`10**log_mol * MW * 1000`) reproduces ADORE's own
`result_conc1_mean` column to floating-point precision (median relative error
5e-16).

Current test-set performance: RMSE 0.99, MAE 0.74, R² 0.68 on log10 mol/L, which
works out to 78.7% correct toxic / not-toxic calls at the 1 mg/L cut-off.

## Articles this is grounded in

Kept in `~/FishToxicity/`:

- **`s41597-023-02612-2.pdf`** — Schür et al. (2023), *Scientific Data* 10:718. The
  ADORE dataset paper: challenge naming (`t-` = taxonomic group, `s-` = single
  species), the `split_occurrence` scheme, the molar-vs-mass reasoning, and the
  warning not to use hazard-classification columns as features.
- **`d4va00072b.pdf`** — Gasser, Schür et al. (2024), *Environmental Science:
  Advances*. Same group, regression on fish acute mortality. This is the pipeline
  `src/t-f2f.ipynb` follows: the same four experimental features, the same four
  chemical properties, and the MACCS informative-bit filter at a standard
  deviation threshold of 0.1. It is also the benchmark for this
  model: Gasser reports "the RMSE varies around 1.0 and R2 around 0.6" across
  models, with a best micro-averaged test RMSE of 0.927 (XGBoost on MACCS). The
  model shipped here gets RMSE 0.990 / R2 0.682 on the same challenge.
- **`ao5c03753.pdf`** — Lou, Cai, Un & Siu (2025), *ACS Omega* 10:37549. Treats
  ADORE as a **classification** problem and documents the mg/L bands. On the
  single-species fish sets (F2F-1/2/3) it reports AUC 0.968-0.992 and F1
  0.871-0.951 across XGBoost, a DNN and graph networks, with a graph
  convolutional network best overall. Different task, different splits, so not
  comparable to the RMSE here.
