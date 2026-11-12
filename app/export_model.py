"""Train the F2F toxicity model and export it for in-browser (Pyodide) prediction.

Produces three JSON files in app/data/:
  model.json      - preprocessing parameters + gradient-boosted trees
  chemicals.json  - chemical library (descriptors + the MACCS bits the model uses)
  meta.json       - feature lists, categorical options, test-set metrics

Run:  .venv/bin/python app/export_model.py
"""

import json
import pathlib

import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import GradientBoostingRegressor
from sklearn.impute import SimpleImputer
from sklearn.metrics import mean_absolute_error, r2_score, root_mean_squared_error
from sklearn.pipeline import Pipeline, make_pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "adore_dataset" / "processed" / "t-F2F_mortality.csv"
OUT = ROOT / "app" / "data"
OUT.mkdir(parents=True, exist_ok=True)

TARGET = "result_conc1_mean_mol_log"
CATEGORICAL = ["test_exposure_type", "result_conc1_type", "test_media_type"]
ORDINAL = ["result_obs_duration_mean"]
NUMERIC = ["chem_mw", "chem_ws", "chem_mp", "chem_rdkit_clogp"]

# Best gradient-boosting parameters from the grid search in src/t-f2f.ipynb
BEST_PARAMS = dict(n_estimators=200, learning_rate=0.1, max_depth=4, subsample=1.0)

# ----------------------------------------------------------------- load & clean
print("loading", DATA.name)
df = pd.read_csv(DATA, dtype=str, low_memory=False)

df["Full_Species"] = df["tax_genus"].astype(str) + " " + df["tax_species"].astype(str)

for col in NUMERIC + ORDINAL + [TARGET]:
    df[col] = pd.to_numeric(df[col], errors="coerce")


def parse_maccs(value):
    if not isinstance(value, str):
        return None
    value = value.strip()
    if len(value) != 167 or not set(value).issubset({"0", "1"}):
        return None
    return [int(bit) for bit in value]


valid_fp = df["chem_MACCS_fp"].apply(parse_maccs)
df = df.loc[valid_fp.notna()].copy()
maccs = pd.DataFrame(
    valid_fp.loc[df.index].tolist(),
    index=df.index,
    columns=[f"MACCS_{i:03d}" for i in range(167)],
)

X_all = pd.concat([df[CATEGORICAL + ORDINAL + NUMERIC], maccs], axis=1)
y_all = df[TARGET]

is_train = (df["split_occurrence"] != "test") & y_all.notna()
is_test = (df["split_occurrence"] == "test") & y_all.notna() & df["Full_Species"].notna()

X_train, y_train = X_all.loc[is_train], y_all.loc[is_train]
X_test, y_test = X_all.loc[is_test], y_all.loc[is_test]

# Same MACCS-bit filter as the notebook: drop near-constant bits
fp_cols = [c for c in maccs.columns if X_train[c].std() >= 0.1]
features = CATEGORICAL + ORDINAL + NUMERIC + fp_cols
X_train, X_test = X_train[features], X_test[features]
print(f"train {X_train.shape}  test {X_test.shape}  maccs bits kept {len(fp_cols)}")

# -------------------------------------------------------------------- fit model
numeric_features = ORDINAL + NUMERIC + fp_cols

preprocessing = ColumnTransformer(
    [
        (
            "numeric",
            make_pipeline(SimpleImputer(strategy="median"), StandardScaler()),
            numeric_features,
        ),
        (
            "categorical",
            make_pipeline(
                SimpleImputer(strategy="most_frequent"),
                OneHotEncoder(handle_unknown="ignore"),
            ),
            CATEGORICAL,
        ),
    ]
)

pipe = Pipeline(
    [
        ("prep", preprocessing),
        ("reg", GradientBoostingRegressor(random_state=42, **BEST_PARAMS)),
    ]
)
pipe.fit(X_train, y_train)

pred_test = pipe.predict(X_test)
metrics = {
    "rmse": float(root_mean_squared_error(y_test, pred_test)),
    "mae": float(mean_absolute_error(y_test, pred_test)),
    "r2": float(r2_score(y_test, pred_test)),
    "n_train": int(len(y_train)),
    "n_test": int(len(y_test)),
}
print("test metrics", metrics)

# ------------------------------------------------------------------ export model
prep = pipe.named_steps["prep"]
num_pipe = prep.named_transformers_["numeric"]
cat_pipe = prep.named_transformers_["categorical"]
scaler = num_pipe.named_steps["standardscaler"]
num_imputer = num_pipe.named_steps["simpleimputer"]
cat_imputer = cat_pipe.named_steps["simpleimputer"]
encoder = cat_pipe.named_steps["onehotencoder"]

reg = pipe.named_steps["reg"]
trees = []
for stage in reg.estimators_:
    t = stage[0].tree_
    trees.append(
        {
            "l": t.children_left.tolist(),
            "r": t.children_right.tolist(),
            "f": t.feature.tolist(),
            "t": [round(float(v), 6) for v in t.threshold],
            "v": [round(float(v), 6) for v in t.value.ravel()],
        }
    )

model = {
    "numeric_features": numeric_features,
    "numeric_medians": [float(v) for v in num_imputer.statistics_],
    "scaler_mean": [float(v) for v in scaler.mean_],
    "scaler_scale": [float(v) for v in scaler.scale_],
    "categorical_features": CATEGORICAL,
    "categorical_fill": [str(v) for v in cat_imputer.statistics_],
    "categorical_categories": [[str(c) for c in cats] for cats in encoder.categories_],
    "init": float(reg.init_.constant_.ravel()[0]),
    "learning_rate": float(reg.learning_rate),
    "trees": trees,
}
(OUT / "model.json").write_text(json.dumps(model, separators=(",", ":")))

# --------------------------------------------------------- export chemical library
chem_cols = ["chem_name", "test_cas", "chem_dtxsid"] + NUMERIC
chem = pd.concat([df[chem_cols + [TARGET]], maccs[fp_cols]], axis=1)

grouped = chem.groupby("test_cas", dropna=True)
library = []
for cas, g in grouped:
    name = str(g["chem_name"].iloc[0])
    if name in ("nan", ""):
        continue
    observed = g[TARGET].dropna()
    library.append(
        {
            "cas": str(cas),
            "name": name,
            "dtxsid": str(g["chem_dtxsid"].iloc[0]),
            "mw": None if pd.isna(g["chem_mw"].iloc[0]) else round(float(g["chem_mw"].iloc[0]), 4),
            "ws": None if pd.isna(g["chem_ws"].iloc[0]) else round(float(g["chem_ws"].iloc[0]), 4),
            "mp": None if pd.isna(g["chem_mp"].iloc[0]) else round(float(g["chem_mp"].iloc[0]), 4),
            "clogp": None
            if pd.isna(g["chem_rdkit_clogp"].iloc[0])
            else round(float(g["chem_rdkit_clogp"].iloc[0]), 4),
            "fp": "".join(str(int(g[c].iloc[0])) for c in fp_cols),
            "n_obs": int(len(observed)),
            "obs_median": None if observed.empty else round(float(observed.median()), 4),
        }
    )

library.sort(key=lambda c: c["name"].lower())
(OUT / "chemicals.json").write_text(json.dumps(library, separators=(",", ":")))

# --------------------------------------------------- export held-out predictions
# Lets the page report real accuracy of the toxic / not-toxic call at any cut-off,
# instead of asking the reader to trust the regression metrics.
holdout = pd.DataFrame(
    {
        "actual": y_test.round(4),
        "pred": np.round(pred_test, 4),
        "mw": df.loc[is_test, "chem_mw"].round(3),
        "species": df.loc[is_test, "Full_Species"],
        "chem": df.loc[is_test, "chem_name"],
        # ADORE's own toxic/non-toxic label: 1 when the measured LC50 is <= 1 mg/L.
        "binary": pd.to_numeric(
            df.loc[is_test, "result_conc1_mean_binary"], errors="coerce"
        ),
    }
).dropna(subset=["mw", "binary"])
(OUT / "holdout.json").write_text(
    json.dumps(
        {
            "actual": holdout["actual"].tolist(),
            "pred": holdout["pred"].tolist(),
            "mw": holdout["mw"].tolist(),
            "species": holdout["species"].tolist(),
            "chem": holdout["chem"].tolist(),
            "binary": holdout["binary"].astype(int).tolist(),
        },
        separators=(",", ":"),
    )
)
print(f"holdout rows exported: {len(holdout)}")

# ------------------------------------- export the notebook's own saved results
# These are the CSVs src/t-f2f.ipynb writes ("save errors for report in csv").
# The page shows them as the student's own analysis, not something recomputed.
SRC = ROOT / "src"
notebook = {}
try:
    comparison = pd.read_csv(SRC / "model_comparison.csv")
    notebook["model_comparison"] = [
        {
            "model": r.Model,
            "rmse": round(float(r.RMSE), 3),
            "mae": round(float(r.MAE), 3),
            "r2": round(float(r.R2), 3),
        }
        for r in comparison.itertuples()
    ]
    tuned = pd.read_csv(SRC / "grid_results.csv")
    notebook["grid_results"] = [
        {
            "model": r.Model,
            "cv_rmse": round(float(r.CV_RMSE), 3),
            "params": str(r.Best_Params),
        }
        for r in tuned.itertuples()
    ]
    species = pd.read_csv(SRC / "species_error_summary.csv")
    species = species[species["Count"] >= 5].head(12)
    notebook["species_errors"] = [
        {
            "species": r.Species,
            "mae": round(float(r.Average_MAE), 2),
            "rmse": round(float(r.Average_RMSE), 2),
            "count": int(r.Count),
        }
        for r in species.itertuples()
    ]
    # This app's shipped model, for honest side-by-side placement.
    notebook["shipped"] = {
        "model": "Gradient Boosting (tuned)",
        "rmse": round(metrics["rmse"], 3),
        "mae": round(metrics["mae"], 3),
        "r2": round(metrics["r2"], 3),
    }
    (OUT / "notebook.json").write_text(json.dumps(notebook, separators=(",", ":")))
    print(
        f"notebook results exported: {len(notebook['model_comparison'])} models, "
        f"{len(notebook['species_errors'])} species"
    )
except FileNotFoundError as exc:
    print(f"WARNING: notebook CSV missing ({exc.filename}), skipping notebook.json")

# ------------------------------------------------------------------- export meta
# ADORE labels toxicity on a mass basis (<= 1 mg/L), which is not a fixed molar
# threshold because molar mass varies 14x across the library. Find the single
# mol_log threshold that reproduces that label most often, to use as the default.
binary_all = pd.to_numeric(df["result_conc1_mean_binary"], errors="coerce")
mask = binary_all.notna() & y_all.notna()
labels = (binary_all[mask] == 1).to_numpy()
values = y_all[mask].to_numpy()
grid = np.round(np.arange(-8.0, -3.0, 0.01), 2)
agreements = [float(((values <= x) == labels).mean()) for x in grid]
best = int(np.argmax(agreements))
adore_match = {
    "threshold": float(grid[best]),
    "agreement": agreements[best],
    "n": int(mask.sum()),
    "share_toxic": float(labels.mean()),
}
print("best mol_log threshold vs ADORE label:", adore_match)

durations = sorted(
    int(v) for v in pd.to_numeric(df[ORDINAL[0]], errors="coerce").dropna().unique()
)
species = (
    df.loc[is_test, "Full_Species"].value_counts().head(40).index.tolist()
)
meta = {
    "metrics": metrics,
    "n_chemicals": len(library),
    "n_fp_bits": len(fp_cols),
    "durations": durations,
    "categorical_options": {
        col: sorted(str(v) for v in df[col].dropna().unique()) for col in CATEGORICAL
    },
    "categorical_defaults": {
        col: str(v) for col, v in zip(CATEGORICAL, cat_imputer.statistics_)
    },
    "species_in_test": species,
    "target_range": [float(y_all.min()), float(y_all.max())],
    "adore_match": adore_match,
}
(OUT / "meta.json").write_text(json.dumps(meta, indent=1))

# ------------------------------------------------- verify the exported model
# Re-implement the export format here and check it reproduces sklearn exactly.
def predict_exported(frame):
    n = len(frame)
    num = frame[model["numeric_features"]].to_numpy(dtype=float)
    med = np.array(model["numeric_medians"])
    num = np.where(np.isnan(num), med, num)
    num = (num - np.array(model["scaler_mean"])) / np.array(model["scaler_scale"])

    blocks = [num]
    for i, col in enumerate(model["categorical_features"]):
        cats = model["categorical_categories"][i]
        vals = frame[col].astype(object).where(frame[col].notna(), model["categorical_fill"][i])
        block = np.zeros((n, len(cats)))
        for row, v in enumerate(vals):
            if str(v) in cats:
                block[row, cats.index(str(v))] = 1.0
        blocks.append(block)
    X = np.hstack(blocks)

    out = np.full(n, model["init"], dtype=float)
    lr = model["learning_rate"]
    for tree in model["trees"]:
        left, right = tree["l"], tree["r"]
        feat, thr, val = tree["f"], tree["t"], tree["v"]
        for row in range(n):
            node = 0
            while left[node] != -1:
                node = left[node] if X[row, feat[node]] <= thr[node] else right[node]
            out[row] += lr * val[node]
    return out


sample = X_test.head(200)
mine = predict_exported(sample)
theirs = pipe.predict(sample)
max_diff = float(np.max(np.abs(mine - theirs)))
print(f"export check: max |exported - sklearn| = {max_diff:.2e} over {len(sample)} rows")
assert max_diff < 1e-4, "exported model does not match sklearn"

sizes = {p.name: p.stat().st_size for p in sorted(OUT.glob("*.json"))}
print("written", {k: f"{v/1024:.0f} KB" for k, v in sizes.items()})
