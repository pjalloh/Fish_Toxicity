/* Fish toxicity explorer — interactive front end.
 *
 * The model is a gradient-boosted regression trained in src/t-f2f.ipynb and
 * exported by app/export_model.py. Prediction itself runs in Python (NumPy)
 * inside Pyodide, so the page needs no server.
 */

const PYODIDE_VERSION = "0.28.3";
const DATA_BASE = (window.TOX_DATA_BASE || "data") + "/";

const EXPOSURE_LABELS = {
  S: "Static — water not renewed",
  R: "Renewal — water replaced periodically",
  F: "Flow-through — water continuously renewed",
  NR: "Not reported",
};

const CONC_LABELS = {
  A: "Active ingredient",
  F: "Formulation",
  T: "Total (as measured)",
};

const MEDIA_LABELS = { FW: "Fresh water", SW: "Salt water" };

// The verdict threshold is set directly on the model's target,
// result_conc1_mean_mol_log = log10(LC50 in mol/L). Lower = more toxic, so a
// chemical is called toxic when its predicted value is at or below the threshold.
const THRESHOLD_MIN = -8;
const THRESHOLD_MAX = -3;

// ADORE's own toxicity bands, on a mass basis, as described in Lou et al. (2025)
// ACS Omega 10:37549 citing ADORE Supporting Table S1: the five classes are
// (-inf, 0.1), (0.1, 1), (1, 10), (10, 100), (100, +inf) mg/L, and the binary
// split treats the first two as "more toxic" and the last three as "less toxic".
const MASS_CUTOFFS = [
  { mg: 0.1, label: "0.1 mg/L — band 1 only" },
  { mg: 1, label: "1 mg/L — ADORE's binary split" },
  { mg: 10, label: "10 mg/L" },
  { mg: 100, label: "100 mg/L" },
];

const BANDS = [
  { max: 0.1, label: "< 0.1 mg/L (band 1)" },
  { max: 1, label: "0.1 – 1 mg/L (band 2)" },
  { max: 10, label: "1 – 10 mg/L (band 3)" },
  { max: 100, label: "10 – 100 mg/L (band 4)" },
  { max: Infinity, label: "> 100 mg/L (band 5)" },
];
const bandFor = (mg) => BANDS.find((b) => mg < b.max).label;

// Everyday chemicals for the basic picker. Every CAS number here is in the
// ADORE library (data/chemicals.json); `label` overrides the dataset's name
// where that name is technical, `hint` says where people meet the chemical.
const COMMON_CHEMICALS = [
  {
    group: "Food and drink",
    items: [
      { cas: "58-08-2", hint: "coffee, tea and energy drinks" },
      { cas: "54-11-5", hint: "tobacco and vapes" },
      { cas: "64-17-5", hint: "the alcohol in drinks" },
      { cas: "64-19-7", hint: "what makes vinegar sour" },
      { cas: "144-55-8", label: "Baking soda", hint: "sodium bicarbonate" },
      { cas: "532-32-1", label: "Sodium benzoate", hint: "preservative in soft drinks" },
      { cas: "128-44-9", label: "Saccharin", hint: "artificial sweetener" },
      { cas: "2216-51-5", label: "Menthol", hint: "mint flavouring" },
    ],
  },
  {
    group: "Medicines",
    items: [
      { cas: "50-78-2", hint: "painkiller" },
      { cas: "103-90-2", label: "Paracetamol", hint: "painkiller, also called acetaminophen" },
      { cas: "15307-79-6", label: "Diclofenac", hint: "anti-inflammatory pills and gels" },
      { cas: "56296-78-7", label: "Fluoxetine", hint: "antidepressant" },
      { cas: "298-46-4", hint: "epilepsy medicine" },
    ],
  },
  {
    group: "Around the home",
    items: [
      { cas: "67-64-1", hint: "nail polish remover" },
      { cas: "67-63-0", label: "Rubbing alcohol", hint: "isopropanol, in hand sanitiser" },
      { cas: "151-21-3", label: "Sodium lauryl sulfate", hint: "foaming agent in shampoo and toothpaste" },
      { cas: "3380-34-5", hint: "antibacterial agent once common in soaps" },
      { cas: "134-62-3", hint: "insect repellent" },
      { cas: "80-05-7", hint: "used to make some hard plastics" },
      { cas: "91-20-3", hint: "mothballs" },
      { cas: "2893-78-9", label: "Pool chlorine tablets", hint: "sodium dichloroisocyanurate" },
      { cas: "57-13-6", hint: "fertiliser and moisturising creams" },
    ],
  },
  {
    group: "Garden and farm",
    items: [
      { cas: "1071-83-6", hint: "weedkiller" },
      { cas: "94-75-7", label: "2,4-D", hint: "lawn weedkiller" },
      { cas: "1912-24-9", hint: "farm weedkiller, mostly on maize" },
      { cas: "52645-53-1", hint: "insecticide in flea and lice treatments" },
      { cas: "138261-41-3", hint: "insecticide in flea treatments and seed coatings" },
      { cas: "121-75-5", hint: "insecticide used against mosquitoes and head lice" },
      { cas: "50-29-3", label: "DDT", hint: "insecticide now banned in most countries" },
      { cas: "83-79-4", hint: "plant-derived pesticide used to clear fish from lakes" },
    ],
  },
  {
    group: "Fuels and industry",
    items: [
      { cas: "71-43-2", hint: "a component of petrol" },
      { cas: "108-88-3", hint: "paint thinner and petrol" },
      { cas: "100-42-5", hint: "building block of polystyrene" },
      { cas: "75-01-4", hint: "building block of PVC" },
      { cas: "108-95-2", hint: "used to make plastics and disinfectants" },
      { cas: "143-33-9", hint: "used in gold mining" },
      { cas: "118-96-7", label: "TNT", hint: "explosive" },
    ],
  },
];
const DEFAULT_CHEMICAL = "58-08-2"; // caffeine

const PYTHON_SOURCE = String.raw`
import json
import numpy as np


class Predictor:
    """Re-implements the exported scikit-learn pipeline: impute, scale,
    one-hot encode, then sum the gradient-boosted trees."""

    def __init__(self, model, library, holdout):
        self.m = model
        self.lib = library
        self.holdout = holdout
        self.lr = model["learning_rate"]
        self.init = model["init"]

        names = model["numeric_features"]
        self.num_names = names
        self.dur_col = names.index("result_obs_duration_mean")
        self.median = np.array(model["numeric_medians"], dtype=float)
        self.mean = np.array(model["scaler_mean"], dtype=float)
        self.scale = np.array(model["scaler_scale"], dtype=float)

        self.trees = [
            (
                np.array(t["l"], dtype=np.int64),
                np.array(t["r"], dtype=np.int64),
                np.array(t["f"], dtype=np.int64),
                np.array(t["t"], dtype=float),
                np.array(t["v"], dtype=float),
            )
            for t in model["trees"]
        ]

        # Raw numeric block for every chemical in the library (duration left NaN,
        # it is filled in per prediction because the user chooses it).
        direct = {
            "chem_mw": "mw",
            "chem_ws": "ws",
            "chem_mp": "mp",
            "chem_rdkit_clogp": "clogp",
        }
        fp_names = [n for n in names if n.startswith("MACCS_")]
        fp_pos = {n: i for i, n in enumerate(fp_names)}

        n = len(library)
        base = np.full((n, len(names)), np.nan)
        for row, chem in enumerate(library):
            fp = chem["fp"]
            for col, name in enumerate(names):
                if name in direct:
                    value = chem[direct[name]]
                    base[row, col] = np.nan if value is None else float(value)
                elif name in fp_pos:
                    base[row, col] = float(fp[fp_pos[name]])
        self.base = base
        self.mw = np.array(
            [np.nan if c["mw"] is None else float(c["mw"]) for c in library]
        )
        self.cas_index = {c["cas"]: i for i, c in enumerate(library)}

    # ---------------------------------------------------------------- internals
    def _categorical_row(self, choices):
        blocks = []
        for i, col in enumerate(self.m["categorical_features"]):
            cats = self.m["categorical_categories"][i]
            value = choices.get(col) or self.m["categorical_fill"][i]
            block = np.zeros(len(cats))
            if value in cats:
                block[cats.index(value)] = 1.0
            blocks.append(block)
        return np.concatenate(blocks)

    def _design(self, duration, choices, rows=None):
        num = self.base if rows is None else self.base[rows]
        num = num.copy()
        num[:, self.dur_col] = float(duration)
        num = np.where(np.isnan(num), self.median, num)
        num = (num - self.mean) / self.scale
        cat = self._categorical_row(choices)
        return np.hstack([num, np.tile(cat, (num.shape[0], 1))])

    def _forest(self, X):
        out = np.full(X.shape[0], self.init, dtype=float)
        for left, right, feat, thr, val in self.trees:
            node = np.zeros(X.shape[0], dtype=np.int64)
            active = left[node] != -1
            while active.any():
                idx = np.nonzero(active)[0]
                here = node[idx]
                go_left = X[idx, feat[here]] <= thr[here]
                node[idx] = np.where(go_left, left[here], right[here])
                active = left[node] != -1
            out += self.lr * val[node]
        return out

    def predict_log(self, duration, choices):
        """Predicted log10 LC50 in mol/L for every chemical in the library."""
        return self._forest(self._design(duration, choices))

    # ------------------------------------------------------------------ helpers
    @staticmethod
    def to_mg_per_l(log_mol, mw):
        return np.power(10.0, log_mol) * mw * 1000.0

    def holdout_limits(self, basis, cutoff, cutoff_mg):
        """Per-row threshold on log10 mol/L for the held-out tests."""
        mw = np.array(self.holdout["mw"], dtype=float)
        if basis == "mass":
            return np.log10(cutoff_mg / (mw * 1000.0))
        return np.full(len(mw), cutoff)

    def holdout_scores(self, limits):
        """Score the toxic / not-toxic call at a threshold on log10 mol/L."""
        actual = np.array(self.holdout["actual"], dtype=float)
        pred = np.array(self.holdout["pred"], dtype=float)
        # Lower log10 LC50 = lethal at a lower dose = toxic.
        actual_toxic = actual <= limits
        pred_toxic = pred <= limits
        tp = int(np.sum(actual_toxic & pred_toxic))
        tn = int(np.sum(~actual_toxic & ~pred_toxic))
        fp = int(np.sum(~actual_toxic & pred_toxic))
        fn = int(np.sum(actual_toxic & ~pred_toxic))
        total = tp + tn + fp + fn
        # How closely this molar threshold tracks ADORE's own mass-based label.
        adore_toxic = np.array(self.holdout["binary"], dtype=int) == 1
        return {
            "n": total,
            "adore_agreement": float(np.mean(actual_toxic == adore_toxic)),
            "adore_share": float(np.mean(adore_toxic)),
            "tp": tp,
            "tn": tn,
            "fp": fp,
            "fn": fn,
            "accuracy": (tp + tn) / total if total else None,
            "sensitivity": tp / (tp + fn) if (tp + fn) else None,
            "specificity": tn / (tn + fp) if (tn + fp) else None,
            "share_toxic": (tp + fn) / total if total else None,
        }

    # --------------------------------------------------------------- public API
    def run(self, params):
        cas = params["cas"]
        duration = float(params["duration"])
        basis = params.get("basis", "molar")
        cutoff = float(params["cutoff"])  # threshold on log10 LC50 (mol/L)
        cutoff_mg = float(params.get("cutoff_mg", 1.0))
        choices = {
            "test_exposure_type": params["exposure"],
            "result_conc1_type": params["conc_type"],
            "test_media_type": params["media"],
        }
        mae = float(params["mae"])

        preds = self.predict_log(duration, choices)
        mg = self.to_mg_per_l(preds, self.mw)
        # A mass-based cut-off is a different molar threshold for every chemical,
        # because it depends on molar mass; a molar cut-off is one line for all.
        if basis == "mass":
            limits = np.log10(cutoff_mg / (self.mw * 1000.0))
        else:
            limits = np.full(len(self.lib), cutoff)
        toxic = preds <= limits

        i = self.cas_index[cas]
        chem = self.lib[i]
        margin = float(limits[i] - preds[i])  # positive => on the toxic side

        order = np.argsort(mg)
        rank = int(np.nonzero(order == i)[0][0]) + 1
        top = [
            {
                "name": self.lib[j]["name"],
                "cas": self.lib[j]["cas"],
                "mg": float(mg[j]),
                "log": float(preds[j]),
                "toxic": bool(toxic[j]),
                "borderline": bool(abs(limits[j] - preds[j]) < mae),
                "selected": bool(j == i),
            }
            for j in order[:15]
        ]

        sweep = []
        for d in params["durations"]:
            p = float(self._forest(self._design(d, choices, rows=[i]))[0])
            sweep.append(
                {
                    "duration": int(d),
                    "log": p,
                    "mg": float(self.to_mg_per_l(p, self.mw[i])),
                    "toxic": bool(p <= limits[i]),
                    "borderline": bool(abs(limits[i] - p) < mae),
                }
            )

        observed = chem["obs_median"]
        result = {
            "selected": {
                "cas": chem["cas"],
                "name": chem["name"],
                "dtxsid": chem["dtxsid"],
                "mw": chem["mw"],
                "clogp": chem["clogp"],
                "ws": chem["ws"],
                "mp": chem["mp"],
                "fp_bits_on": int(sum(1 for b in chem["fp"] if b == "1")),
                "log": float(preds[i]),
                "mg": float(mg[i]),
                "basis": basis,
                "cutoff": float(limits[i]),
                "cutoff_mg": float(self.to_mg_per_l(limits[i], self.mw[i])),
                "toxic": bool(toxic[i]),
                "margin": margin,
                "borderline": bool(abs(margin) < mae),
                "rank": rank,
                "n_chem": len(self.lib),
                "n_obs": chem["n_obs"],
                "obs_log": observed,
                "obs_mg": None
                if observed is None
                else float(self.to_mg_per_l(observed, self.mw[i])),
                "obs_toxic": None
                if observed is None
                else bool(observed <= limits[i]),
            },
            "sweep": sweep,
            "screen": {
                "n": int(len(self.lib)),
                "n_toxic": int(np.sum(toxic)),
                "median_mg": float(np.median(mg)),
                "top": top,
            },
            "holdout": self.holdout_scores(
                self.holdout_limits(basis, cutoff, cutoff_mg)
            ),
        }
        return json.dumps(result)


def build(model_json, library_json, holdout_json):
    global PREDICTOR
    PREDICTOR = Predictor(
        json.loads(model_json), json.loads(library_json), json.loads(holdout_json)
    )
    return len(PREDICTOR.lib)


def run(params_json):
    return PREDICTOR.run(json.loads(params_json))
`;

// --------------------------------------------------------------------- helpers
const fmtMg = (v) => {
  if (!isFinite(v)) return "—";
  if (v >= 1000) return v.toExponential(2);
  if (v >= 1) return v.toFixed(2);
  if (v >= 0.01) return v.toFixed(3);
  return v.toExponential(2);
};

const pct = (v) => (v == null ? "—" : (v * 100).toFixed(1) + "%");

// Table call pill. A call inside the model's average error keeps its word but is
// stamped as too close to call, matching the main verdict.
const callPill = (r) =>
  el(
    "span",
    { class: "pill " + (r.borderline ? "borderline" : r.toxic ? "toxic" : "safe") },
    r.toxic ? "Toxic" : "Not toxic",
    r.borderline ? el("span", { class: "pill-note" }, " · too close") : null
  );

function el(tag, attrs = {}, ...children) {
  const node = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (k === "class") node.className = v;
    else if (k === "html") node.innerHTML = v;
    else if (k.startsWith("on")) node.addEventListener(k.slice(2), v);
    else if (v !== null && v !== undefined) node.setAttribute(k, v);
  }
  for (const c of children.flat()) {
    if (c == null) continue;
    node.append(typeof c === "string" ? document.createTextNode(c) : c);
  }
  return node;
}

// ------------------------------------------------------------------ UI scaffold
function buildUI(mount, meta) {
  const option = (value, label, selected) =>
    el("option", { value, selected: selected ? "selected" : null }, label);

  const commonSelect = el("select", { id: "tox-common" });
  const chemSelect = el("select", { id: "tox-chem" });
  const search = el("input", {
    id: "tox-search",
    type: "search",
    placeholder: "Filter chemicals…",
    "aria-label": "Filter chemicals",
  });

  const durations = meta.durations.map((d) =>
    option(d, `${d} h`, d === 96)
  );

  const field = (labelText, control, hint, wide) =>
    el(
      "label",
      { class: wide ? "field wide" : "field" },
      el("span", {}, labelText),
      control,
      typeof hint === "string" ? el("small", {}, hint) : hint || null
    );

  const controls = el(
    "div",
    { class: "toolbar" },
    field(
      "Chemical",
      commonSelect,
      el("small", { id: "tox-common-hint" }),
      true
    ),
    el(
      "details",
      { class: "advanced", id: "tox-advanced" },
      el(
        "summary",
        {},
        el("span", { class: "advanced-title" }, "Advanced settings"),
        el("span", { class: "advanced-summary", id: "tox-advanced-summary" })
      ),
      el(
        "div",
        { class: "advanced-body" },
    field("Any chemical in the dataset", chemSelect, el("small", { id: "tox-chem-count" }), true),
    field("Filter by name or CAS", search),
    field(
      "Exposure duration",
      el("select", { id: "tox-duration" }, durations),
      "How long the fish were exposed"
    ),
    field(
      "Exposure type",
      el(
        "select",
        { id: "tox-exposure" },
        meta.categorical_options.test_exposure_type.map((v) =>
          option(v, EXPOSURE_LABELS[v] || v, v === "S")
        )
      )
    ),
    field(
      "Concentration basis",
      el(
        "select",
        { id: "tox-conc" },
        meta.categorical_options.result_conc1_type.map((v) =>
          option(v, CONC_LABELS[v] || v, v === "A")
        )
      )
    ),
    field(
      "Test medium",
      el(
        "select",
        { id: "tox-media" },
        meta.categorical_options.test_media_type.map((v) =>
          option(v, MEDIA_LABELS[v] || v, v === "FW")
        )
      )
    ),
    field(
      "Threshold basis",
      el(
        "select",
        { id: "tox-basis" },
        option("molar", "Molar — fixed log10 mol/L", true),
        option("mass", "Mass — ADORE's mg/L bands")
      ),
      "Molar is one line for every chemical; mass shifts with molar mass."
    ),
    field(
      "Toxic at or below (log10 mol/L)",
      el("input", {
        id: "tox-cutoff",
        type: "range",
        min: THRESHOLD_MIN,
        max: THRESHOLD_MAX,
        step: "0.01",
        value: meta.adore_match.threshold,
      }),
      el("small", { id: "tox-cutoff-readout" }),
      true
    ),
    el(
      "label",
      { class: "field", id: "tox-mass-field", style: "display:none" },
      el("span", {}, "Toxic at or below (mg/L)"),
      el(
        "select",
        { id: "tox-cutoff-mg" },
        MASS_CUTOFFS.map((c) => option(c.mg, c.label, c.mg === 1))
      ),
      el("small", {}, "Converted per chemical using its molar mass.")
    )
      )
    )
  );

  mount.replaceChildren(
    el(
      "section",
      { class: "panel", id: "tox-panel" },
      el("div", { class: "label" }, "TRY THE MODEL"),
      el("h2", {}, "Pick a chemical. Get a call."),
      el(
        "p",
        { class: "muted" },
        `The model runs in your browser on ${meta.n_chemicals} chemicals from the ADORE fish-mortality data. ` +
          `It predicts the concentration that kills half the fish (LC50) and calls it toxic if that is at or below your threshold.`
      ),
      controls,
      el(
        "div",
        { class: "verdict loading", id: "tox-verdict" },
        el("p", { class: "verdict-call", id: "tox-call" }, "Loading Python…"),
        el(
          "p",
          { class: "verdict-sub", id: "tox-sub" },
          "Fetching Pyodide and NumPy from the CDN. This takes a few seconds the first time."
        ),
        el("progress", { id: "tox-progress" })
      ),
      el("div", { class: "readouts", id: "tox-readouts" }),
      el(
        "div",
        {},
        el("div", { class: "scale", id: "tox-scale" }, el("div", {
          class: "scale-marker",
          id: "tox-marker",
          "data-tag": "",
        })),
        el(
          "div",
          { class: "scale-ticks" },
          ["0.0001", "0.01", "1", "100", "10 000 mg/L"].map((t) => el("span", {}, t))
        ),
        el(
          "div",
          { class: "scale-dir", "aria-hidden": "true" },
          el("span", {}, "← more toxic"),
          el("span", {}, "less toxic →")
        ),
        el(
          "small",
          {},
          `The dot is the predicted LC50 and the bar spans the model's average error (±${meta.metrics.mae.toFixed(2)} log units). ` +
            "If the bar crosses the dashed threshold, the call is too close to call."
        )
      ),
      el("div", { id: "tox-detail" })
    ),
    el(
      "section",
      { class: "panel", id: "tox-accuracy" },
      el("div", { class: "label" }, "HOW OFTEN IS THE CALL RIGHT?"),
      el("h2", {}, "Scored on data the model never saw"),
      el(
        "p",
        { class: "muted" },
        "Your threshold, applied to tests the model never saw during training. " +
          "These numbers show what the verdict above is actually worth."
      ),
      el("div", { class: "readouts", id: "tox-scores" }),
      el("div", { id: "tox-confusion" })
    ),
    el("div", { id: "tox-notebook" }),
    el(
      "section",
      { class: "panel", id: "tox-library" },
      el("div", { class: "label" }, "SCREEN THE WHOLE LIBRARY"),
      el("h2", {}, "Most toxic chemicals under these conditions"),
      el(
        "p",
        { class: "muted" },
        "Every chemical in the library, re-scored with the test conditions you chose."
      ),
      el("p", { id: "tox-screen-summary", class: "pending" }),
      el("div", { id: "tox-top" })
    )
  );

  return { chemSelect, commonSelect, search };
}

// ----------------------------------------------------------------- render logic
function renderVerdict(data, mae) {
  const s = data.selected;
  const verdict = document.getElementById("tox-verdict");
  const call = document.getElementById("tox-call");
  const sub = document.getElementById("tox-sub");
  const progress = document.getElementById("tox-progress");
  if (progress) progress.remove();

  const state = s.borderline ? "borderline" : s.toxic ? "toxic" : "safe";
  verdict.className = "verdict " + state;
  let stamp = document.getElementById("tox-stamp");
  if (!stamp) {
    stamp = el("p", { class: "verdict-stamp", id: "tox-stamp" });
    verdict.prepend(stamp);
  }
  stamp.textContent = s.borderline ? "Too close to call" : "Clear of the error band";
  call.textContent = s.toxic ? "TOXIC" : "NOT TOXIC";

  const margin = Math.abs(s.margin).toFixed(2);
  sub.textContent = s.borderline
    ? `Called ${s.toxic ? "toxic" : "not toxic"}, but only by ${margin} log units — ` +
      `inside the model's average error of 0.74, so treat this one as too close to call.`
    : `Predicted ${s.log.toFixed(2)} is ${s.toxic ? "at or below" : "above"} the ` +
      `threshold of ${s.cutoff.toFixed(2)} log10 mol/L, by ${margin} log units ` +
      `(${(10 ** Math.abs(s.margin)).toFixed(1)}× in concentration).`;

  const readouts = [
    ["Predicted LC50", s.log.toFixed(2), "log10 mol/L"],
    [
      "Threshold",
      s.cutoff.toFixed(2),
      s.basis === "mass"
        ? `= ${fmtMg(s.cutoff_mg)} mg/L for this mass`
        : "toxic at or below",
    ],
    ["Same LC50 in mass", fmtMg(s.mg), bandFor(s.mg)],
    [
      "Measured LC50",
      s.obs_log == null ? "not tested" : s.obs_log.toFixed(2),
      s.obs_log == null ? "no lab value" : `log10 mol/L, median of ${s.n_obs}`,
    ],
    ["logP", s.clogp == null ? "—" : s.clogp.toFixed(2), "RDKit cLogP"],
    [
      "Rank in library",
      `${s.rank} / ${s.n_chem}`,
      s.rank <= s.n_chem * 0.1 ? "most toxic 10%" : "by predicted LC50",
    ],
  ];

  document.getElementById("tox-readouts").replaceChildren(
    ...readouts.map(([k, v, u]) =>
      el(
        "div",
        { class: "readout" },
        el("div", { class: "k" }, k),
        el("div", { class: "v" }, v),
        el("div", { class: "u" }, u)
      )
    )
  );

  // marker on the log scale: 1e-4 .. 1e4 mg/L
  const logMg = Math.log10(Math.max(s.mg, 1e-9));
  const position = Math.min(100, Math.max(0, ((logMg + 4) / 8) * 100));
  const marker = document.getElementById("tox-marker");
  marker.style.left = position + "%";
  marker.dataset.tag = `${fmtMg(s.mg)} mg/L`;

  // The same axis carries the error bar (±MAE, in the same log units) and the
  // threshold, shifted from log10 mol/L onto log10 mg/L for this chemical.
  const toPct = (lm) => Math.min(100, Math.max(0, ((lm + 4) / 8) * 100)) + "%";
  const shift = logMg - s.log;
  const scale = document.getElementById("tox-scale");
  scale.dataset.state = state;
  scale.style.setProperty("--pos", position + "%");
  scale.style.setProperty("--lo", toPct(logMg - mae));
  scale.style.setProperty("--hi", toPct(logMg + mae));
  scale.style.setProperty("--cut", toPct(s.cutoff + shift));

  // observed-vs-predicted and duration sweep
  const obs = s.obs_log == null
    ? el(
        "p",
        { class: "muted" },
        "No measured LC50 for this chemical in the dataset to compare against."
      )
    : el(
        "p",
        { class: "muted" },
        `Measured in the data: median LC50 ${s.obs_log.toFixed(2)} log10 mol/L ` +
          `(${fmtMg(s.obs_mg)} mg/L) across ${s.n_obs} test${
            s.n_obs === 1 ? "" : "s"
          } — the data says ${s.obs_toxic ? "toxic" : "not toxic"}, the model says ` +
          `${s.toxic ? "toxic" : "not toxic"}. ` +
          (s.obs_toxic === s.toxic ? "They agree." : "They disagree here.")
      );

  const sweepTable = el(
    "table",
    {},
    el(
      "thead",
      {},
      el(
        "tr",
        {},
        el("th", {}, "Duration"),
        el("th", { class: "num" }, "LC50 (mg/L)"),
        el("th", { class: "num" }, "log10 mol/L"),
        el("th", {}, "Call")
      )
    ),
    el(
      "tbody",
      {},
      data.sweep.map((r) =>
        el(
          "tr",
          { class: r.duration === Number(document.getElementById("tox-duration").value) ? "is-selected" : null },
          el("td", {}, `${r.duration} h`),
          el("td", { class: "num" }, fmtMg(r.mg)),
          el("td", { class: "num" }, r.log.toFixed(2)),
          el(
            "td",
            {},
            callPill(r)
          )
        )
      )
    )
  );

  document.getElementById("tox-detail").replaceChildren(
    el("h3", { style: "font-size:15px;margin:18px 0 0" }, s.name),
    el(
      "p",
      { class: "muted" },
      `CAS ${s.cas} · ${s.dtxsid} · ${s.fp_bits_on} MACCS structural bits set`
    ),
    obs,
    el("div", { class: "label", style: "margin-top:14px" }, "SAME CHEMICAL, EVERY DURATION"),
    sweepTable
  );
}

function renderScores(data) {
  const h = data.holdout;
  const scores = [
    ["Correct calls", pct(h.accuracy), `${h.tp + h.tn} of ${h.n} held-out tests`],
    ["Catches real toxics", pct(h.sensitivity), `${h.tp} of ${h.tp + h.fn}`],
    ["Clears real non-toxics", pct(h.specificity), `${h.tn} of ${h.tn + h.fp}`],
    ["Toxic in the holdout", pct(h.share_toxic), "at this threshold"],
    [
      "Tracks ADORE's label",
      pct(h.adore_agreement),
      "vs its 1 mg/L binary column",
    ],
  ];
  document.getElementById("tox-scores").replaceChildren(
    ...scores.map(([k, v, u]) =>
      el(
        "div",
        { class: "readout" },
        el("div", { class: "k" }, k),
        el("div", { class: "v" }, v),
        el("div", { class: "u" }, u)
      )
    )
  );

  document.getElementById("tox-confusion").replaceChildren(
    el(
      "table",
      {},
      el(
        "thead",
        {},
        el(
          "tr",
          {},
          el("th", {}, ""),
          el("th", { class: "num" }, "Model: toxic"),
          el("th", { class: "num" }, "Model: not toxic")
        )
      ),
      el(
        "tbody",
        {},
        el(
          "tr",
          {},
          el("td", {}, "Data: toxic"),
          el("td", { class: "num" }, h.tp),
          el("td", { class: "num" }, `${h.fn} missed`)
        ),
        el(
          "tr",
          {},
          el("td", {}, "Data: not toxic"),
          el("td", { class: "num" }, `${h.fp} false alarms`),
          el("td", { class: "num" }, h.tn)
        )
      )
    ),
    el(
      "small",
      {},
      "Missed toxics are the costly error: chemicals the model clears that lab measurements call lethal."
    )
  );
}

function renderScreen(data, onPick) {
  const s = data.screen;
  const basis = document.getElementById("tox-basis").value;
  const where =
    basis === "mass"
      ? `${document.getElementById("tox-cutoff-mg").value} mg/L`
      : `${Number(document.getElementById("tox-cutoff").value).toFixed(2)} log10 mol/L`;
  document.getElementById("tox-screen-summary").textContent =
    `${s.n_toxic} of ${s.n} chemicals (${((s.n_toxic / s.n) * 100).toFixed(0)}%) ` +
    `come out toxic at a threshold of ${where} under these conditions. ` +
    `Median predicted LC50: ${fmtMg(s.median_mg)} mg/L.`;

  document.getElementById("tox-top").replaceChildren(
    el(
      "table",
      {},
      el(
        "thead",
        {},
        el(
          "tr",
          {},
          el("th", {}, "#"),
          el("th", {}, "Chemical"),
          el("th", { class: "num" }, "log10 mol/L"),
          el("th", { class: "num" }, "mg/L"),
          el("th", {}, "Call")
        )
      ),
      el(
        "tbody",
        {},
        s.top.map((r, idx) =>
          el(
            "tr",
            { class: r.selected ? "is-selected" : null },
            el("td", {}, String(idx + 1)),
            el(
              "td",
              {},
              el(
                "a",
                {
                  href: "#tox-panel",
                  onclick: (e) => {
                    e.preventDefault();
                    onPick(r.cas);
                  },
                },
                r.name
              )
            ),
            el("td", { class: "num" }, r.log.toFixed(2)),
            el("td", { class: "num" }, fmtMg(r.mg)),
            el(
              "td",
              {},
              callPill(r)
            )
          )
        )
      )
    )
  );
}

// --------------------------------------- panels built from the notebook's CSVs
function renderNotebook(nb) {
  if (!nb) return;
  const mount = document.getElementById("tox-notebook");
  const shipped = nb.shipped;

  const comparison = el(
    "table",
    {},
    el(
      "thead",
      {},
      el(
        "tr",
        {},
        el("th", {}, "Model"),
        el("th", { class: "num" }, "RMSE"),
        el("th", { class: "num" }, "MAE"),
        el("th", { class: "num" }, "R²")
      )
    ),
    el(
      "tbody",
      {},
      [
        ...nb.model_comparison.map((m) => ({ ...m, shipped: false })),
        { ...shipped, shipped: true },
      ]
        .sort((a, b) => a.rmse - b.rmse)
        .map((m) =>
          el(
            "tr",
            { class: m.shipped ? "is-selected" : null },
            el("td", {}, m.shipped ? `${m.model} — runs on this page` : m.model),
            el("td", { class: "num" }, m.rmse.toFixed(3)),
            el("td", { class: "num" }, m.mae.toFixed(3)),
            el("td", { class: "num" }, m.r2.toFixed(3))
          )
        )
    )
  );

  const tuning = el(
    "table",
    {},
    el(
      "thead",
      {},
      el(
        "tr",
        {},
        el("th", {}, "Model"),
        el("th", { class: "num" }, "CV RMSE"),
        el("th", {}, "Best parameters")
      )
    ),
    el(
      "tbody",
      {},
      nb.grid_results.map((g) =>
        el(
          "tr",
          {},
          el("td", {}, g.model),
          el("td", { class: "num" }, g.cv_rmse.toFixed(3)),
          el("td", {}, el("small", { style: "margin:0" }, g.params))
        )
      )
    )
  );

  const speciesTable = el(
    "table",
    {},
    el(
      "thead",
      {},
      el(
        "tr",
        {},
        el("th", {}, "Species"),
        el("th", { class: "num" }, "Mean MAE"),
        el("th", { class: "num" }, "Tests")
      )
    ),
    el(
      "tbody",
      {},
      nb.species_errors.map((s) =>
        el(
          "tr",
          {},
          el("td", {}, el("em", {}, s.species)),
          el("td", { class: "num" }, s.mae.toFixed(2)),
          el("td", { class: "num" }, s.count)
        )
      )
    )
  );

  mount.replaceChildren(
    el(
      "section",
      { class: "panel", id: "tox-models" },
      el("div", { class: "label" }, "WHY THIS MODEL"),
      el("h2", {}, "The nine models from the notebook"),
      el(
        "p",
        { class: "muted" },
        "Nine models from src/model_comparison.csv, all fitted with default settings on the same split. " +
          "The highlighted row is the tuned gradient boosting this page runs, which is why it beats its own untuned entry."
      ),
      comparison,
      el("div", { class: "label", style: "margin-top:18px" }, "GRID SEARCH (src/grid_results.csv)"),
      tuning,
      el(
        "small",
        {},
        "The untuned table crowns SVR while the tuned grid search puts Random Forest first. " +
          "Gradient boosting ships here because its 200 shallow trees fit in 158 KB and re-run exactly in the browser."
      )
    ),
    el(
      "section",
      { class: "panel", id: "tox-species" },
      el("div", { class: "label" }, "WHERE IT FAILS"),
      el("h2", {}, "The species the model gets wrong"),
      el(
        "p",
        { class: "muted" },
        "Average error per species across all nine models, from src/species_error_summary.csv (species with at least 5 tests). " +
          "Species is not a model input, so a call for the grunion at the top is typically off by about 100×."
      ),
      speciesTable,
      el(
        "small",
        {},
        "Mean MAE is in log10 units: 1.96 means a typical miss of about 90× in concentration."
      )
    )
  );
}

// Header status pill (present on the page shells; harmless when absent).
function setStatus(state, text) {
  const pill = document.getElementById("tox-status");
  if (!pill) return;
  pill.dataset.state = state;
  pill.textContent = text;
}

// ------------------------------------------------------------------- bootstrap
async function main() {
  const mount = document.getElementById("tox-app");
  if (!mount) return;

  let meta, modelText, libraryText, holdoutText, library, notebookData;
  try {
    const [metaRes, modelRes, libRes, holdRes, nbRes] = await Promise.all([
      fetch(DATA_BASE + "meta.json"),
      fetch(DATA_BASE + "model.json"),
      fetch(DATA_BASE + "chemicals.json"),
      fetch(DATA_BASE + "holdout.json"),
      fetch(DATA_BASE + "notebook.json").catch(() => null),
    ]);
    meta = await metaRes.json();
    modelText = await modelRes.text();
    libraryText = await libRes.text();
    holdoutText = await holdRes.text();
    library = JSON.parse(libraryText);
    notebookData = nbRes && nbRes.ok ? await nbRes.json() : null;
  } catch (err) {
    mount.replaceChildren(
      el(
        "section",
        { class: "panel" },
        el("h2", {}, "Could not load the model files"),
        el(
          "p",
          { class: "muted" },
          "The page needs app/data/*.json next to it, served over http. " +
            "Opening the file directly from disk will not work — run a local " +
            "server (python3 -m http.server) from the app folder."
        ),
        el("pre", {}, String(err))
      )
    );
    setStatus("error", "Model files not found");
    return;
  }

  const { chemSelect, commonSelect, search } = buildUI(mount, meta);
  renderNotebook(notebookData);
  if (!notebookData) {
    document.querySelectorAll("[data-needs-notebook]").forEach((n) => (n.hidden = true));
  }

  // Populate the chemical dropdown. The list is capped so the <select> stays
  // usable; the current pick is always kept in it so a filter cannot orphan it.
  const sorted = [...library].sort((a, b) => a.name.localeCompare(b.name));
  const LIST_CAP = 400;
  const byCas = new Map(sorted.map((c) => [c.cas, c]));

  // A recognisable default if present, otherwise the most-tested chemical.
  const preferred = byCas.get(DEFAULT_CHEMICAL);
  let selectedCas = (
    preferred || [...sorted].sort((a, b) => b.n_obs - a.n_obs)[0]
  ).cas;

  // Basic picker: the everyday list, plus an "other" entry for whatever was
  // chosen from the full list in Advanced settings.
  const commonCas = new Set();
  const commonHint = new Map();
  const commonGroups = COMMON_CHEMICALS.map((g) =>
    el(
      "optgroup",
      { label: g.group },
      g.items
        .filter((it) => byCas.has(it.cas))
        .map((it) => {
          commonCas.add(it.cas);
          commonHint.set(it.cas, it.hint);
          return el("option", { value: it.cas }, `${it.label || byCas.get(it.cas).name} — ${it.hint}`);
        })
    )
  );
  const otherOption = el("option", { value: "", hidden: "" });
  commonSelect.replaceChildren(...commonGroups, otherOption);

  function syncCommon() {
    const hint = document.getElementById("tox-common-hint");
    if (hint) {
      const h = commonHint.get(selectedCas);
      hint.textContent = h
        ? h.charAt(0).toUpperCase() + h.slice(1) + "."
        : `One of the ${sorted.length} chemicals in the lab data.`;
    }
    if (commonCas.has(selectedCas)) {
      otherOption.hidden = true;
      commonSelect.value = selectedCas;
    } else {
      const c = byCas.get(selectedCas);
      otherOption.value = selectedCas;
      otherOption.textContent = `${c ? c.name : selectedCas} — from the full list`;
      otherOption.hidden = false;
      commonSelect.value = selectedCas;
    }
  }

  function fillOptions(filter) {
    const needle = filter.trim().toLowerCase();
    const matches = needle
      ? sorted.filter(
          (c) => c.name.toLowerCase().includes(needle) || c.cas.includes(needle)
        )
      : sorted;

    let shown = matches.slice(0, LIST_CAP);
    if (selectedCas && !shown.some((c) => c.cas === selectedCas)) {
      const current = byCas.get(selectedCas);
      if (current) shown = [current, ...shown];
    }

    chemSelect.replaceChildren(
      ...shown.map((c) =>
        el(
          "option",
          { value: c.cas },
          `${c.name} — ${c.n_obs} test${c.n_obs === 1 ? "" : "s"}`
        )
      )
    );
    if (selectedCas) chemSelect.value = selectedCas;

    const count = document.getElementById("tox-chem-count");
    if (count) {
      count.textContent = needle
        ? `${matches.length} match${matches.length === 1 ? "" : "es"}` +
          (matches.length > LIST_CAP ? `, first ${LIST_CAP} listed` : "")
        : `${sorted.length} chemicals, first ${LIST_CAP} listed — type to filter`;
    }
    return matches;
  }
  fillOptions("");
  syncCommon();

  // Pyodide
  const pyodide = await loadPyodide({
    indexURL: `https://cdn.jsdelivr.net/pyodide/v${PYODIDE_VERSION}/full/`,
  });
  await pyodide.loadPackage("numpy");
  pyodide.runPython(PYTHON_SOURCE);
  const build = pyodide.globals.get("build");
  build(modelText, libraryText, holdoutText);
  build.destroy();
  const runPy = pyodide.globals.get("run");

  function basisMode() {
    return document.getElementById("tox-basis").value;
  }

  function syncBasisControls() {
    const mass = basisMode() === "mass";
    document.getElementById("tox-mass-field").style.display = mass ? "" : "none";
    document.getElementById("tox-cutoff").closest(".field").style.display = mass
      ? "none"
      : "";
  }

  function updateThresholdReadout() {
    const x = Number(document.getElementById("tox-cutoff").value);
    const micromolar = 10 ** x * 1e6;
    const readout = document.getElementById("tox-cutoff-readout");
    const isDefault = Math.abs(x - meta.adore_match.threshold) < 0.005;
    readout.textContent =
      `${x.toFixed(2)} = ${micromolar < 0.01 ? micromolar.toExponential(1) : micromolar.toPrecision(3)} µmol/L; lower is stricter. ` +
      (isDefault
        ? `This default best matches ADORE's own 1 mg/L label ` +
          `(${(meta.adore_match.agreement * 100).toFixed(1)}% of ${meta.adore_match.n.toLocaleString()} rows).`
        : `ADORE's own label is closest to ${meta.adore_match.threshold.toFixed(2)}.`);
  }

  // One line on the closed Advanced bar, so the defaults are never hidden.
  function renderAdvancedSummary() {
    const out = document.getElementById("tox-advanced-summary");
    if (!out) return;
    const pick = (id) => {
      const sel = document.getElementById(id);
      return sel.options[sel.selectedIndex].textContent.split(" — ")[0];
    };
    const threshold =
      basisMode() === "mass"
        ? `toxic at or below ${document.getElementById("tox-cutoff-mg").value} mg/L`
        : `toxic at or below ${Number(document.getElementById("tox-cutoff").value).toFixed(2)} log10 mol/L`;
    out.textContent = [
      `${document.getElementById("tox-duration").value} h`,
      pick("tox-exposure").toLowerCase(),
      pick("tox-media").toLowerCase(),
      threshold,
    ].join(" · ");
  }

  let busy = false;
  function update() {
    if (busy) return;
    busy = true;
    try {
      updateThresholdReadout();
      const params = {
        cas: selectedCas,
        duration: Number(document.getElementById("tox-duration").value),
        exposure: document.getElementById("tox-exposure").value,
        conc_type: document.getElementById("tox-conc").value,
        media: document.getElementById("tox-media").value,
        basis: basisMode(),
        cutoff: Number(document.getElementById("tox-cutoff").value),
        cutoff_mg: Number(document.getElementById("tox-cutoff-mg").value),
        durations: meta.durations,
        mae: meta.metrics.mae,
      };
      if (!params.cas) return;
      const data = JSON.parse(runPy(JSON.stringify(params)));
      renderVerdict(data, params.mae);
      renderScores(data);
      renderScreen(data, (cas) => {
        selectedCas = cas;
        search.value = "";
        fillOptions("");
        syncCommon();
        update();
      });
      renderAdvancedSummary();
    } finally {
      busy = false;
    }
  }

  ["tox-duration", "tox-exposure", "tox-conc", "tox-media", "tox-cutoff-mg"].forEach(
    (id) => document.getElementById(id).addEventListener("change", update)
  );
  document.getElementById("tox-basis").addEventListener("change", () => {
    syncBasisControls();
    update();
  });
  syncBasisControls();

  // The slider fires continuously; keep the readout live but debounce the model.
  const cutoffInput = document.getElementById("tox-cutoff");
  let sliderTimer = null;
  cutoffInput.addEventListener("input", () => {
    updateThresholdReadout();
    clearTimeout(sliderTimer);
    sliderTimer = setTimeout(update, 80);
  });
  chemSelect.addEventListener("change", () => {
    if (chemSelect.value) selectedCas = chemSelect.value;
    syncCommon();
    update();
  });
  commonSelect.addEventListener("change", () => {
    if (!commonSelect.value) return;
    selectedCas = commonSelect.value;
    search.value = "";
    fillOptions("");
    syncCommon();
    update();
  });
  search.addEventListener("input", () => {
    const matches = fillOptions(search.value);
    // Jump straight to it when the filter leaves exactly one chemical.
    if (matches.length === 1 && matches[0].cas !== selectedCas) {
      selectedCas = matches[0].cas;
      fillOptions(search.value);
      syncCommon();
    }
    update();
  });

  update();
  setStatus("ready", "Model ready · runs in your browser");
  window.TOX_READY = true;
}

main();
