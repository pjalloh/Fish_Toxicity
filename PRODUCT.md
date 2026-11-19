# Product

<!-- impeccable:product-schema 1 -->

## Platform

web

## Users

General public and students: curious non-specialists who want to learn what a fish-toxicity model can and cannot tell them. They arrive without ecotoxicology training, pick a chemical, and read the call. Many will not know what LC50, log10 mol/L or MACCS bits mean before they start.

## Product Purpose

The Fish Toxicity Explorer is an in-browser demo of a regression model trained on the ADORE t-F2F fish acute mortality benchmark. You pick a chemical from the dataset and set the test conditions, and the page predicts the LC50 and calls it toxic or not toxic against a threshold you set.

Success is **calibrated trust**: visitors leave with a verdict and an accurate sense of how far to trust it. That means the model's error (MAE 0.74 log units, about 5.5× in concentration), the "too close to call" band, held-out accuracy, and what the model ignores (species) all have to stay visible.

## Positioning

The model runs as real Python (NumPy in Pyodide) entirely in the browser, with no server. Every number is traceable to the ADORE paper, Gasser et al. (2024) and Lou et al. (2025), and the export is checked against scikit-learn to within 1e-6. The page states its limits instead of hiding them.

## Operating Context

- Opened from a static host or `python3 -m http.server 8765 --directory app`. It fetches JSON, so it must be served over http.
- Two front doors share one CSS file and one JS file: `app/index.html` (plain HTML) and `app/toxicity-explorer.qmd` (Quarto, rendered with the course material).
- Pyodide takes a while to load on first visit, so the loading state is part of the experience.

## Capabilities and Constraints

- Only chemicals already in the dataset can be chosen (1,905). Fingerprints cannot be computed in the browser.
- The threshold can be set on the molar scale (slider, default −5.43 log10 mol/L) or the mass scale (ADORE mg/L bands, converted per chemical).
- Panels: verdict + readouts + scale, held-out accuracy and confusion matrix, notebook model-comparison/species tables, a library screen of the most toxic chemicals, plus Limits and Sources & method.
- **The Quarto version must keep working.** Any markup change in `index.html` has to be mirrored in `toxicity-explorer.qmd`, and the shared CSS must render correctly under Quarto's `theme: none`.
- Scientific explanations, citations, JavaScript behaviour, model predictions and the Pyodide integration must be preserved unchanged.
- Terminology: "toxic / not toxic", "too close to call", `result_conc1_mean_mol_log`, t-F2F, LC50.

## Brand Commitments

Name: "Fish Toxicity Explorer". Headline question: "Is it toxic to fish?" Voice: plain, direct and candid about limits. No other binding brand assets.

## Evidence on Hand

- Test-set metrics: RMSE 0.990, MAE 0.742, R² 0.682. 78.7% correct toxic/not-toxic calls at 1 mg/L.
- `app/data/*.json`: model, chemicals, holdout predictions, meta, notebook tables.
- Literature: Schür et al. 2023 (*Sci Data* 10:718), Gasser et al. 2024 (*Env Sci: Advances*), Lou et al. 2025 (*ACS Omega* 10:37549).
- No user testimonials, press or imagery exist. Do not fabricate any.

## Product Principles

1. **Uncertainty is part of the answer.** Never show a verdict without its error context.
2. **Explain before you assume.** Write for a curious non-specialist, and keep the technical detail one step away rather than deleted.
3. **Show the work.** Sources, method and held-out scoring stay first-class content.
4. **It's a learning tool, not a safety assessment.** Never imply regulatory authority.

## Accessibility & Inclusion

No product-specific standard was set beyond general good practice. Toxic/safe states must not rely on colour alone, since the audience is general public.
