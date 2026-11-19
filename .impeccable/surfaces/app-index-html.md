---
version: 1
slug: "app-index-html"
primary_target: "app/index.html"
related_targets: ["app/toxicity-explorer.qmd"]
---

# Fish Toxicity Explorer: main page

Scope: app/index.html and app/toxicity-explorer.qmd (same CSS and JS). Mode: Operate.
Audience and job: general public and students pick a chemical and conditions, read a toxic / not-toxic call, and learn how far to trust it.
Constraints: preserve every scientific explanation, citation, JS behaviour, the model and Pyodide. The Quarto render must keep working.
Memorable moment: the verdict drawn as a point with its ±MAE error bar against the threshold line.

## Direction contract

THESIS: every result is a lettered figure panel with a legend, and every prediction carries its error bar. This refuses the KPI-card dashboard and the decorative gradient gauge.

OWN-WORLD: a figure-blue (#0A4F8A) header band and section nav on a cool #F2F5F7 ground. White panels with hairline #D5DDE3 rules, each tagged by a square blue panel-letter tab (a–e). Okabe–Ito series: vermilion = toxic, bluish green = not toxic, orange = too close to call, blue = model. Atkinson Hyperlegible Next at one body size. Legends start "Fig. x |".

STORY: the visitor sets up a test, sees the call with its uncertainty drawn, checks how often the model is right on unseen data, compares models, screens the library, and reads the limits.

FIRST VIEWPORT: blue band (52px question, subline, model status pill), then a sticky section nav. Below that, a 400px controls column on the left and panel a on the right: a 44px call word with a state chip, the error-bar axis plot, a Fig. a legend and a four-up readout row.

FORM: Journal Figure Plates, #7 of the grounded list, the assigned roll. seed:cbd2c0b33ea2563a. Raises: every mark is data (Ikeda); one size and a 64ch measure (acetate manual); nothing labelled twice (Saville); states stamp, never vanish (ticket wallet); dashboard density (Japanese high-density).

FINISH: unreviewed and undocumented is unfinished; this build ends with the finish review, the verdict, DESIGN.md, and every shipping raster carrying its provenance
