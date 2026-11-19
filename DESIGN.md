---
name: Fish Toxicity Explorer
description: Journal figure plates for a fish-toxicity model; every call is drawn with its error bar.
colors:
  figure-blue: "#0a4f8a"
  figure-blue-deep: "#073a66"
  figure-tint: "#e3eef8"
  figure-on: "#d6e5f2"
  ground: "#f2f5f7"
  sheet: "#ffffff"
  layer: "#eaf0f4"
  ink: "#14202b"
  muted: "#4f5d6a"
  rule: "#d5dde3"
  rule-strong: "#7a8794"
  toxic-vermilion: "#d55e00"
  toxic-ink: "#b34700"
  toxic-wash: "#fcede3"
  safe-green: "#009e73"
  safe-ink: "#00704f"
  safe-wash: "#e2f4ee"
  edge-orange: "#e69f00"
  edge-ink: "#8a5a00"
  edge-wash: "#fdf2dc"
typography:
  display:
    fontFamily: "Atkinson Hyperlegible Next, Atkinson Hyperlegible, system-ui, -apple-system, Segoe UI, sans-serif"
    fontSize: "3.25rem"
    fontWeight: 800
    lineHeight: 1.02
    letterSpacing: "-0.02em"
  verdict:
    fontFamily: "Atkinson Hyperlegible Next, Atkinson Hyperlegible, system-ui, sans-serif"
    fontSize: "2.75rem"
    fontWeight: 800
    lineHeight: 1.05
    letterSpacing: "-0.01em"
  headline:
    fontFamily: "Atkinson Hyperlegible Next, Atkinson Hyperlegible, system-ui, sans-serif"
    fontSize: "1.375rem"
    fontWeight: 800
    lineHeight: 1.25
    letterSpacing: "-0.01em"
  readout-value:
    fontFamily: "Atkinson Hyperlegible Next, Atkinson Hyperlegible, system-ui, sans-serif"
    fontSize: "1.5rem"
    fontWeight: 800
    lineHeight: 1.25
    letterSpacing: "-0.01em"
    fontFeature: "tnum"
  title:
    fontFamily: "Atkinson Hyperlegible Next, Atkinson Hyperlegible, system-ui, sans-serif"
    fontSize: "1.0625rem"
    fontWeight: 700
    lineHeight: 1.3
  body:
    fontFamily: "Atkinson Hyperlegible Next, Atkinson Hyperlegible, system-ui, -apple-system, Segoe UI, sans-serif"
    fontSize: "1rem"
    fontWeight: 400
    lineHeight: 1.55
  body-small:
    fontFamily: "Atkinson Hyperlegible Next, Atkinson Hyperlegible, system-ui, sans-serif"
    fontSize: "0.9375rem"
    fontWeight: 400
    lineHeight: 1.55
  label:
    fontFamily: "Atkinson Hyperlegible Next, Atkinson Hyperlegible, system-ui, sans-serif"
    fontSize: "0.8125rem"
    fontWeight: 700
    lineHeight: 1.4
  code:
    fontFamily: "ui-monospace, SF Mono, Menlo, Consolas, monospace"
    fontSize: "0.88em"
    fontWeight: 400
rounded:
  tick: "4px"
  tab: "6px"
  control: "8px"
  panel: "10px"
  pill: "999px"
spacing:
  xs: "8px"
  sm: "12px"
  md: "16px"
  lg: "24px"
  panel-x: "28px"
  gutter: "clamp(16px, 4vw, 56px)"
components:
  button:
    backgroundColor: "{colors.sheet}"
    textColor: "{colors.figure-blue}"
    rounded: "{rounded.control}"
    padding: "8px 14px"
    height: "40px"
  button-hover:
    backgroundColor: "{colors.figure-blue}"
    textColor: "{colors.sheet}"
  input:
    backgroundColor: "{colors.sheet}"
    textColor: "{colors.ink}"
    rounded: "{rounded.control}"
    padding: "9px 12px"
    height: "44px"
  panel:
    backgroundColor: "{colors.sheet}"
    rounded: "{rounded.panel}"
    padding: "24px 28px 26px"
  panel-letter:
    backgroundColor: "{colors.figure-blue}"
    textColor: "{colors.sheet}"
    rounded: "{rounded.tab}"
    size: "30px"
  controls-well:
    backgroundColor: "{colors.layer}"
    rounded: "{rounded.control}"
    padding: "20px"
  section-nav:
    backgroundColor: "{colors.figure-blue-deep}"
    textColor: "{colors.figure-on}"
    height: "48px"
  status-pill:
    backgroundColor: "{colors.figure-blue-deep}"
    textColor: "{colors.sheet}"
    rounded: "{rounded.pill}"
    padding: "7px 14px 7px 12px"
  verdict-toxic:
    backgroundColor: "{colors.toxic-wash}"
    textColor: "{colors.toxic-ink}"
    rounded: "{rounded.control}"
    padding: "14px 22px 16px"
  verdict-safe:
    backgroundColor: "{colors.safe-wash}"
    textColor: "{colors.safe-ink}"
    rounded: "{rounded.control}"
    padding: "14px 22px 16px"
  verdict-borderline:
    backgroundColor: "{colors.edge-wash}"
    textColor: "{colors.edge-ink}"
    rounded: "{rounded.control}"
    padding: "14px 22px 16px"
  call-pill-toxic:
    backgroundColor: "{colors.toxic-wash}"
    textColor: "{colors.toxic-ink}"
    rounded: "{rounded.pill}"
    padding: "2px 9px 2px 7px"
  call-pill-safe:
    backgroundColor: "{colors.safe-wash}"
    textColor: "{colors.safe-ink}"
    rounded: "{rounded.pill}"
    padding: "2px 9px 2px 7px"
  call-pill-borderline:
    backgroundColor: "{colors.edge-wash}"
    textColor: "{colors.edge-ink}"
    rounded: "{rounded.pill}"
    padding: "2px 9px 2px 7px"
  table-header:
    backgroundColor: "{colors.ground}"
    textColor: "{colors.muted}"
    typography: "{typography.label}"
    padding: "8px 10px"
---

# Design System: Fish Toxicity Explorer

## Overview

**Creative North Star: "The Journal Figure Plate"**

The page reads like a set of plates from a scientific paper. Each result sits on a white sheet tagged with a square blue panel letter (a to e), carries a legend that begins "Fig. x |", and draws its prediction as a point with an error bar on a real axis. The figure-blue header band and the deep-blue section nav frame everything; below them, a cool grey-blue ground holds the plates apart.

The density is dashboard-high but quiet. One typeface (Atkinson Hyperlegible Next) does all the work, weight carries hierarchy, and the colour that means something is reserved for data: the Okabe–Ito colour-blind-safe set assigns vermilion to toxic, bluish green to not toxic, orange to too close to call, and figure blue to the model and the interface. States are stamped, never hidden: a borderline call keeps its word and gains a "Too close to call" stamp.

The system refuses the KPI-card dashboard and the decorative gradient gauge. Numbers sit in ruled data rows, not floating cards, and the only drawn figure is a measurement.

**Key Characteristics:**
- Lettered white panels on a cool ground, hairline-ruled, gently rounded (10px).
- One sans family at weights 400 to 800; display and verdict at 800.
- Okabe–Ito state colours, each with an ink and a wash, always paired with a word and a shape.
- Every prediction is drawn with its ±MAE error bar against a dashed threshold.
- Readouts as a ruled grid with tabular figures.
- Flat by default; the only shadows are the sticky nav's lift and the prediction marker.

## Colors

A cool, clinical frame of figure blue and grey-blue paper, with colour-blind-safe state hues kept for data.

### Primary
- **Figure Blue** (`figure-blue`): the header band, panel-letter tabs, links, button outlines and fills on hover, focus rings, the slider accent, the model's own marks. It is the interface's voice and the colour of "the model".
- **Plate-Band Deep Blue** (`figure-blue-deep`): the sticky section nav and the model-status pill sitting on the band.
- **Figure Tint** (`figure-tint`): selected table rows and the library's pending/summary note.
- **On-Band Pale Blue** (`figure-on`): sublines and meta text on the blue band.

### Secondary (state series, Okabe–Ito)
- **Vermilion** (`toxic-vermilion`): the toxic mark on the scale figure. Text uses **Toxic Ink** (`toxic-ink`) on **Toxic Wash** (`toxic-wash`).
- **Bluish Green** (`safe-green`): the not-toxic mark. Text uses **Safe Ink** (`safe-ink`) on **Safe Wash** (`safe-wash`).
- **Orange** (`edge-orange`): the too-close-to-call mark and the loading status dot. Text uses **Edge Ink** (`edge-ink`) on **Edge Wash** (`edge-wash`); the Limits panel and the "What it does not look at" primer cell take this wash or its border because they are warnings.

### Neutral
- **Cool Ground** (`ground`): page background and table header fill.
- **Sheet White** (`sheet`): panels, inputs, buttons at rest.
- **Layer Grey-Blue** (`layer`): the controls well, inline code, the loading verdict.
- **Ink** (`ink`): body text, the dashed threshold line, legend tags.
- **Muted Slate** (`muted`): helper text, readout keys and units, table headers, axis ticks.
- **Hairline** (`rule`): panel borders, readout and table row rules, scale ticks.
- **Strong Rule** (`rule-strong`): input borders, the scale's baseline, the table header underline.

### Named Rules
**The Series Rule.** Vermilion, bluish green and orange mean toxic, not toxic and too close to call, everywhere and only. Figure blue is the model and the interface. No state hue is used decoratively.

**The Ink-and-Wash Rule.** Each state has three values: the pure hue for marks in figures, a darker ink for text, a pale wash for fills. State text is always ink on wash, never the pure hue on white.

**The Not-Colour-Alone Rule.** Every state carries a word and a shape as well as a colour: call pills use a dot (toxic), a square (not toxic) or a diamond (too close), and the verdict carries a written stamp.

## Typography

**Display Font:** Atkinson Hyperlegible Next, self-hosted variable WOFF2 (200–800, roman and italic), with Atkinson Hyperlegible, system-ui, -apple-system, Segoe UI, sans-serif
**Body Font:** the same family
**Code Font:** the system monospace stack ui-monospace, SF Mono, Menlo, Consolas, monospace, for inline `code` only

**Character:** a single humanist sans designed for low-vision legibility, so hierarchy comes from weight and size rather than from a second face. Numerals are distinct and set tabular wherever values are compared.

### Hierarchy
- **Display** (800, 3.25rem, 1.02; 2.25rem under 700px): the headline question on the blue band only.
- **Verdict** (800, 2.75rem, 1.05; 2.25rem under 700px): the call word in panel a, in its state ink.
- **Readout value** (800, 1.5rem, 1.25, tabular): numbers in the ruled readout grid.
- **Headline** (800, 1.375rem, 1.25): panel titles, beside the panel letter.
- **Title** (700, 1.0625–1.125rem): primer cell headings (in figure blue) and sub-sections in the detail column.
- **Body** (400, 1rem, 1.55): running text, inputs, the pending note. Verdict sub-copy runs at 1.0625rem.
- **Body small** (400, 0.9375rem): panel intros, primer text, table cells, nav links, buttons. Figure legends run at 0.875rem in muted.
- **Label** (600–700, 0.8125rem, sentence case): readout keys, table headers, pills, the verdict stamp, axis ticks and the axis direction labels.
- **Code** (system mono, 0.88em, on the layer tint with a 4px radius): literal identifiers only, such as column names and file paths. Never a display or label voice.

### Named Rules
**The Weight-Not-Face Rule.** One family carries every role. Hierarchy is built from 400 / 600 / 700 / 800 and size; no display face, no second sans. The system mono stack is not a second voice: it marks literal identifiers inside running text and nothing else.

**The Sentence-Case Rule.** Labels and sub-headings are set in sentence case, never tracked uppercase.

**The Measure Rule.** Prose blocks (intros, legends, limits, notes) cap at 68ch.

## Layout

Content sits in a 1328px max container with a fluid side gutter of clamp(16px, 4vw, 56px). The page stacks as: blue header band (two-column, headline left, status pill bottom-right), a sticky 48px section nav listing the lettered panels, then a single column of plates separated by 24px.

Panel a is a two-column grid with a 32px column gap: on the left, a sticky controls well (minmax(280px, 360px)) with the panel's intro paragraph set below it; on the right, the result column holding verdict, scale figure with legend, readouts and detail tables in that order. The result column is held tight: the verdict sits 14px below the title, the scale 12px below the verdict, the readout row 10px below the figure. Notebook panels c and d sit side by side in an auto-fit grid (min 520px), top-aligned so a short panel does not stretch, stacking when narrow. The primer is one sheet split into auto-fit cells (min 280px).

Readouts run as a ruled grid: three columns in panel a; in panel b one ruled row of five, dropping to three under 960px. Both go to two columns under 700px. Spacing rhythm is 8 / 12 / 16 / 24, with panel padding 24px 28px (18px 16px on phones).

Under 960px panel a collapses to one column with the figure before readouts and the controls well turns into a wrapping multi-column grid, no longer sticky. Under 700px the band stacks, the verdict stamp moves inline above the call, the nav fades out at its right edge to show it scrolls, axis ticks drop to three, and the library table drops its log10 mol/L column so the call stays on screen (the mg/L value carries the same prediction). Anchored jumps clear the sticky nav via scroll-padding.

## Elevation & Depth

Flat by default. Depth comes from tonal layering (cool ground, white sheet, grey-blue well) and hairline rules, not shadows.

### Shadow Vocabulary
- **Nav lift** (`box-shadow: 0 2px 8px #0a1e3020`): the sticky section nav only, so content reads as scrolling under it.
- **Marker lift** (`box-shadow: 0 1px 3px #14202b40`): the prediction dot on the scale, with a 2.5px white ring, so it sits above its error bar.
- **Status halo** (`box-shadow: 0 0 0 3px <state>40`): a translucent ring round the model-status dot.
- **Focus ring** (`box-shadow: 0 0 0 3px #0a4f8a40` on fields; `outline: 3px solid figure blue` elsewhere).

### Named Rules
**The Flat Plate Rule.** Panels never cast shadows. A plate is separated by ground and a 1px hairline, as on a printed page.

## Shapes

Gently rounded, never pill-shaped containers. Panels round at 10px; controls, the verdict box, the controls well and notes at 8px; the panel-letter tab at 6px (5px for the smaller tab inside the nav); code and progress at 4px. Fully rounded shapes are reserved for small status objects: the model-status pill, the verdict stamp and call pills. Borders are 1px hairlines on containers and 1.5px on interactive and state edges (inputs, buttons, verdict, stamp). The figure's only geometry is functional: an error bar with end caps, a round marker, a dashed threshold, tick marks.

## Components

### Buttons
Outlined and plain, they defer to the data.
- **Shape:** 8px radius, 1.5px figure-blue border, 40px min height.
- **Default:** white with figure-blue text, 600 weight, 0.9375rem.
- **Hover / Pressed:** fills figure blue with white text; `aria-pressed="true"` holds that state as a toggle.
- **Disabled:** 45% opacity, not-allowed cursor.

### Chips (call pills)
- **Style:** fully rounded, 0.8125rem 700, ink-on-wash per state, with a leading 8px shape: dot for toxic, square for not toxic, rotated square (diamond) for too close.
- **Three states:** toxic, not toxic and borderline, rendered from one helper so every table uses the same pill.
- **Borderline:** edge ink on edge wash with the diamond; it keeps its toxic/not-toxic word and appends "· too close" at 600 weight. Inside tables at 700px and below the note wraps onto its own line (0.75rem) and the pill squares off to a 6px radius so the two lines read as one tag.

### Cards / Containers (panels)
- **Corner Style:** 10px.
- **Background:** sheet white on the cool ground.
- **Shadow Strategy:** none (see The Flat Plate Rule).
- **Border:** 1px hairline; the Limits panel takes the edge-wash border because it is a warning.
- **Internal Padding:** 24px 28px 26px (18px 16px 20px on phones).
- **Title:** 1.375rem 800 headline preceded by the panel-letter tab.

### Inputs / Fields
- **Style:** white, 1.5px strong-rule border, 8px radius, 44px min height, body size. Selects carry a figure-blue chevron. Fields stack a 700-weight label above the control and a small muted hint below.
- **Hover / Focus:** border turns figure blue; focus adds a 3px translucent figure-blue ring.
- **Range:** native slider tinted with figure blue.

### Navigation
- **Style:** deep-blue sticky bar, 48px links in 0.9375rem 600 pale blue, each lettered panel led by a 22px translucent-white letter tab matching the panel it targets.
- **Hover:** text goes white with a 3px inset underline.
- **Mobile:** horizontal scroll with no scrollbar and a right-edge fade.

### Panel Letter (signature)
A 30px square, 6px-rounded figure-blue tab with a white 800-weight lowercase letter, set before each figure panel's title. The same letter leads the nav item and the "Fig. x |" legend, so one letter names the section in all three places.

### Verdict and Stamp (signature)
The call word at 2.75rem 800 in state ink, inside an 8px box washed in its state colour with a 1.5px tinted border. A fully rounded stamp, real text rather than generated content so it is read aloud and selectable, sits 16px from the top right (inline above the call on phones) and reads "Too close to call" or "Clear of the error band" with a currentColor border on white. While loading, the box goes layer grey, the call drops to 1.5rem muted, and the stamp is hidden.

### Scale Figure with Error Bar (signature)
A 68px plot, 12px below the verdict, on a near-white field over a strong-rule baseline with five tick marks at log mg/L decades. The prediction is an 18px round marker, white-ringed, labelled with its value beneath; the ±MAE error bar is a 3px line with 20px end caps in the state hue; the threshold is a 2px dashed ink line labelled "threshold". Marks move with a 0.3s cubic-bezier(0.16, 1, 0.3, 1) ease, off under reduced motion. Direction labels ("← more toxic" at the left, "less toxic →" at the right, 0.8125rem 700 ink) sit under the axis, then the "Fig. a |" legend.

### Readout Row
A ruled data grid, not cards: hairline top and row rules, each cell a muted 0.8125rem key, a 1.5rem 800 tabular value and a muted unit line.

### Figure Legends
Every figure caption in panels a to e opens with a 700-weight ink tag, "Fig. a |" through "Fig. e |", ahead of the caption's own muted 0.875rem copy. The tag is the same letter as the panel tab and the nav item.

### Tables
Full width, 0.9375rem tabular figures, hairline row rules. Headers are 0.8125rem 700 muted on the cool ground with a strong-rule underline. Numeric columns right-align. Rows hover to near-white; the selected chemical's row takes figure tint and bold. The confusion matrix washes each cell in the state its outcome represents.

### Status Pill
Fully rounded deep-blue pill on the band with a 9px state dot: orange while loading, green when ready, red-orange on error.

## Do's and Don'ts

### Do:
- **Do** tag every figure panel with its panel letter and begin its legend "Fig. x |".
- **Do** draw every prediction with its error bar and the threshold on the same axis.
- **Do** use ink-on-wash for state text and keep pure Okabe–Ito hues for figure marks.
- **Do** pair every state colour with a word and a shape (dot, square, diamond, stamp).
- **Do** stamp an uncertain state ("Too close to call") rather than hiding or softening the call.
- **Do** present numbers in ruled readout rows and tables with tabular figures.
- **Do** cap prose at 68ch and keep the one-family, weight-led hierarchy.

### Don't:
- **Don't** build KPI cards or decorative gradient gauges; numbers live in ruled rows and figures.
- **Don't** use vermilion, bluish green or orange for anything that is not a toxicity state.
- **Don't** put shadows on panels; lift is reserved for the sticky nav and the prediction marker.
- **Don't** add tracked-uppercase eyebrows or kickers above panel titles; the panel letter is the section's identity.
- **Don't** introduce a second typeface or a system display face.
