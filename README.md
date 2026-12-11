# PWR Operator Trainer

An interactive pressurized water reactor (PWR) simulator for learning how a nuclear power plant works. It runs entirely in the browser: plain HTML, CSS and JavaScript, with no build step or dependencies to install.

**Play it:** https://immmmsimon-debug.github.io/pwr-trainer/

## What's inside

- **Missions**: guided scenarios, from first criticality and power ascension to faults such as loss of feedwater, a stuck-open PORV and a station blackout.
- **Live P&ID**: the primary loop, steam generators, turbine, condenser and feedwater, with readings updating as you operate.
- **3D plant model**.
- **Redundant safety trains**: see how independent backup trains and 2-out-of-4 voting keep the plant safe.
- **Thermodynamics lab**: change one setting at a time and watch the Rankine cycle respond.
- **Chernobyl 1986 replay** and a **reactor designer**.

## Report

[`docs/nuclear-plant-report.pdf`](docs/nuclear-plant-report.pdf) is a 32-page report in two parts:

1. **How a nuclear power plant works**: fission and reactor control, plant layout, the turbine and generator, efficiency, safety systems and why nuclear is a clean source of energy.
2. **Learning thermodynamics with the game**: the play loop, eight thermodynamics experiments, and the missions.

The report's text is in [`docs/report.md`](docs/report.md), and the LaTeX source is in [`docs/latex/`](docs/latex/). It compiles with pdfLaTeX, so you can upload `main.tex` and the `figures` folder to Overleaf or build it locally:

```
cd docs/latex
pdflatex main.tex && pdflatex main.tex
```

To regenerate `main.tex` after editing `docs/report.md`:

```
python tools/md2tex.py docs/report.md docs/latex
```

## Slides

[`docs/slides/`](docs/slides/) holds the source of the 22-slide presentation: one HTML file per slide in `slides/`, shared styles in `deck.css`, and the slide order in `deck.json`. Each slide's speaker notes are in its `<aside>` element.

## Code layout

```
index.html          page markup: control room, P&ID, panels and dialogs
css/style.css       all styling (control-room dark theme)
js/app.js           the simulator: plant physics, controls, missions, lab, 3D view and tour
docs/
  report.md         report text (Markdown)
  nuclear-plant-report.pdf
  latex/            LaTeX source and figures
  slides/           slide deck source
tools/
  md2tex.py         converts docs/report.md to docs/latex/main.tex
```

MathJax (for the equations) and Google Fonts load from their CDNs. Everything else is in this repository.

## Running locally

Clone the repository and open `index.html` in any modern browser, or serve the folder:

```
python -m http.server 8000
```

and visit http://localhost:8000.
