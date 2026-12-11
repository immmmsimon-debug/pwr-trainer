# PWR Operator Trainer

An interactive pressurized water reactor (PWR) simulator for learning how a nuclear power plant works. It runs entirely in the browser as a single HTML file.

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

The LaTeX source is in [`docs/latex/`](docs/latex/). It compiles with pdfLaTeX, so you can upload `main.tex` and the `figures` folder to Overleaf or build it locally:

```
cd docs/latex
pdflatex main.tex && pdflatex main.tex
```

## Running locally

Download `index.html` and open it in any modern browser. No install or build step is needed.
