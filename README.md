# Heat Transfer Dashboard

A thermal analysis tool that processes FLIR infrared images entirely in the browser, no server required. Upload a thermal image, build a material stack (hotplate to air), and the app extracts a per-row temperature profile with the Canvas API, then runs a 1-D steady-state Fourier conduction model across every layer.

**Live demo:** https://taylors-portfolio-nu.vercel.app/heat-transfer

## Features
- Per-layer thermal resistance
- Uncertainty propagation (1σ) from the steady-state index
- Stefan-Boltzmann emissivity correction
- Multi-frame averaging with per-row standard deviation for uncertainty bands
- Temperature-dependent k(T) correction, contact resistance detection, lateral heat-loss warning
- Run history with side-by-side comparison of two runs
- CSV and PDF export

## Repository layout
- `matlab/`: the original MATLAB analysis built for a university heat-transfer lab (`HeatGraph.m`, `QCalcAndError.m`, `run_analysis.m`, and helpers). The web app's algorithm is ported from these scripts.
- `web/`: the built static web app. It's built to be served under `/heat-transfer/`, which is how it's hosted on the portfolio. To run it locally, copy `web/` into a folder named `heat-transfer` and serve that folder's parent, for example `mkdir -p site && cp -R web site/heat-transfer && npx serve site`, then open `/heat-transfer`.

Built by Taylor Houghtaling ([GeodeInc](https://github.com/GeodeInc)).
