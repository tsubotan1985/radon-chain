# RadonChain

[![CI](https://github.com/tsubotan1985/radon-chain/actions/workflows/ci.yml/badge.svg)](https://github.com/tsubotan1985/radon-chain/actions/workflows/ci.yml)

A decay-chain viewer for the radon, thoron and actinon series: time evolution of activities, energy spectra, and decay schemes — in one offline web app.

**Languages:** English (default) and Japanese, switchable from the header (EN / 日本語).

![time evolution](docs/screenshots/timeline-en-light.png)

## What it shows

- **Time evolution** — activity of every nuclide in the chain (Rn-222, Rn-220, Rn-219) over 0.1 s to 10 y. Log or linear axes, per-nuclide legend with live values at the cursor, totals by radiation type.
- **Energy spectra** — α / β / γ spectra at any time, with detector presets (Si PIPS, HPGe, NaI(Tl), custom FWHM) and optional α tailing terms (air distance, filter depth, mylar foil).
- **Decay scheme** — SVG scheme with main emissions on the arrows, a per-chain nuclide table, and a half-life scale (log axis) that shows why 164 µs to 22 y cannot share one linear axis.
- **Rn/Tn ratio** — upload the per-minute gross-alpha count rate of a dust filter measured after sampling (from a delay x you set) and get the thoron/radon progeny ratio, with the decay components separated and an Excel workbook.
- **Export** — the visible figure as PNG / PDF / SVG, rendered server-side with matplotlib in a publication style (English labels only).

Physics is solved with the matrix exponential `expm(At)`; gas inflow (constant or exponentially decaying) is folded into an augmented matrix, so no Bateman branching approximations are used. Nuclear data lives only in `data/nuclides.json` (ENSDF / NNDC values).

## Run

```bash
docker build -t radon-chain:1.1.0 .
docker compose up -d          # http://localhost:8096
```

Without Docker:

```bash
python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
python -c "import os, shutil, plotly; shutil.copy(os.path.join(os.path.dirname(plotly.__file__), 'package_data', 'plotly.min.js'), 'static/plotly.min.js')"
uvicorn app.main:app --host 0.0.0.0 --port 8096
```

The app is fully offline: Plotly.js is bundled from site-packages at build time, and no CDN or external font is used.

## API

- `GET /api/health` — status and available chains.
- `GET /api/chains` — nuclear data (chains, nuclides, lines).
- `POST /api/decay` — `{chain, mode, A0, supply, t_min_s, t_max_s, n_points}` → times, activities, totals.
- `POST /api/spectrum` — `{chain, mode, A0, t_s, radiation, detector, tailing}` → energy grid, counts, peaks.
- `POST /api/export/figure` — the decay/spectrum response + `format` → PNG / PDF / SVG blob.
- `POST /api/rntn/analyze` — filter decay curve + counting conditions → fitted Rn/Tn components.
- `POST /api/rntn/export.xlsx` — the same body (+ `locale`) → Excel workbook.
- `GET /api/rntn/sample` — synthetic data with a known ratio (sample button).

Both calculus responses carry `label` (Japanese) and `label_en` (English); the front end picks one by locale.

## Rn/Tn ratio from a filter

Air is drawn through a dust filter; radon and thoron progeny are collected while the gases pass. Counting the filter's gross alpha rate once per minute, starting x minutes after sampling ends, gives a decay curve in which the two chains separate by their half-lives.

**Input** — CSV/TSV or pasted rows of `elapsed time, count rate` (a third column may hold the interval length), plus:

- sampling time and the delay x before counting (the first data row is taken as the start of counting),
- the measured background of a blank filter (0 if negligible),
- optional flow rate and counting efficiency.

**Model** — constant collection during sampling (0..T_s), decay afterwards, with the exact matrix-exponential solution of each chain. Every progeny nuclide is deposited in proportion to its airborne activity and each chain is assumed to be in equilibrium in air, so one scale per chain (D, the deposition rate of the first progeny, Bq) describes the deposit. The predicted quantity is the *interval average* of the alpha rate, not the instantaneous value, which matters at the start of the count. Bi-212's 36% alpha branch is included; Pb-210 and below are excluded because they are not in equilibrium with the gas.

**Output** — Tn/Rn activity ratio with a 95% interval, the Rn share, both deposition rates D, the alpha rate at the start of counting, optional airborne concentrations (`C = 60000 × D / Q` for Q in L/min) and R². The workbook holds four sheets (summary, fit with a scatter chart, input, method).

**Sample data** — `docs/samples/` holds two synthetic data sets with known ratios (0.50 and 2.50) and the conditions to enter; see the README there.

**Caveats shown in the app** — a free background is almost collinear with the 10.6 h Pb-212 component over 1-3 h windows, so enter a measured background; a span shorter than an hour, a low count rate, or a strong correlation between the two components raise warnings instead of silently producing a number.

## Internationalisation

- `static/i18n/en.json` and `static/i18n/ja.json` hold every user-visible string; key sets must match.
- `static/i18n.js` provides `t(key, vars)`, `applyStatic()` for `data-i18n*` attributes in `index.html`, and `setLocale()`.
- The switch is persisted in `localStorage` under `radonchain.locale`; the default is `en` regardless of browser language.
- Number and time formatting follow the active locale (`en-US` / `ja-JP`).

Adding a language means adding `static/i18n/<code>.json`, listing the code in `I18N.SUPPORTED`, and adding a button to `#lang-seg`.

## Tests

```bash
pip install pytest
python -m pytest tests -q
```

`tests/test_i18n.py` enforces catalogue key parity, placeholder parity, that every `data-i18n` / `t()` key resolves, and that no Japanese literal is left in the markup or the front-end script.

`tests/test_regression.py` is a 66-check HTTP regression suite for the physics (expected values from `spec.md`). It needs a running container, so run it inside one:

```bash
docker exec <container> python tests/test_regression.py     # 66 checks, exit 0 = all pass
```

CI runs both on every push: `pytest tests` (i18n + Rn/Tn fit) and a Docker job that builds the image, waits for `/api/health`, and executes the 66-check regression inside the container.

## Layout

```
app/main.py       FastAPI app, request models, API routes
app/physics.py    chain system, expm solver, spectra, α tailing
app/export.py     matplotlib figure rendering (PNG / PDF / SVG)
app/rntn.py       filter deposit model, Rn/Tn fit, Excel workbook
static/           index.html, app.js, i18n.js, i18n/*.json
data/nuclides.json  nuclear data (single source of truth)
tests/            physics regression + i18n consistency
```

## License

MIT — see [`LICENSE`](LICENSE).

Nuclear data in `data/nuclides.json` is taken from ENSDF / NNDC evaluated data (see the file for the exact source and retrieval date). Plotly.js is bundled from the installed `plotly` package at build time and remains under its own MIT license.
