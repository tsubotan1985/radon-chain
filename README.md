# RadonChain

A decay-chain viewer for the radon, thoron and actinon series: time evolution of activities, energy spectra, and decay schemes — in one offline web app.

**Languages:** English (default) and Japanese, switchable from the header (EN / 日本語).

![time evolution](docs/screenshots/timeline-en-light.png)

## What it shows

- **Time evolution** — activity of every nuclide in the chain (Rn-222, Rn-220, Rn-219) over 0.1 s to 10 y. Log or linear axes, per-nuclide legend with live values at the cursor, totals by radiation type.
- **Energy spectra** — α / β / γ spectra at any time, with detector presets (Si PIPS, HPGe, NaI(Tl), custom FWHM) and optional α tailing terms (air distance, filter depth, mylar foil).
- **Decay scheme** — SVG scheme with main emissions on the arrows, a per-chain nuclide table, and a half-life scale (log axis) that shows why 164 µs to 22 y cannot share one linear axis.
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

Both calculus responses carry `label` (Japanese) and `label_en` (English); the front end picks one by locale.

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

## Layout

```
app/main.py       FastAPI app, request models, API routes
app/physics.py    chain system, expm solver, spectra, α tailing
app/export.py     matplotlib figure rendering (PNG / PDF / SVG)
static/           index.html, app.js, i18n.js, i18n/*.json
data/nuclides.json  nuclear data (single source of truth)
tests/            physics regression + i18n consistency
```
