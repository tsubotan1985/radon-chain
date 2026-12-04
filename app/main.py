"""RadonChain — 壊変系列ビューア API。"""

from __future__ import annotations

import math
import os
from typing import Any, Dict, List, Literal, Optional

import numpy as np
from fastapi import FastAPI, HTTPException
from fastapi.responses import FileResponse, JSONResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field, field_validator

from . import export as export_mod
from . import physics
from . import rntn

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STATIC_DIR = os.path.join(BASE_DIR, "static")

app = FastAPI(title="RadonChain API", version="1.2.0")


# ----------------------------------------------------------------------------- モデル
class Supply(BaseModel):
    type: Literal["none", "constant", "decay_feed"] = "none"
    rate_bq: float = Field(0.0, ge=0.0, le=1e12)
    tau_s: float = Field(3600.0, gt=0.0, le=1e12)


class DecayRequest(BaseModel):
    chain: str = "rn222"
    mode: Literal["pure", "equilibrium"] = "pure"
    A0: float = Field(10000.0, ge=0.0, le=1e15)
    supply: Supply = Field(default_factory=Supply)
    t_min_s: float = Field(0.1, gt=0.0, le=1e12)
    t_max_s: float = Field(3600.0, gt=0.0, le=1e12)
    n_points: int = Field(260, ge=1, le=4000)
    times: Optional[List[float]] = None

    @field_validator("chain")
    @classmethod
    def _known_chain(cls, v: str) -> str:
        if v not in physics.chain_keys():
            raise ValueError(f"unknown chain: {v}")
        return v


class Detector(BaseModel):
    type: str = "hpge"
    fwhm_kev: Optional[float] = Field(None, gt=0.0, le=1000.0)
    e_ref_kev: Optional[float] = Field(None, gt=0.0, le=100000.0)


class TailingDistance(BaseModel):
    """線源—検出器距離による空気層テーリング（最大 10 mm）。"""
    enabled: bool = False
    distance_mm: float = Field(10.0, gt=0.0, le=10.0)
    radius_mm: float = Field(12.5, gt=0.0, le=200.0)


class TailingFilter(BaseModel):
    """HE-40T（石英繊維, 40 µm）等の深さ方向捕集テーリング。

    捕集深さは濾過理論の指数分布（侵入長 λ。粒径 5 µm 仮定の目安）＋
    出射角積分（EML モデル）。エネルギー損失は繊維層の有効密度で空気換算。
    """
    enabled: bool = False
    layer_thickness_um: float = Field(40.0, gt=0.0, le=2000.0)
    lambda_um: float = Field(10.0, gt=0.0, le=1000.0)
    density_gcc: float = Field(0.24, gt=0.0, le=5.0)


class TailingMylar(BaseModel):
    """マイラ膜（エネルギーデグラーダ）によるシフト＋散乱。"""
    enabled: bool = False
    thickness_um: float = Field(0.9, gt=0.0, le=100.0)


class ExportRequest(BaseModel):
    kind: Literal["timeline", "spectrum"]
    format: Literal["png", "pdf", "svg"] = "png"
    data: Dict[str, Any]


class Tailing(BaseModel):
    distance: TailingDistance = Field(default_factory=TailingDistance)
    filter: TailingFilter = Field(default_factory=TailingFilter)
    mylar: TailingMylar = Field(default_factory=TailingMylar)


class RntnPoint(BaseModel):
    t_min: float = Field(..., ge=0.0)
    cpm: float = Field(..., ge=0.0)
    interval_min: Optional[float] = Field(None, gt=0.0)


class RntnRequest(BaseModel):
    """Input echo for /api/rntn/export.xlsx (same body as the analysis)."""

    points: List[RntnPoint] = Field(..., min_length=4)
    sampling_min: float = Field(60.0, ge=0.0, le=100000.0)
    delay_min: float = Field(10.0, ge=0.0, le=100000.0)
    background_cpm: Optional[float] = Field(0.0, ge=0.0, le=1e6)
    fit_background: bool = False
    flow_lpm: Optional[float] = Field(None, gt=0.0, le=1e6)
    efficiency: float = Field(1.0, gt=0.0, le=1.0)
    equilibrium_at_end: bool = False
    locale: Literal["en", "ja"] = "en"


class SpectrumRequest(BaseModel):
    chain: str = "rn222"
    mode: Literal["pure", "equilibrium"] = "pure"
    A0: float = Field(10000.0, ge=0.0, le=1e15)
    supply: Supply = Field(default_factory=Supply)
    t_s: float = Field(3600.0, gt=0.0, le=1e12)
    radiation: Literal["alpha", "beta", "gamma"] = "gamma"
    detector: Detector = Field(default_factory=Detector)
    tailing: Tailing = Field(default_factory=Tailing)

    @field_validator("chain")
    @classmethod
    def _known_chain(cls, v: str) -> str:
        if v not in physics.chain_keys():
            raise ValueError(f"unknown chain: {v}")
        return v


# ----------------------------------------------------------------------------- API
@app.get("/api/health")
def health() -> Dict[str, Any]:
    return {
        "status": "ok",
        "service": "radon-chain",
        "version": app.version,
        "chains": physics.chain_keys(),
    }


@app.get("/api/chains")
def chains() -> JSONResponse:
    return JSONResponse(physics.load_data())


@app.post("/api/decay")
def decay(req: DecayRequest) -> Dict[str, Any]:
    try:
        sys_ = physics.ChainSystem(req.chain)
    except KeyError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc

    if req.times:
        raw = np.asarray([float(t) for t in req.times], dtype=float)
        if np.any(raw <= 0):
            raise HTTPException(status_code=422, detail="times must be > 0")
        times = raw
        grid = "explicit"
    else:
        times = physics.log_grid(req.t_min_s, req.t_max_s, req.n_points)
        grid = "log" if req.n_points > 1 and req.t_max_s > req.t_min_s else "single"

    sol = sys_.solve(times, mode=req.mode, A0=req.A0, supply=req.supply.model_dump())
    acts = sys_.activities(sol["atoms"])
    tots = sys_.totals(acts)

    def _clean(arr: np.ndarray) -> List[float]:
        return [float(v) if np.isfinite(v) and v > 0 else 0.0 for v in arr]

    return {
        "chain": req.chain,
        "label": sys_.chain["label"],
        "label_en": sys_.chain.get("label_en") or sys_.chain["label"],
        "mode": req.mode,
        "A0": req.A0,
        "supply": req.supply.model_dump(),
        "grid": grid,
        "t_min_s": float(times.min()),
        "t_max_s": float(times.max()),
        "times": [float(t) for t in times],
        "activities": {sym: _clean(arr) for sym, arr in acts.items()},
        "totals": {k: _clean(v) for k, v in tots.items()},
        "nuclides": [
            {
                "symbol": sym,
                "decay_mode": physics.load_data()["nuclides"][sym]["decay_mode"],
                "half_life_s": physics.load_data()["nuclides"][sym]["half_life_s"],
                "gamma_yield": physics.gamma_yield(sym),
                "branch": physics.branch_fractions(sym),
            }
            for sym in sys_.radioactive
        ],
    }


@app.post("/api/spectrum")
def spectrum(req: SpectrumRequest) -> Dict[str, Any]:
    try:
        sys_ = physics.ChainSystem(req.chain)
    except KeyError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc

    sol = sys_.solve([req.t_s], mode=req.mode, A0=req.A0, supply=req.supply.model_dump())
    acts = {sym: float(arr[0]) for sym, arr in sys_.activities(sol["atoms"]).items()}

    det = req.detector.model_dump()
    if det.get("type") == "custom":
        if not det.get("fwhm_kev"):
            det["fwhm_kev"] = 5.0
        if not det.get("e_ref_kev"):
            det["e_ref_kev"] = 1000.0

    try:
        res = physics.spectrum(sys_, acts, req.radiation, det, req.tailing.model_dump())
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc

    energy = res["energy"]
    counts = res["counts_per_kev"]
    return {
        "chain": req.chain,
        "label": sys_.chain["label"],
        "label_en": sys_.chain.get("label_en") or sys_.chain["label"],
        "t_s": req.t_s,
        "radiation": req.radiation,
        "mode": req.mode,
        "detector": res["detector"],
        "tailing": req.tailing.model_dump(),
        "energy": [round(float(e), 3) for e in energy],
        "counts_per_kev": [float(max(c, 0.0)) for c in counts],
        "peaks": res["peaks"],
        "total_area_cps": res["total_area_cps"],
        "activities": acts,
    }


@app.post("/api/export/figure")
def export_figure(req: ExportRequest) -> Response:
    """取得済みの decay/spectrum 応答を matplotlib で論文品質レンダリングして返す。"""
    try:
        if req.kind == "timeline":
            fig = export_mod.render_timeline(req.data, req.format)
        else:
            fig = export_mod.render_spectrum(req.data, req.format)
        blob = export_mod.save(fig, req.format)
    except KeyError as exc:
        raise HTTPException(status_code=422, detail=f"missing field in data: {exc}") from exc
    except Exception as exc:  # noqa: BLE001
        raise HTTPException(status_code=500, detail=f"render failed: {exc}") from exc
    media = {"png": "image/png", "pdf": "application/pdf", "svg": "image/svg+xml"}[req.format]
    chain = req.data.get("chain", "figure")
    return Response(
        content=blob,
        media_type=media,
        headers={"Content-Disposition": f'attachment; filename="radonchain-{req.kind}-{chain}.{req.format}"'},
    )


# ----------------------------------------------------------------------------- Rn/Tn 比
def _run_rntn(req: RntnRequest) -> Dict[str, Any]:
    try:
        return rntn.analyze(
            points=[p.model_dump() for p in req.points],
            sampling_min=req.sampling_min,
            delay_min=req.delay_min,
            background_cpm=req.background_cpm,
            fit_background=req.fit_background,
            flow_lpm=req.flow_lpm,
            efficiency=req.efficiency,
            equilibrium_at_end=req.equilibrium_at_end,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc


@app.post("/api/rntn/analyze")
def rntn_analyze(req: RntnRequest) -> Dict[str, Any]:
    """Gross-alpha decay of a dust filter -> Rn / Tn progeny ratio."""
    return _run_rntn(req)


@app.post("/api/rntn/export.xlsx")
def rntn_export(req: RntnRequest) -> Response:
    result = _run_rntn(req)
    blob = rntn.build_workbook(result, locale=req.locale)
    return Response(
        content=blob,
        media_type="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        headers={"Content-Disposition": 'attachment; filename="radonchain-rntn.xlsx"'},
    )


@app.get("/api/rntn/sample")
def rntn_sample(
    rn_bq: float = 30.0,
    tn_bq: float = 15.0,
    span_min: int = 120,
    delay_min: float = 10.0,
    background_cpm: float = 1.5,
) -> Dict[str, Any]:
    """Synthetic measurement (known ratio) for the sample button."""
    points = rntn.sample_points(
        rn_bq=rn_bq,
        tn_bq=tn_bq,
        delay_min=delay_min,
        n_points=max(4, min(int(span_min), 2000)),
        background_cpm=background_cpm,
    )
    return {
        "points": points,
        "sampling_min": 60.0,
        "delay_min": delay_min,
        "background_cpm": background_cpm,
    }


# ----------------------------------------------------------------------------- 静的配信
app.mount("/static", StaticFiles(directory=STATIC_DIR), name="static")


@app.middleware("http")
async def _no_stale_assets(request, call_next):
    """UI を差し替えたときに古い JS/CSS が使われ続けないよう再検証を強制する。"""
    resp = await call_next(request)
    path = request.url.path
    if path == "/" or path.startswith("/static/"):
        resp.headers["Cache-Control"] = "no-cache, must-revalidate"
    return resp


@app.get("/")
def index() -> FileResponse:
    return FileResponse(os.path.join(STATIC_DIR, "index.html"), media_type="text/html")
