"""Rn/Tn ratio from a filter's gross-alpha decay curve.

Physical model
--------------
Air containing radon (Rn-222) and thoron (Rn-220) progeny is drawn through a
filter; the gases pass, the attached progeny are collected. Collection is
treated as a constant deposition rate while sampling runs (0 .. T_s), after
which the deposit only decays. Every progeny nuclide is deposited at a rate
proportional to its airborne activity, and each chain is assumed to be in
equilibrium in air, so one scale factor D per chain (the airborne activity of
the chain's first progeny, Bq) describes the whole deposit.

The measured quantity is a gross-alpha count rate per counting interval, so the
model predicts the *interval average* of the alpha emission rate rather than the
instantaneous value: the matrix exponential is augmented with an integral state,
which makes the average exact for the Bateman system (including the Bi-212
alpha/beta branch).

Two free scales (D_Rn, D_Tn) plus a background are fitted by weighted linear
least squares; the ratio D_Tn / D_Rn is the airborne progeny activity ratio.
"""

from __future__ import annotations

import datetime as _dt
import io
import math
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.linalg import expm
from scipy.optimize import nnls

from . import physics

# Airborne equilibrium weights: activity of each progeny relative to the first
# progeny of the chain. Nuclides that are not part of the short-lived deposit
# (Pb-210 and below) are left out: they are not in equilibrium with the gas.
DEPOSIT_WEIGHTS: Dict[str, Dict[str, float]] = {
    "rn222": {
        "Po-218": 1.0,
        "Pb-214": 1.0,
        "Bi-214": 1.0,
        "Po-214": 1.0,
    },
    "rn220": {
        "Po-216": 1.0,
        "Pb-212": 1.0,
        "Bi-212": 1.0,
        "Po-212": float(physics.load_data()["nuclides"]["Bi-212"]["daughters"][0]["branch"]),
        "Tl-208": float(physics.load_data()["nuclides"]["Bi-212"]["daughters"][1]["branch"]),
    },
}

CHAIN_NAMES = {"rn222": "Rn-222", "rn220": "Rn-220"}


class DepositModel:
    """Alpha response of a filter deposit for one chain, per unit D (Bq)."""

    def __init__(self, chain_key: str, sampling_min: float, equilibrium_at_end: bool = False):
        if chain_key not in DEPOSIT_WEIGHTS:
            raise KeyError(f"unsupported chain for Rn/Tn analysis: {chain_key}")
        self.key = chain_key
        self.sys = physics.ChainSystem(chain_key)
        self.sampling_s = max(float(sampling_min), 0.0) * 60.0
        self.equilibrium_at_end = bool(equilibrium_at_end)

        sys_ = self.sys
        weights = DEPOSIT_WEIGHTS[chain_key]
        self.members = [s for s in sys_.members if s in weights]
        n = len(self.members)
        index = {s: i for i, s in enumerate(self.members)}
        self.n = n

        lam = np.array([sys_.lam[sys_.index[s]] for s in self.members], dtype=float)
        self.lam = lam

        # Restricted decay matrix (daughters outside the deposit set are dropped).
        A = np.zeros((n, n), dtype=float)
        for sym in self.members:
            i = index[sym]
            A[i, i] = -lam[i]
            for d in sys_.nuclides[sym]["daughters"]:
                j = index.get(d["nuclide"])
                if j is not None and lam[i] > 0:
                    A[j, i] += lam[i] * float(d["branch"])
        self.A = A

        # Deposited-at-air-activity weights and alpha emission per atom per second.
        self.w = np.array([weights[s] for s in self.members], dtype=float)
        alpha_frac = np.array([physics.branch_fractions(s, sys_.data)[0] for s in self.members])
        self.alpha_coef = alpha_frac * lam  # [alpha/s per atom]

        # State at the end of sampling, for unit D.
        if self.equilibrium_at_end or self.sampling_s <= 0.0:
            self.atoms_ts = np.linalg.solve(A, -self.w)
        else:
            M = np.zeros((n + 1, n + 1), dtype=float)
            M[:n, :n] = A
            M[:n, n] = self.w  # constant source, unit strength
            v0 = np.zeros(n + 1)
            v0[n] = 1.0
            self.atoms_ts = (expm(M * self.sampling_s) @ v0)[:n]

        # Phase 2: decay only, plus an integral state to average over intervals.
        self.M2 = np.zeros((n + 1, n + 1), dtype=float)
        self.M2[:n, :n] = A
        self.M2[n, :n] = self.alpha_coef
        self.v2 = np.concatenate([self.atoms_ts, [0.0]])

    # ------------------------------------------------------------------ response
    def cumulative_alpha(self, t_s: float) -> float:
        """Integrated alpha emissions from the end of sampling to t_s (seconds)."""
        if t_s <= 0.0:
            return 0.0
        return float((expm(self.M2 * t_s) @ self.v2)[self.n])

    def instantaneous_alpha(self, t_s: float) -> float:
        if t_s <= 0.0:
            atoms = self.atoms_ts
        else:
            atoms = (expm(self.M2 * t_s) @ self.v2)[: self.n]
        return float(self.alpha_coef @ atoms)

    def interval_rates(self, starts_s: Sequence[float], ends_s: Sequence[float]) -> np.ndarray:
        """Mean alpha emission rate [Bq] over each interval, for unit D."""
        cum_a = np.array([self.cumulative_alpha(t) for t in starts_s])
        cum_b = np.array([self.cumulative_alpha(t) for t in ends_s])
        dur = np.maximum(np.asarray(ends_s, dtype=float) - np.asarray(starts_s, dtype=float), 1e-9)
        return (cum_b - cum_a) / dur


# ---------------------------------------------------------------------- analysis
def parse_points(raw: Sequence[Dict[str, Any]]) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Normalise the uploaded rows to (start_min, interval_min, cpm)."""
    starts: List[float] = []
    values: List[float] = []
    intervals: List[Optional[float]] = []
    for row in raw:
        t = row.get("t_min")
        cpm = row.get("cpm")
        if t is None or cpm is None:
            continue
        t = float(t)
        cpm = float(cpm)
        iv = row.get("interval_min")
        starts.append(t)
        values.append(cpm)
        intervals.append(float(iv) if iv else None)

    order = np.argsort(np.asarray(starts))
    t = np.asarray(starts, dtype=float)[order]
    y = np.asarray(values, dtype=float)[order]
    iv = [intervals[i] for i in order]

    # Missing intervals: use the median spacing of the time axis.
    diffs = np.diff(t)
    default_iv = float(np.median(diffs)) if diffs.size and np.isfinite(np.median(diffs)) and np.median(diffs) > 0 else 1.0
    dur = np.array([v if v and v > 0 else default_iv for v in iv], dtype=float)
    return t, dur, y


def analyze(
    points: Sequence[Dict[str, Any]],
    sampling_min: float = 60.0,
    delay_min: float = 10.0,
    background_cpm: Optional[float] = 0.0,
    flow_lpm: Optional[float] = None,
    efficiency: float = 1.0,
    equilibrium_at_end: bool = False,
    fit_background: bool = False,
) -> Dict[str, Any]:
    t_rel, dur, y = parse_points(points)
    if t_rel.size < 4:
        raise ValueError("need at least 4 counting intervals")
    if delay_min < 0:
        raise ValueError("delay_min must be >= 0")
    eff = float(efficiency) if efficiency and efficiency > 0 else 1.0

    t_abs_delay = float(delay_min) * 60.0
    starts = t_abs_delay + t_rel * 60.0
    ends = starts + dur * 60.0

    models = {
        "rn222": DepositModel("rn222", sampling_min, equilibrium_at_end),
        "rn220": DepositModel("rn220", sampling_min, equilibrium_at_end),
    }
    rate_rn = models["rn222"].interval_rates(starts, ends)  # Bq per unit D
    rate_tn = models["rn220"].interval_rates(starts, ends)
    x_rn = eff * 60.0 * rate_rn  # cpm per Bq
    x_tn = eff * 60.0 * rate_tn

    # Weighted least squares (counting statistics: var ∝ counts).
    # A free constant is almost collinear with the 10.6 h Pb-212 component over
    # 1-3 h windows, so the background is a measured input unless explicitly fitted.
    free_bg = bool(fit_background) or background_cpm is None
    bg_in = 0.0 if background_cpm is None else float(background_cpm)
    sigma = np.sqrt(np.maximum(y, 1.0))
    W = 1.0 / sigma
    comps = np.column_stack([x_rn, x_tn])

    # Background first: a negative estimate means "no background", which is fine
    # and must not be reported as a clipped component.
    if free_bg:
        X3 = np.column_stack([x_rn, x_tn, np.ones_like(y)])
        c3, *_ = np.linalg.lstsq(X3 * W[:, None], y * W, rcond=None)
        if np.all(c3 >= 0):
            coef, X_used = c3, X3
        else:
            c2, *_ = np.linalg.lstsq(comps * W[:, None], y * W, rcond=None)
            coef, X_used = np.array([c2[0], c2[1], 0.0]), comps
    else:
        c2, *_ = np.linalg.lstsq(comps * W[:, None], (y - bg_in) * W, rcond=None)
        coef, X_used = np.array([c2[0], c2[1], bg_in]), comps

    clipped = bool(np.any(coef[:2] < 0))
    if clipped:
        c2, _ = nnls(comps * W[:, None], (y - coef[2]) * W)
        coef = np.array([c2[0], c2[1], coef[2]])

    d_rn = float(coef[0])
    d_tn = float(coef[1])
    bg = float(coef[2])

    fit = comps @ np.array([d_rn, d_tn]) + bg
    resid = y - fit
    rss = float(np.sum((resid * W) ** 2))
    tss = float(np.sum(((y - np.average(y, weights=W ** 2)) * W) ** 2))
    r2 = 1.0 - rss / tss if tss > 0 else 0.0
    dof = max(int(y.size - X_used.shape[1]), 1)

    cov = None
    if not clipped:
        try:
            Xw = X_used * W[:, None]
            cov = np.linalg.inv(Xw.T @ Xw) * (rss / dof)
        except np.linalg.LinAlgError:
            cov = None

    sig_rn = sig_tn = float("nan")
    corr = float("nan")
    ratio = d_tn / d_rn if d_rn > 0 else float("inf")
    ratio_ci: Optional[List[float]] = None
    if cov is not None and d_rn > 0:
        sig_rn = math.sqrt(max(float(cov[0, 0]), 0.0))
        sig_tn = math.sqrt(max(float(cov[1, 1]), 0.0))
        c01 = float(cov[0, 1])
        if sig_rn > 0 and sig_tn > 0:
            corr = c01 / (sig_rn * sig_tn)
        var_ratio = (sig_tn / d_rn) ** 2 + (d_tn * sig_rn / d_rn ** 2) ** 2 - 2 * d_tn * c01 / d_rn ** 3
        half = 1.96 * math.sqrt(max(var_ratio, 0.0))
        ratio_ci = [max(ratio - half, 0.0), ratio + half]

    alpha_start = {
        "rn_bq": d_rn * models["rn222"].instantaneous_alpha(t_abs_delay),
        "tn_bq": d_tn * models["rn220"].instantaneous_alpha(t_abs_delay),
    }

    concentrations = None
    if flow_lpm and float(flow_lpm) > 0:
        # D [Bq = atoms/s from the sampled air] = C [Bq/m3] * Q [m3/s];
        # Q = flow_lpm / 60000 m3/s, hence C = 60000 * D / flow_lpm.
        concentrations = {
            "rn_bq_m3": 60000.0 * d_rn / float(flow_lpm),
            "tn_bq_m3": 60000.0 * d_tn / float(flow_lpm),
        }

    warnings = _warnings(y=y, span_min=float(t_rel[-1] - t_rel[0] + dur[-1]), d_rn=d_rn, d_tn=d_tn,
                         sig_rn=sig_rn, sig_tn=sig_tn, corr=corr, ratio_ci=ratio_ci,
                         clipped=clipped, background_fitted=free_bg, r2=r2, bg=bg)

    return {
        "fit": {
            "d_rn_bq": d_rn,
            "d_tn_bq": d_tn,
            "background_cpm": bg,
            "background_fitted": free_bg,
            "ratio_tn_rn": ratio,
            "ratio_ci": ratio_ci,
            "rn_share": d_rn / (d_rn + d_tn) if (d_rn + d_tn) > 0 else float("nan"),
            "sigma_rn": sig_rn,
            "sigma_tn": sig_tn,
            "corr_rn_tn": corr,
            "r_squared": r2,
            "n_points": int(y.size),
            "dof": dof,
        },
        "alpha_at_start": alpha_start,
        "concentrations": concentrations,
        "curves": {
            "t_min": [float(v) for v in t_rel],
            "measured": [float(v) for v in y],
            "fitted": [float(v) for v in fit],
            "rn": [float(v) for v in x_rn * d_rn],
            "tn": [float(v) for v in x_tn * d_tn],
            "background": [bg for _ in t_rel],
            "residual": [float(v) for v in resid],
            "interval_min": [float(v) for v in dur],
        },
        "settings": {
            "sampling_min": float(sampling_min),
            "delay_min": float(delay_min),
            "background_cpm": None if free_bg else bg_in,
            "fit_background": free_bg,
            "flow_lpm": None if flow_lpm is None else float(flow_lpm),
            "efficiency": eff,
            "equilibrium_at_end": bool(equilibrium_at_end),
        },
        "warnings": warnings,
        "decay_constants": {
            s: float(models["rn222"].sys.lam[models["rn222"].sys.index[s]])
            for s in DEPOSIT_WEIGHTS["rn222"]
        } | {
            s: float(models["rn220"].sys.lam[models["rn220"].sys.index[s]])
            for s in DEPOSIT_WEIGHTS["rn220"]
        },
    }


def _warnings(**kw: Any) -> List[Dict[str, Any]]:
    out: List[Dict[str, Any]] = []
    y = kw["y"]
    if float(np.median(y)) < 10:
        out.append({"code": "low_count_rate", "value": float(np.median(y))})
    if kw["span_min"] < 60:
        out.append({"code": "short_span", "value": float(kw["span_min"])})
    if kw["background_fitted"]:
        out.append({"code": "background_fitted", "value": None})
        if kw["bg"] > 0.05 * float(np.median(y)):
            out.append({"code": "background_large", "value": float(kw["bg"])})
    if kw["r2"] < 0.9:
        out.append({"code": "poor_fit", "value": float(kw["r2"])})
    if np.isfinite(kw["corr"]) and abs(kw["corr"]) > 0.95:
        wide = True
        ci = kw["ratio_ci"]
        if ci:
            mid = 0.5 * (ci[0] + ci[1])
            half = 0.5 * (ci[1] - ci[0])
            wide = mid <= 0 or (half / mid) > 0.15
        if wide:
            out.append({"code": "high_correlation", "value": abs(kw["corr"])})
    if kw["ratio_ci"] is not None:
        lo, hi = kw["ratio_ci"]
        if hi - lo > 0.5 * max(hi + lo, 1e-9):
            out.append({"code": "wide_ratio_ci", "value": [lo, hi]})
    if kw["clipped"]:
        out.append({"code": "negative_clipped", "value": None})
    for key, sig_key in (("d_rn", "sig_rn"), ("d_tn", "sig_tn")):
        val, sig = kw[key], kw[sig_key]
        if val <= 0:
            out.append({"code": "not_detected", "value": "rn" if key == "d_rn" else "tn"})
        elif np.isfinite(sig) and sig > 0 and val < 2 * sig:
            out.append({"code": "not_detected", "value": "rn" if key == "d_rn" else "tn"})
    return out


# ---------------------------------------------------------------------- Excel
def _fmt(v: Any, digits: int = 4) -> Any:
    if isinstance(v, float):
        if not math.isfinite(v):
            return "-"
        if v != 0 and (abs(v) < 1e-3 or abs(v) >= 1e5):
            return f"{v:.3e}"
        return round(v, digits)
    return v


TEXTS = {
    "en": {
        "sheet_summary": "Summary",
        "sheet_fit": "Fit",
        "sheet_input": "Input",
        "sheet_method": "Method",
        "title": "RadonChain — Rn/Tn ratio from filter alpha decay",
        "generated": "Generated",
        "settings": "Settings",
        "sampling": "Sampling time (min)",
        "delay": "Delay before counting (min)",
        "background": "Background (cpm)",
        "background_fitted": "fitted",
        "flow": "Flow rate (L/min)",
        "efficiency": "Counting efficiency",
        "equilibrium": "Equilibrium at end of sampling",
        "results": "Results",
        "ratio": "Tn / Rn activity ratio",
        "ratio_ci": "95% interval",
        "rn_share": "Rn share of progeny alpha",
        "d_rn": "Rn progeny deposition D (Bq = atoms/s)",
        "d_tn": "Tn progeny deposition D (Bq = atoms/s)",
        "alpha_start": "Alpha emission at counting start (Bq)",
        "conc": "Airborne progeny activity (Bq/m³)",
        "r2": "R²",
        "n_points": "Intervals",
        "corr": "Correlation of the two components",
        "warnings": "Warnings",
        "time": "Time (min)",
        "measured": "Measured (cpm)",
        "fitted": "Fitted (cpm)",
        "rn_comp": "Rn component (cpm)",
        "tn_comp": "Tn component (cpm)",
        "bg": "Background (cpm)",
        "resid": "Residual (cpm)",
        "interval": "Interval (min)",
        "method_title": "Model and assumptions",
        "method_body": [
            "Air is drawn through a filter; the radon and thoron progeny are collected while the gases pass.",
            "Collection is a constant deposition rate during sampling (0..T_s); afterwards the deposit only decays.",
            "Each progeny nuclide is deposited in proportion to its airborne activity, and each chain is assumed to be in equilibrium in air. One scale per chain (the airborne activity of its first progeny, D) therefore describes the whole deposit.",
            "The fitted quantity is the interval average of the alpha emission rate, computed from the exact matrix-exponential solution of the chain (Bi-212 alpha/beta branching included).",
            "Rn chain alpha emitters: Po-218, Po-214. Tn chain: Po-216, Po-212, and Bi-212 (35.9% alpha). Pb-210 and below are excluded: they are not in equilibrium with the gas.",
            "D is the deposition rate of the chain's first progeny, i.e. the activity of that nuclide passing the filter per second (Bq = atoms/s). With the sampled flow Q, the airborne activity concentration is C = 60000 x D / Q, where Q is in L/min.",
            "The fitted ratio D_Tn / D_Rn is the airborne progeny activity ratio of thoron to radon; it is independent of flow rate and counting efficiency.",
            "Absolute activities assume the same collection efficiency for both chains and 100% filter retention; Bq/m³ values additionally assume the stated flow rate.",
        ],
    },
    "ja": {
        "sheet_summary": "結果",
        "sheet_fit": "フィット",
        "sheet_input": "入力",
        "sheet_method": "方法",
        "title": "RadonChain — ろ紙α減衰からの Rn/Tn 比",
        "generated": "作成",
        "settings": "設定",
        "sampling": "集塵時間 (min)",
        "delay": "計測開始までの遅れ (min)",
        "background": "バックグラウンド (cpm)",
        "background_fitted": "フィット値",
        "flow": "流量 (L/min)",
        "efficiency": "計数効率",
        "equilibrium": "集塵終了時に平衡と仮定",
        "results": "結果",
        "ratio": "Tn / Rn 放射能比",
        "ratio_ci": "95% 区間",
        "rn_share": "子孫αに占める Rn の割合",
        "d_rn": "Rn 子孫の捕集速度 D (Bq = atoms/s)",
        "d_tn": "Tn 子孫の捕集速度 D (Bq = atoms/s)",
        "alpha_start": "計測開始時のα放出率 (Bq)",
        "conc": "空気中放射能濃度 (Bq/m³)",
        "r2": "R²",
        "n_points": "計数区間数",
        "corr": "2成分の相関",
        "warnings": "注意",
        "time": "経過時間 (min)",
        "measured": "実測 (cpm)",
        "fitted": "フィット (cpm)",
        "rn_comp": "Rn 成分 (cpm)",
        "tn_comp": "Tn 成分 (cpm)",
        "bg": "バックグラウンド (cpm)",
        "resid": "残差 (cpm)",
        "interval": "区間長 (min)",
        "method_title": "モデルと前提",
        "method_body": [
            "空気をろ紙に通し、ラドン・トロンの子孫核種を捕集する（ガスは通過）。",
            "捕集は集塵中（0〜T_s）一定レート、集塵終了後は壊変のみとして扱う。",
            "各子孫核種は空気中の放射能に比例して捕集され、系列内は空気中で平衡と仮定する。系列ごとに1つのスケール（先頭子孫核種の空気中放射能 D）で捕集物全体を表せる。",
            "フィット対象は各計数区間のα放出率の平均値で、系列の行列指数関数の厳密解から求める（Bi-212 のα/β分岐を含む）。",
            "Rn 系列のα放出核種: Po-218, Po-214。Tn 系列: Po-216, Po-212, Bi-212（α分岐 35.9%）。Pb-210 以下はガスと平衡しないため除外。",
            "D は先頭子孫核種の捕集速度（その核種が毎秒ろ紙を通過する放射能, Bq = atoms/s）。流量 Q (L/min) から空気中濃度 C = 60000 × D / Q が求まる。",
            "フィットした D_Tn / D_Rn が空気中の子孫放射能比（トロン/ラドン）。流量・計数効率に依存しない。",
            "絶対値は両系列の捕集効率が等しく、ろ紙保持率 100% を仮定。Bq/m³ は入力流量を前提とする。",
        ],
    },
}

WARNING_TEXT = {
    "en": {
        "low_count_rate": "Median count rate is low (< 10 cpm); Poisson noise dominates.",
        "background_fitted": "The background was fitted. Over short windows it is collinear with the 10.6 h Pb-212 component; enter a measured background instead.",
        "poor_fit": "The fit is poor; the model or the counting conditions may not match the data.",
        "background_large": "The fitted background takes a large share of the count rate; the thoron component is unreliable.",
        "short_span": "Measurement span is shorter than 60 min; Rn and Tn are hard to separate.",
        "high_correlation": "The two components are strongly correlated; the ratio is poorly constrained.",
        "wide_ratio_ci": "The 95% interval of the ratio is wide.",
        "negative_clipped": "A component went negative and was clipped to zero.",
        "not_detected": "This component is not significant (below 2σ).",
    },
    "ja": {
        "low_count_rate": "計数率が低く（< 10 cpm）、ポアソン揺らぎが支配的です。",
        "background_fitted": "バックグラウンドをフィットしています。計測時間が短いと 10.6 時間の Pb-212 成分と分離できないため、空試験の実測値を入力してください。",
        "poor_fit": "フィットが不良です。モデルか計測条件が実測と合っていない可能性があります。",
        "background_large": "フィットしたバックグラウンドが計数率の大きな割合を占め、トロン成分が信頼できません。",
        "short_span": "計測時間が60分未満で、Rn と Tn の分離が不安定です。",
        "high_correlation": "2成分の相関が強く、比の不確かさが大きくなっています。",
        "wide_ratio_ci": "比の95%区間が広すぎます。",
        "negative_clipped": "いずれかの成分が負になったため0で打ち切りました。",
        "not_detected": "この成分は有意ではありません（2σ未満）。",
    },
}


def build_workbook(result: Dict[str, Any], locale: str = "en") -> bytes:
    from openpyxl import Workbook
    from openpyxl.chart import Reference, ScatterChart
    from openpyxl.chart.series_factory import SeriesFactory
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter

    t = TEXTS.get(locale, TEXTS["en"])
    fit = result["fit"]
    cur = result["curves"]
    st = result["settings"]

    wb = Workbook()
    bold = Font(bold=True)
    head_fill = PatternFill("solid", fgColor="E8EEF5")

    # ---------------------------------------------------------------- summary
    ws = wb.active
    ws.title = t["sheet_summary"]
    ws["A1"] = t["title"]
    ws["A1"].font = Font(bold=True, size=14)
    ws["A2"] = f"{t['generated']}: {_dt.datetime.now().strftime('%Y-%m-%d %H:%M')}"
    ws["A2"].font = Font(color="666666", size=9)

    row = 4
    ws.cell(row=row, column=1, value=t["settings"]).font = bold
    row += 1
    settings_rows = [
        (t["sampling"], st["sampling_min"]),
        (t["delay"], st["delay_min"]),
        (t["background"], fit["background_cpm"] if not fit["background_fitted"] else f"{t['background_fitted']} {fit['background_cpm']:.2f}"),
        (t["flow"], st["flow_lpm"] if st["flow_lpm"] is not None else "-"),
        (t["efficiency"], st["efficiency"]),
        (t["equilibrium"], "yes" if st["equilibrium_at_end"] else "no"),
    ]
    for label, value in settings_rows:
        ws.cell(row=row, column=1, value=label)
        ws.cell(row=row, column=2, value=_fmt(value))
        row += 1

    row += 1
    ws.cell(row=row, column=1, value=t["results"]).font = bold
    row += 1
    ratio = fit["ratio_tn_rn"]
    ci = fit["ratio_ci"]
    result_rows = [
        (t["ratio"], _fmt(ratio)),
        (t["ratio_ci"], f"{_fmt(ci[0])} – {_fmt(ci[1])}" if ci else "-"),
        (t["rn_share"], _fmt(fit["rn_share"])),
        (t["d_rn"], _fmt(fit["d_rn_bq"])),
        (t["d_tn"], _fmt(fit["d_tn_bq"])),
        (f"{t['alpha_start']} — Rn", _fmt(result["alpha_at_start"]["rn_bq"])),
        (f"{t['alpha_start']} — Tn", _fmt(result["alpha_at_start"]["tn_bq"])),
    ]
    if result["concentrations"]:
        result_rows += [
            (f"{t['conc']} — Rn", _fmt(result["concentrations"]["rn_bq_m3"])),
            (f"{t['conc']} — Tn", _fmt(result["concentrations"]["tn_bq_m3"])),
        ]
    result_rows += [
        (t["r2"], _fmt(fit["r_squared"])),
        (t["n_points"], fit["n_points"]),
        (t["corr"], _fmt(fit["corr_rn_tn"])),
    ]
    for label, value in result_rows:
        ws.cell(row=row, column=1, value=label)
        cell = ws.cell(row=row, column=2, value=value)
        if label == t["ratio"]:
            cell.font = Font(bold=True, size=12)
        row += 1

    ws.cell(row=row + 1, column=1, value=t["warnings"]).font = bold
    warn_row = row + 2
    if result["warnings"]:
        for w in result["warnings"]:
            text = WARNING_TEXT.get(locale, WARNING_TEXT["en"]).get(w["code"], w["code"])
            if w["code"] == "not_detected":
                text += f" ({w['value'].upper()})"
            ws.cell(row=warn_row, column=1, value=text)
            warn_row += 1
    else:
        ws.cell(row=warn_row, column=1, value="-")
    ws.column_dimensions["A"].width = 42
    ws.column_dimensions["B"].width = 22

    # ---------------------------------------------------------------- fit table
    wf = wb.create_sheet(t["sheet_fit"])
    headers = [t["time"], t["measured"], t["fitted"], t["rn_comp"], t["tn_comp"], t["bg"], t["resid"], t["interval"]]
    for j, h in enumerate(headers, start=1):
        c = wf.cell(row=1, column=j, value=h)
        c.font = bold
        c.fill = head_fill
        c.alignment = Alignment(horizontal="center")
    for i, tm in enumerate(cur["t_min"], start=2):
        wf.cell(row=i, column=1, value=_fmt(tm, 2))
        wf.cell(row=i, column=2, value=_fmt(cur["measured"][i - 2], 2))
        wf.cell(row=i, column=3, value=_fmt(cur["fitted"][i - 2], 2))
        wf.cell(row=i, column=4, value=_fmt(cur["rn"][i - 2], 2))
        wf.cell(row=i, column=5, value=_fmt(cur["tn"][i - 2], 2))
        wf.cell(row=i, column=6, value=_fmt(cur["background"][i - 2], 2))
        wf.cell(row=i, column=7, value=_fmt(cur["residual"][i - 2], 2))
        wf.cell(row=i, column=8, value=_fmt(cur["interval_min"][i - 2], 2))

    n_rows = len(cur["t_min"]) + 1
    chart = ScatterChart()
    chart.title = t["measured"] + " / " + t["fitted"]
    chart.x_axis.title = t["time"]
    chart.y_axis.title = t["measured"]
    chart.height = 9
    chart.width = 18
    x_ref = Reference(wf, min_col=1, min_row=2, max_row=n_rows)
    for col in (2, 3, 4, 5):
        ref = Reference(wf, min_col=col, min_row=1, max_row=n_rows)
        s = SeriesFactory(ref, x_ref, title_from_data=True)
        s.marker.symbol = "circle" if col == 2 else "none"
        s.marker.size = 4
        if col == 2:
            s.graphicalProperties.line.noFill = True
        s.smooth = False
        chart.series.append(s)
    wf.add_chart(chart, "J2")
    wf.column_dimensions["A"].width = 12
    for letter in "BCDEFGH":
        wf.column_dimensions[letter].width = 15

    # ---------------------------------------------------------------- input
    wi = wb.create_sheet(t["sheet_input"])
    for j, h in enumerate([t["time"], t["measured"], t["interval"]], start=1):
        c = wi.cell(row=1, column=j, value=h)
        c.font = bold
        c.fill = head_fill
    for i, tm in enumerate(cur["t_min"], start=2):
        wi.cell(row=i, column=1, value=_fmt(tm, 2))
        wi.cell(row=i, column=2, value=_fmt(cur["measured"][i - 2], 2))
        wi.cell(row=i, column=3, value=_fmt(cur["interval_min"][i - 2], 2))
    for letter, width in (("A", 12), ("B", 15), ("C", 14)):
        wi.column_dimensions[letter].width = width

    # ---------------------------------------------------------------- method
    wm = wb.create_sheet(t["sheet_method"])
    wm["A1"] = t["method_title"]
    wm["A1"].font = bold
    for i, line in enumerate(t["method_body"], start=3):
        c = wm.cell(row=i, column=1, value=f"{i - 2}. {line}")
        c.alignment = Alignment(wrap_text=True, vertical="top")
        wm.row_dimensions[i].height = 48
    wm.column_dimensions["A"].width = 110

    dc_row = 3 + len(t["method_body"]) + 1
    wm.cell(row=dc_row, column=1, value="λ [s⁻¹]").font = bold
    for i, (sym, lam) in enumerate(result["decay_constants"].items(), start=1):
        wm.cell(row=dc_row + i, column=1, value=f"{sym}: {lam:.4e}  (T½ = {math.log(2) / lam if lam > 0 else float('inf'):.6g} s)")

    buf = io.BytesIO()
    wb.save(buf)
    return buf.getvalue()


def sample_points(
    rn_bq: float = 30.0,
    tn_bq: float = 15.0,
    sampling_min: float = 60.0,
    delay_min: float = 10.0,
    n_points: int = 90,
    interval_min: float = 1.0,
    background_cpm: float = 1.5,
    seed: int = 20261125,
) -> List[Dict[str, float]]:
    """Synthetic data set with a known ratio, for the sample button and tests."""
    m_rn = DepositModel("rn222", sampling_min)
    m_tn = DepositModel("rn220", sampling_min)
    starts = np.arange(n_points, dtype=float) * interval_min * 60.0 + delay_min * 60.0
    ends = starts + interval_min * 60.0
    rn = m_rn.interval_rates(starts, ends) * rn_bq
    tn = m_tn.interval_rates(starts, ends) * tn_bq
    rng = np.random.default_rng(seed)
    counts = rng.poisson(np.maximum((rn + tn) * 60.0 * interval_min + background_cpm * interval_min, 0.0))
    cpm = counts / interval_min
    return [
        {"t_min": float(i * interval_min), "cpm": float(cpm[i]), "interval_min": float(interval_min)}
        for i in range(n_points)
    ]
