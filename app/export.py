"""matplotlib による論文品質グラフのレンダリング。

- 図は単栏（3.5 in 幅）・serif フォント・目盛り内向き・600 dpi 相当の論文スタイル。
- ラベルは英文（Docker イメージに日本語フォントを入れないため。図の説明は本文・キャプションで行う想定）。
- 入力はフロントエンドが取得した /api/decay・/api/spectrum の応答 JSON をそのまま渡す。
"""

from __future__ import annotations

import io
import threading
from typing import Any, Dict

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, ScalarFormatter  # noqa: E402

_LOCK = threading.Lock()

# UI と同じ色 + 破線パターン（印刷でも区別できるよう線種で二重化）
PAL = {
    "alpha": ["#c9506b", "#e35d7a", "#a63d5c", "#ff9f7a"],
    "beta": ["#3d7ee0", "#5a8fd0", "#2c5fa8", "#8ed0ff"],
    "mixed": ["#c07830", "#a05a20"],
}
DASH = ["solid", "dashed", "dotted", "dashdot"]
RAD_COLOR = {"alpha": "#c9506b", "beta": "#3d7ee0", "gamma": "#3a8f5f"}


def _paper_rc() -> None:
    matplotlib.rcParams.update({
        "font.family": "serif",
        "font.serif": ["DejaVu Serif", "Times New Roman", "STIXGeneral"],
        "mathtext.fontset": "dejavuserif",
        "font.size": 8,
        "axes.labelsize": 8,
        "axes.linewidth": 0.6,
        "axes.labelpad": 3,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "xtick.major.size": 3.0,
        "xtick.minor.size": 1.8,
        "ytick.major.size": 3.0,
        "ytick.minor.size": 1.8,
        "legend.fontsize": 6,
        "legend.frameon": False,
        "legend.handlelength": 1.4,
        "legend.borderaxespad": 0.4,
        "savefig.dpi": 600,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
    })


def _log_style(ax) -> None:
    ax.xaxis.set_minor_locator(LogLocator(base=10, subs=tuple(np.arange(2, 10) * 0.1)))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=tuple(np.arange(2, 10) * 0.1)))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.yaxis.set_major_formatter(ScalarFormatter())


def render_timeline(data: Dict[str, Any], fmt: str = "png"):
    """時間発展グラフ。data は /api/decay 応答。"""
    with _LOCK:
        _paper_rc()
        fig, ax = plt.subplots(figsize=(3.5, 2.6))
        times = np.asarray(data["times"], dtype=float)
        counters = {"alpha": 0, "beta": 0, "mixed": 0}
        handles = []

        # 種別合計（破線）
        if data.get("totals"):
            for key, label, color in [
                ("alpha", r"$\alpha$ total", "#b04040"),
                ("beta", r"$\beta$ total", "#3a6fb8"),
                ("gamma", r"$\gamma$ emission rate", "#3a8f5f"),
            ]:
                y = np.asarray(data["totals"][key], dtype=float)
                h, = ax.plot(times, np.where(y > 0, y, np.nan), ls=(0, (2, 1.5)), lw=0.9,
                             color=color, label=label)
                handles.append(h)

        for n in data["nuclides"]:
            sym = n["symbol"]
            mode = n.get("decay_mode", "stable")
            ys = np.asarray(data["activities"][sym], dtype=float)
            if mode == "mixed":
                color, dash, cnt = PAL["mixed"][0], DASH[1], None
            elif mode in counters:
                i = counters[mode]
                color = PAL[mode][i % len(PAL[mode])]
                dash = DASH[i % len(DASH)]
                counters[mode] += 1
            else:
                color, dash = "#7c8ea3", "solid"
            h, = ax.plot(times, np.where(ys > 0, ys, np.nan), color=color, ls=dash, lw=1.0, label=sym)
            handles.append(h)

        ax.set_xscale("log")
        ax.set_yscale("log")
        _log_style(ax)
        ymax = max((np.nanmax(np.asarray(v, dtype=float)) for v in data["activities"].values()), default=1.0)
        if np.isfinite(ymax) and ymax > 0:
            ax.set_ylim(bottom=ymax * 1e-9, top=ymax * 3)
        ax.set_xlabel("Time (s)")
        if data.get("totals"):
            ax.set_ylabel(r"Activity (Bq) / $\gamma$ emission rate (photons s$^{-1}$)")
        else:
            ax.set_ylabel("Activity (Bq)")
        ax.legend(handles=handles, ncol=2, columnspacing=0.8, loc="best")
        fig.tight_layout(pad=0.3)
        return fig


def render_spectrum(data: Dict[str, Any], fmt: str = "png"):
    """スペクトル グラフ。data は /api/spectrum 応答。"""
    with _LOCK:
        _paper_rc()
        fig, ax = plt.subplots(figsize=(3.5, 2.6))
        e = np.asarray(data["energy"], dtype=float) / 1000.0
        c = np.asarray(data["counts_per_kev"], dtype=float)
        rad = data["radiation"]
        color = RAD_COLOR.get(rad, "#444444")
        ax.plot(e, np.where(c > 0, c, np.nan), color=color, lw=0.8)
        ax.fill_between(e, 0, np.where(c > 0, c, np.nan), color=color, alpha=0.12, lw=0)

        # 主なピークに核種・エネルギーを縦書き注記（近接は間引く）
        lo, hi = float(e[0]), float(e[-1])
        span = hi - lo
        placed = []
        peaks = sorted(data.get("peaks", []), key=lambda p: -p.get("area_cps", 0.0))
        shown = 0
        for p in peaks:
            if shown >= 8:
                break
            xv = (p.get("centroid_kev") or p["energy_kev"]) / 1000.0
            if not (lo <= xv <= hi):
                continue
            if any(abs(xv - x0) < span * 0.06 for x0 in placed):
                continue
            i = int(np.argmin(np.abs(e - xv)))
            yv = float(c[i]) if i < len(c) else 0.0
            if not (yv > 0):
                continue
            placed.append(xv)
            ax.annotate(f"{p['nuclide']}\n{xv * 1000:.0f} keV",
                        xy=(xv, yv), xytext=(0, 2), textcoords="offset points",
                        ha="center", va="bottom", rotation=90, fontsize=5,
                        color="#333333")
            shown += 1

        ax.set_xlim(lo, hi)
        ymax = float(np.nanmax(c)) if len(c) else 1.0
        ax.set_ylim(0, ymax * 1.22 if ymax > 0 else 1.0)
        ax.set_xlabel("Energy (MeV)")
        ax.set_ylabel(r"Counts (s$^{-1}$ keV$^{-1}$)")
        det = (data.get("detector") or {}).get("label", "")
        rad_name = {"alpha": r"$\alpha$", "beta": r"$\beta$", "gamma": r"$\gamma$"}[rad]
        tag = f"{rad_name} spectrum, {det}, $t$ = {data['t_s']:.0f} s"
        ax.text(0.99, 0.97, tag, transform=ax.transAxes, ha="right", va="top", fontsize=5.5,
                color="#555555")
        fig.tight_layout(pad=0.3)
        return fig


def save(fig, fmt: str) -> bytes:
    buf = io.BytesIO()
    fig.savefig(buf, format=fmt)
    plt.close(fig)
    return buf.getvalue()
