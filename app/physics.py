"""壊変系列の時間発展計算。

- 内部状態は原子数 N、表示は放射能 A = λN [Bq]。
- 供給なし: 行列指数関数 expm(A t) で厳密解。
- 供給あり: 供給源を仮想ノードとして行列に組み込み、拡大行列の expm で
  Duhamel 積分を厳密に評価する（constant / decay_feed の両方）。
- 核データは data/nuclides.json のみを参照し、数値はコードに埋めない。
"""

from __future__ import annotations

import json
import math
import os
from functools import lru_cache
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm

LN2 = math.log(2.0)
_BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_PATH = os.environ.get("NUCLIDES_PATH", os.path.join(_BASE, "data", "nuclides.json"))

# スペクトル計算の既定レンジ [keV]
ALPHA_RANGE = (4000.0, 9000.0)
BETA_RANGE = (0.0, 3500.0)
GAMMA_RANGE = (0.0, 2800.0)

# 検出器プリセット（FWHM は E_ref における値。FWHM(E) ∝ sqrt(E) でスケール）
DETECTOR_PRESETS: Dict[str, Dict[str, Dict[str, float]]] = {
    "alpha": {
        "si": {"fwhm_kev": 20.0, "e_ref_kev": 5500.0},
        "hpge": {"fwhm_kev": 15.0, "e_ref_kev": 5500.0},
    },
    "gamma": {
        "hpge": {"fwhm_kev": 1.5, "e_ref_kev": 1332.0},
        "nai": {"fwhm_kev": 0.07 * 662.0, "e_ref_kev": 662.0},
    },
    "beta": {"none": {"fwhm_kev": 0.0, "e_ref_kev": 1000.0}},
}


@lru_cache(maxsize=1)
def load_data() -> Dict[str, Any]:
    with open(DATA_PATH, "r", encoding="utf-8") as fh:
        return json.load(fh)


def chain_keys() -> List[str]:
    return list(load_data()["chains"].keys())


def mass_number(sym: str) -> int:
    return int(str(sym).rsplit("-", 1)[1])


def half_life(sym: str, data: Optional[Dict[str, Any]] = None) -> Optional[float]:
    data = data or load_data()
    return data["nuclides"][sym]["half_life_s"]


def decay_constant(sym: str, data: Optional[Dict[str, Any]] = None) -> float:
    data = data or load_data()
    hl = data["nuclides"][sym]["half_life_s"]
    return 0.0 if hl is None else LN2 / float(hl)


def branch_fractions(sym: str, data: Optional[Dict[str, Any]] = None) -> Tuple[float, float]:
    """(alpha 分岐比, beta 分岐比)。mixed 核種は娘の質量数差で判定する。"""
    data = data or load_data()
    nuc = data["nuclides"][sym]
    mode = nuc["decay_mode"]
    if mode == "stable":
        return (0.0, 0.0)
    if mode == "alpha":
        return (1.0, 0.0)
    if mode == "beta":
        return (0.0, 1.0)
    parent_mass = mass_number(sym)
    a = b = 0.0
    for d in nuc["daughters"]:
        if mass_number(d["nuclide"]) == parent_mass - 4:
            a += float(d["branch"])
        else:
            b += float(d["branch"])
    total = a + b
    if total > 0:
        a, b = a / total, b / total
    return (a, b)


def gamma_yield(sym: str, data: Optional[Dict[str, Any]] = None) -> float:
    """1 壊変あたりの γ 光子放出数。"""
    data = data or load_data()
    return float(sum(float(i) for _, i in data["nuclides"][sym]["gamma_lines"]))


class ChainSystem:
    """1 つの壊変系列を行列系 dN/dt = A N として扱う。"""

    def __init__(self, key: str):
        data = load_data()
        if key not in data["chains"]:
            raise KeyError(f"unknown chain: {key}")
        self.key = key
        self.data = data
        self.chain = data["chains"][key]
        self.nuclides = data["nuclides"]
        self.members: List[str] = list(self.chain["members"])
        self.index = {s: i for i, s in enumerate(self.members)}
        self.lam = np.array([decay_constant(s, data) for s in self.members], dtype=float)

        n = len(self.members)
        A = np.zeros((n, n), dtype=float)
        for i, sym in enumerate(self.members):
            A[i, i] = -self.lam[i]
            if self.lam[i] == 0.0:
                continue
            for d in self.nuclides[sym]["daughters"]:
                j = self.index.get(d["nuclide"])
                if j is None:
                    continue
                A[j, i] += self.lam[i] * float(d["branch"])
        self.A = A
        self.gas: str = self.chain["gas"]
        self.gas_index = self.index[self.gas]
        self.radioactive = [s for s in self.members if self.lam[self.index[s]] > 0.0]

    # ------------------------------------------------------------------ 初期条件
    def initial_atoms(self, mode: str, A0: float) -> np.ndarray:
        n = len(self.members)
        N = np.zeros(n, dtype=float)
        if mode == "pure":
            N[self.gas_index] = A0 / self.lam[self.gas_index]
            return N
        if mode == "equilibrium":
            ref = float(sum(self.chain["equilibrium_A0"].values())) / len(self.chain["equilibrium_A0"])
            # equilibrium_A0 は 10000 Bq 基準。UI の A0 に比例させる。
            scale = float(A0) / 10000.0 if A0 else 1.0
            for sym, act in self.chain["equilibrium_A0"].items():
                j = self.index[sym]
                N[j] = float(act) * scale / self.lam[j]
            return N
        raise ValueError(f"unknown mode: {mode}")

    # ------------------------------------------------------------------ 時間発展
    def _augmented(self, supply_type: str, rate_bq: float, tau_s: float):
        """供給を仮想ノードとして埋め込んだ拡大行列と初期値を作る。"""
        n = len(self.members)
        if supply_type == "none" or rate_bq <= 0:
            return self.A, np.zeros(0), None
        rate = float(rate_bq)  # [Bq] = [atoms/s]
        if supply_type == "constant":
            M = np.zeros((n + 1, n + 1))
            M[:n, :n] = self.A
            M[self.gas_index, n] = 1.0
            src0 = rate
            return M, np.array([src0]), n
        if supply_type == "decay_feed":
            tau = max(float(tau_s), 1e-9)
            M = np.zeros((n + 1, n + 1))
            M[:n, :n] = self.A
            M[self.gas_index, n] = 1.0 / tau
            M[n, n] = -1.0 / tau
            src0 = rate * tau
            return M, np.array([src0]), n
        raise ValueError(f"unknown supply type: {supply_type}")

    def solve(
        self,
        times: Sequence[float],
        mode: str = "pure",
        A0: float = 10000.0,
        supply: Optional[Dict[str, Any]] = None,
    ) -> Dict[str, np.ndarray]:
        """原子数を返す。returns {"atoms": (n_nuclide, n_time)}"""
        supply = supply or {"type": "none"}
        stype = supply.get("type", "none")
        rate = float(supply.get("rate_bq") or 0.0)
        tau = float(supply.get("tau_s") or 3600.0)

        N0 = self.initial_atoms(mode, A0)
        M, src0, _ = self._augmented(stype, rate, tau)
        n = len(self.members)

        t_arr = np.atleast_1d(np.asarray(times, dtype=float))
        out = np.zeros((n, t_arr.size), dtype=float)
        if src0.size:
            v0 = np.concatenate([N0, src0])
        else:
            v0 = N0
        for k, t in enumerate(t_arr):
            if t <= 0.0:
                out[:, k] = N0
                continue
            out[:, k] = (expm(M * t) @ v0)[:n]
        return {"atoms": out}

    def solve_numeric(
        self,
        times: Sequence[float],
        mode: str = "pure",
        A0: float = 10000.0,
        supply: Optional[Dict[str, Any]] = None,
        rtol: float = 1e-8,
    ) -> Dict[str, np.ndarray]:
        """数値積分（LSODA, rtol=1e-8）。expm 解の検算用。"""
        supply = supply or {"type": "none"}
        stype = supply.get("type", "none")
        rate = float(supply.get("rate_bq") or 0.0)
        tau = float(supply.get("tau_s") or 3600.0)
        N0 = self.initial_atoms(mode, A0)

        def rhs(t: float, y: np.ndarray) -> np.ndarray:
            d = self.A @ y
            if stype == "constant":
                d[self.gas_index] += rate
            elif stype == "decay_feed":
                d[self.gas_index] += rate * math.exp(-t / max(tau, 1e-9))
            return d

        t_arr = np.atleast_1d(np.asarray(times, dtype=float))
        t_end = float(t_arr.max())
        if t_end <= 0:
            return {"atoms": np.repeat(N0[:, None], t_arr.size, axis=1)}
        sol = solve_ivp(
            rhs,
            (0.0, t_end),
            N0,
            method="LSODA",
            t_eval=t_arr,
            rtol=rtol,
            atol=1e-6,
            max_step=np.inf,
        )
        if not sol.success:
            raise RuntimeError(f"numeric integration failed: {sol.message}")
        return {"atoms": sol.y}

    # ------------------------------------------------------------------ 出力
    def activities(self, atoms: np.ndarray) -> Dict[str, np.ndarray]:
        return {
            sym: self.lam[self.index[sym]] * atoms[self.index[sym], :]
            for sym in self.members
            if self.lam[self.index[sym]] > 0.0
        }

    def totals(self, acts: Dict[str, np.ndarray]) -> Dict[str, np.ndarray]:
        n_t = len(next(iter(acts.values())))
        alpha = np.zeros(n_t)
        beta = np.zeros(n_t)
        gamma = np.zeros(n_t)
        for sym, a in acts.items():
            fa, fb = branch_fractions(sym, self.data)
            alpha += a * fa
            beta += a * fb
            gamma += a * gamma_yield(sym, self.data)
        return {"alpha": alpha, "beta": beta, "gamma": gamma}


# ---------------------------------------------------------------------- 時刻グリッド
def log_grid(t_min: float, t_max: float, n_points: int) -> np.ndarray:
    t_min = max(float(t_min), 1e-6)
    t_max = float(t_max)
    if t_max < t_min:
        t_min, t_max = t_max, t_min
        t_min = max(t_min, 1e-6)
    n = int(max(1, min(int(n_points), 4000)))
    if n == 1 or t_max <= t_min:
        return np.array([t_min])
    return np.logspace(math.log10(t_min), math.log10(t_max), n)


# ---------------------------------------------------------------------- α テーリング
# 空気中 α 飛程の経験式 R[cm] = 0.318·E^1.5（3–8 MeV, 1 atm。表示用の近似）。
# 他の材料は密度比で空気換算厚に変換し同じ式で扱う（阻止能の材料差は 1 割強、無視）。
AIR_RANGE_COEF = 0.318          # cm / MeV^1.5
AIR_DENSITY = 0.0012            # g/cm3（1 atm・室温）
MYLAR_DENSITY = 1.39            # g/cm3
STRAGGLE_COEF = 8.0             # keV / sqrt(µm·g/cm3)。箔の厚さ由来のエネルギー散乱の近似


def air_equivalent_mm(thickness_um: float, density_gcc: float) -> float:
    """材料厚 [µm] を空気換算厚 [mm] に変換する。"""
    return float(thickness_um) * float(density_gcc) * (10.0 / 12.0)


def alpha_energy_after_air(e0_kev: float, air_mm: float) -> float:
    """空気 air_mm [mm] を通過した後の α エネルギー [keV]。飛程を超えれば 0。"""
    if air_mm <= 0:
        return float(e0_kev)
    r0 = AIR_RANGE_COEF * (e0_kev / 1000.0) ** 1.5
    r1 = r0 - air_mm / 10.0
    if r1 <= 0.0:
        return 0.0
    return (r1 / AIR_RANGE_COEF) ** (2.0 / 3.0) * 1000.0


def _distance_kernel(e0_kev: float, d_mm: float, r_mm: float, n: int = 32):
    """線源→検出器の距離テーリング。

    線源を点、検出器半径 r_mm とすると入射角 θ ≤ atan(r/d)。
    等方放出なら dΩ ∝ sinθ dθ なので重み sinθ。斜め入射ほど空気通過長
    d/cosθ が伸びて低エネルギー側に裾を引く。面積は保存（正規化）。
    """
    if d_mm <= 0 or r_mm <= 0:
        return [(float(e0_kev), 1.0)]
    th_max = math.atan(min(r_mm / d_mm, 5.0))
    pts = []
    for i in range(n):
        th = th_max * (i + 0.5) / n
        e = alpha_energy_after_air(e0_kev, d_mm / math.cos(th))
        pts.append((e, math.sin(th)))
    s = sum(w for _, w in pts)
    return [(e, w / s) for e, w in pts if e > 0.0]


def _filter_depth_kernel(e0_kev: float, layer_um: float, lambda_um: float,
                         density_gcc: float, n_depth: int = 24, n_ang: int = 14):
    """石英繊維フィルタ（HE-40T 等）の深さ方向捕集によるテーリング。

    濾過理論より粒子は侵入長 λ の指数分布で深さ方向に捕集される
    （Environmental Measurements Laboratory のモデル: p(l) ∝ e^{-l/λ}）。
    さらに検出器至近では前半球全域の放出角 θ を通るため、繊維層内経路は
    z/cosθ（重み sinθ）となり低エネルギー側にさらに広がる。飛程を超える
    深さ・角度の組は検出されない（面積減 = 脱出率）。粒径 5 µm を仮定した
    場合の λ の目安は 10 µm 前後だが、実測スペクトルに合わせるパラメータ。
    """
    if layer_um <= 0 or lambda_um <= 0:
        return [(float(e0_kev), 1.0)]
    lam = lambda_um
    # 深さ分布: exp(-z/λ) を [0, layer] で打ち切り（台形近似の離散化）
    zs = [layer_um * (i + 0.5) / n_depth for i in range(n_depth)]
    ws = [math.exp(-z / lam) for z in zs]
    s0 = sum(ws)
    pts = []
    for z, wz in zip(zs, ws):
        w_depth = wz / s0  # 深さ分布の正規化
        # 出射角積分: 経路 z/cosθ, 重み ∝ sinθ
        for j in range(n_ang):
            th = (math.pi / 2.0) * (j + 0.5) / n_ang
            w_ang = math.sin(th) * (math.pi / 2.0) / n_ang
            path_um = z / math.cos(th)
            e = alpha_energy_after_air(e0_kev, air_equivalent_mm(path_um, density_gcc))
            pts.append((e, w_depth * w_ang))
    s = sum(w for _, w in pts)
    if s <= 0:
        return []
    # 層内で捕集される割合（裾切り分）を掛けて全体面積 = 1 に
    frac = 1.0 - math.exp(-layer_um / lam)
    return [(e, w / s * frac) for e, w in pts if e > 0.0]


def _apply_mylar(kernel, thickness_um: float):
    """マイラ膜: 全 α が箔を通るのでピークを一様にシフト（散乱は σ に加算）。"""
    air_eq = air_equivalent_mm(thickness_um, MYLAR_DENSITY)
    return [(alpha_energy_after_air(e, air_eq), w) for e, w in kernel]


# ---------------------------------------------------------------------- スペクトル
def _fwhm_at(e_kev: np.ndarray, fwhm_kev: float, e_ref_kev: float) -> np.ndarray:
    return float(fwhm_kev) * np.sqrt(np.maximum(e_kev, 1e-9) / float(e_ref_kev))


def _energy_grid(lo: float, hi: float, step: float) -> np.ndarray:
    n = int(round((hi - lo) / step)) + 1
    return np.linspace(lo, hi, n)


def spectrum(
    sys_: ChainSystem,
    acts_at_t: Dict[str, float],
    radiation: str,
    detector: Optional[Dict[str, Any]] = None,
    tailing: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    detector = dict(detector or {})
    tailing = dict(tailing or {})
    dtype = str(detector.get("type") or ("si" if radiation == "alpha" else "hpge"))
    if dtype == "custom":
        fwhm_kev = float(detector.get("fwhm_kev") or 5.0)
        e_ref_kev = float(detector.get("e_ref_kev") or 1000.0)
        label = "Custom"
    else:
        preset = DETECTOR_PRESETS.get(radiation, {}).get(dtype)
        if preset is None:
            preset = {"fwhm_kev": 5.0, "e_ref_kev": 1000.0}
        fwhm_kev = float(preset["fwhm_kev"])
        e_ref_kev = float(preset["e_ref_kev"])
        label = {"si": "Si PIPS", "hpge": "HPGe", "nai": "NaI(Tl)", "none": "None"}.get(dtype, dtype)

    data = sys_.data
    peaks: List[Dict[str, Any]] = []

    if radiation == "alpha":
        lo, hi = ALPHA_RANGE
        energy = _energy_grid(lo, hi, 1.0)
        counts = np.zeros_like(energy)

        # テーリング設定（α のみ。無指定/無効なら従来どおり単一ガウス）
        td = tailing.get("distance") or {}
        tf = tailing.get("filter") or {}
        tm = tailing.get("mylar") or {}
        use_dist = bool(td.get("enabled")) and float(td.get("distance_mm") or 0) > 0
        use_filt = bool(tf.get("enabled")) and float(tf.get("layer_thickness_um") or 0) > 0
        use_myl = bool(tm.get("enabled")) and float(tm.get("thickness_um") or 0) > 0
        d_mm = float(td.get("distance_mm") or 0.0)
        r_mm = float(td.get("radius_mm") or 0.0)
        lay_um = float(tf.get("layer_thickness_um") or 0.0)
        lam_um = float(tf.get("lambda_um") or 10.0)
        rho_f = float(tf.get("density_gcc") or 0.24)
        myl_um = float(tm.get("thickness_um") or 0.0)
        # マイラ箔のエネルギー散乱（検出器分解能に二乗加算）
        sig_strag = STRAGGLE_COEF * math.sqrt(myl_um * MYLAR_DENSITY) if use_myl else 0.0

        for sym, a in acts_at_t.items():
            nuc = data["nuclides"][sym]
            for e_kev, inten in nuc["alpha_lines"]:
                if not (lo < e_kev < hi):
                    continue
                area = float(a) * float(inten)  # [counts/s]
                if area <= 0:
                    continue
                # カーネル: 線エネルギー → (距離幾何) → (ろ紙深さ) → (マイラ膜)
                kern: List[Tuple[float, float]] = [(float(e_kev), 1.0)]
                if use_dist:
                    kern = [(e2, w1 * w2) for e1, w1 in kern for e2, w2 in _distance_kernel(e1, d_mm, r_mm)]
                if use_filt:
                    kern = [(e2, w1 * w2) for e1, w1 in kern for e2, w2 in _filter_depth_kernel(e1, lay_um, lam_um, rho_f)]
                if use_myl:
                    kern = _apply_mylar(kern, myl_um)
                kern = [(e, w) for e, w in kern if w > 0.0 and e > 0.0]
                if not kern:
                    continue
                esc = sum(w for _, w in kern)
                centroid = sum(e * w for e, w in kern) / esc
                for e, w in kern:
                    if not (lo - 100.0 <= e <= hi):
                        continue
                    sig = float(_fwhm_at(np.array([max(e, 1.0)]), fwhm_kev, e_ref_kev)[0]) / 2.354820045
                    sig = math.sqrt(sig * sig + sig_strag * sig)
                    dens = (area * w) / (sig * math.sqrt(2.0 * math.pi))
                    counts += dens * np.exp(-0.5 * ((energy - e) / sig) ** 2)
                peaks.append({"energy_kev": e_kev, "centroid_kev": centroid, "nuclide": sym,
                              "intensity": float(inten), "activity_bq": float(a),
                              "area_cps": area * esc, "escape_fraction": esc,
                              "tailing": {"distance": use_dist, "filter": use_filt, "mylar": use_myl}})
    elif radiation == "gamma":
        lo, hi = GAMMA_RANGE
        energy = _energy_grid(lo, hi, 0.5)
        counts = np.zeros_like(energy)
        for sym, a in acts_at_t.items():
            nuc = data["nuclides"][sym]
            for e_kev, inten in nuc["gamma_lines"]:
                if not (lo < e_kev < hi):
                    continue
                area = float(a) * float(inten)
                if area <= 0:
                    continue
                sig = _fwhm_at(np.array([e_kev]), fwhm_kev, e_ref_kev)[0] / 2.354820045
                dens = area / (sig * math.sqrt(2.0 * math.pi))
                counts += dens * np.exp(-0.5 * ((energy - e_kev) / sig) ** 2)
                peaks.append({"energy_kev": e_kev, "nuclide": sym, "intensity": float(inten),
                              "activity_bq": float(a), "area_cps": area})
    elif radiation == "beta":
        lo, hi = BETA_RANGE
        energy = _energy_grid(lo, hi, 2.0)
        counts = np.zeros_like(energy)
        for sym, a in acts_at_t.items():
            nuc = data["nuclides"][sym]
            e_max = nuc.get("beta_max_kev")
            fa, fb = branch_fractions(sym, data)
            if not e_max or fb <= 0:
                continue
            e_max = float(e_max)
            area = float(a) * fb  # 全β分岐の放出率 [counts/s]
            if area <= 0:
                continue
            x = np.clip(energy / e_max, 0.0, 1.0)
            # 許容遷移の形状近似 f(E) ∝ sqrt(E)(Emax-E)^2
            shape = np.sqrt(np.maximum(energy, 0.0)) * np.maximum(e_max - energy, 0.0) ** 2
            norm = np.trapezoid(shape, energy)
            if norm <= 0:
                continue
            counts += area * shape / norm
            peaks.append({"energy_kev": e_max, "nuclide": sym, "intensity": float(fb),
                          "activity_bq": float(a), "area_cps": area, "kind": "endpoint"})
    else:
        raise ValueError(f"unknown radiation: {radiation}")

    total_area = float(np.trapezoid(counts, energy))
    peaks.sort(key=lambda p: (-p["area_cps"], p["energy_kev"]))
    return {
        "energy": energy,
        "counts_per_kev": counts,
        "peaks": peaks,
        "total_area_cps": total_area,
        "detector": {"type": dtype, "label": label, "fwhm_kev": fwhm_kev, "e_ref_kev": e_ref_kev},
    }
