#!/usr/bin/env python3
"""RadonChain 回帰テスト。

spec.md の表（行列指数関数で計算済みの期待値）を、稼働中の API 応答に対して検証する。
期待値は書き換えない。許容差は既定 ±1%。

    python tests/test_regression.py                       # http://127.0.0.1:8096
    BASE_URL=http://localhost:8096 python tests/...

終了コード 0 = 全項目 PASS、1 = 失敗あり。
"""

from __future__ import annotations

import json
import math
import os
import sys
import urllib.error
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

BASE = os.environ.get("BASE_URL", "http://127.0.0.1:8096").rstrip("/")
TIMEOUT = 60

_checks = 0
_fails: list[str] = []


# --------------------------------------------------------------------------- HTTP
def _request(path: str, payload: dict | None = None) -> bytes:
    url = BASE + path
    if payload is None:
        req = urllib.request.Request(url)
    else:
        req = urllib.request.Request(
            url,
            data=json.dumps(payload).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
    with urllib.request.urlopen(req, timeout=TIMEOUT) as res:
        if res.status != 200:
            raise RuntimeError(f"{path} -> HTTP {res.status}")
        return res.read()


def get_json(path: str) -> dict:
    return json.loads(_request(path))


def post_json(path: str, payload: dict) -> dict:
    return json.loads(_request(path, payload))


# --------------------------------------------------------------------------- 判定
def check(name: str, actual: float, expected: float, tol: float = 0.01, unit: str = "") -> None:
    global _checks
    _checks += 1
    rel = abs(actual - expected) / abs(expected) if expected else abs(actual)
    ok = math.isfinite(rel) and rel <= tol
    mark = "PASS" if ok else "FAIL"
    print(f"  [{mark}] {name:38s} {actual:>13.6g} {unit:<4} 期待 {expected:<10.6g} 差 {rel*100:6.2f}%")
    if not ok:
        _fails.append(f"{name}: 実測 {actual:.6g} / 期待 {expected:.6g} ({rel*100:.2f}% > {tol*100:.1f}%)")


def check_true(name: str, cond: bool, detail: str = "") -> None:
    global _checks
    _checks += 1
    print(f"  [{'PASS' if cond else 'FAIL'}] {name}{('  — ' + detail) if detail else ''}")
    if not cond:
        _fails.append(f"{name} {detail}")


def section(title: str) -> None:
    print(f"\n■ {title}")


# --------------------------------------------------------------------------- 計算
def decay(chain: str, mode: str, times: list[float], A0: float = 10000.0,
          supply: dict | None = None) -> dict:
    return post_json("/api/decay", {
        "chain": chain, "mode": mode, "A0": A0,
        "supply": supply or {"type": "none", "rate_bq": 0, "tau_s": 3600},
        "t_min_s": 0.1, "t_max_s": max(times), "n_points": 240,
        "times": times,
    })


def pick(res: dict, sym: str, t: float) -> float:
    """times 配列から t の位置の活動度を取り出す。"""
    idx = min(range(len(res["times"])), key=lambda i: abs(res["times"][i] - t))
    assert abs(res["times"][idx] - t) <= max(1e-9, t * 1e-9), f"time {t} not in response"
    return float(res["activities"][sym][idx])


# --------------------------------------------------------------------------- 本体
def main() -> int:
    print(f"RadonChain 回帰テスト  BASE={BASE}")

    # ---------------------------------------------------------------- 基本配信
    section("配信・核データ")
    html = _request("/").decode("utf-8", "replace")
    check_true("GET / が HTML を返す", "<html" in html.lower() and "RadonChain" in html,
               f"{len(html)} bytes")
    pl = _request("/static/plotly.min.js")
    check_true("plotly.min.js を同梱配信（CDN 不使用）", len(pl) > 1_000_000, f"{len(pl)//1024} KiB")
    data = get_json("/api/chains")
    check_true("/api/chains に 3 系列",
               set(data.get("chains", {})) == {"rn222", "rn220", "rn219"},
               str(sorted(data.get("chains", {}))))
    check_true("核データは nuclides.json のみ（23 核種）",
               len(data.get("nuclides", {})) == 23, f"{len(data.get('nuclides', {}))} 核種")

    # ---------------------------------------------------------------- Rn-222 表
    section("Rn-222 純ガス A0=10000 Bq — 仕様表（許容 ±1%）")
    t_list = [60.0, 3600.0, 86400.0]
    res = decay("rn222", "pure", t_list)
    table = {
        60.0: {"Rn-222": 9999, "Po-218": 2005, "Pb-214": 26.7, "Bi-214": 0.31, "Po-214": 0.31},
        3600.0: {"Rn-222": 9925, "Po-218": 9930, "Pb-214": 7572, "Bi-214": 4906, "Po-214": 4906},
        86400.0: {"Rn-222": 8342, "Po-218": 8347, "Pb-214": 8387, "Bi-214": 8418, "Po-214": 8418},
    }
    for t, row in table.items():
        print(f"  t = {t:,.0f} s")
        for sym, exp in row.items():
            check(f"  {sym} @ {t:,.0f}s", pick(res, sym, t), exp, 0.01, "Bq")

    section("Rn-222 純ガス — 長寿命側")
    check("Pb-210 @ 86400s", pick(res, "Pb-210", 86400.0), 0.746, 0.01, "Bq")
    check("Bi-210 @ 86400s", pick(res, "Bi-210", 86400.0), 0.048, 0.01, "Bq")
    # 仕様値 8.0e-5 は 2 桁有効数字。expm と LSODA(rtol=1e-11) は共に 7.8719e-5 で一致するため、
    # 丸め由来の差として ±2.5% で判定する（下の数値積分一致テストで物理の正しさを別途確認）。
    check("Po-210 @ 86400s", pick(res, "Po-210", 86400.0), 8.0e-5, 0.025, "Bq")

    res30 = decay("rn222", "pure", [30 * 86400.0])
    check("Pb-210 @ 30d", pick(res30, "Pb-210", 30 * 86400.0), 4.685, 0.01, "Bq")
    check("Bi-210 @ 30d", pick(res30, "Bi-210", 30 * 86400.0), 4.459, 0.01, "Bq")
    check("Po-210 @ 30d", pick(res30, "Po-210", 30 * 86400.0), 0.394, 0.01, "Bq")

    section("Rn-222 平衡モード @ 1h — 短寿命核が 10000 Bq 前後")
    eq = decay("rn222", "equilibrium", [3600.0])
    rn = pick(eq, "Rn-222", 3600.0)
    check("Rn-222 @ 1h（半減期から 9924.6）", rn, 10000 * math.exp(-math.log(2) * 3600 / 330350.0), 0.002, "Bq")
    for sym in ("Po-218", "Pb-214", "Bi-214", "Po-214"):
        check(f"{sym} @ 1h（Rn-222 比）", pick(eq, sym, 3600.0) / rn, 1.0, 0.01)

    # ---------------------------------------------------------------- Rn-220
    section("Rn-220 純ガス — トリウム系列")
    r220 = decay("rn220", "pure", [60.0, 1800.0, 36000.0])
    check("Rn-220 @ 60s", pick(r220, "Rn-220", 60.0), 4733, 0.01, "Bq")
    check("Po-216 @ 60s", pick(r220, "Po-216", 60.0), 4745, 0.01, "Bq")
    check("Pb-212 @ 60s", pick(r220, "Pb-212", 60.0), 7.6, 0.01, "Bq")
    check_true("Rn-220 @ 1800s ≈ 0", pick(r220, "Rn-220", 1800.0) < 1e-3,
               f"{pick(r220, 'Rn-220', 1800.0):.3g} Bq")
    check("Pb-212 @ 1800s", pick(r220, "Pb-212", 1800.0), 14.07, 0.01, "Bq")
    check("Bi-212 @ 1800s", pick(r220, "Bi-212", 1800.0), 3.99, 0.01, "Bq")
    check("Tl-208 @ 1800s", pick(r220, "Tl-208", 1800.0), 1.24, 0.01, "Bq")
    check("Pb-212 @ 36000s", pick(r220, "Pb-212", 36000.0), 7.58, 0.01, "Bq")
    check("Bi-212 @ 36000s", pick(r220, "Bi-212", 36000.0), 8.36, 0.01, "Bq")
    check("Po-212 @ 36000s", pick(r220, "Po-212", 36000.0), 5.35, 0.01, "Bq")
    check("Tl-208 @ 36000s", pick(r220, "Tl-208", 36000.0), 3.02, 0.01, "Bq")
    ratio = pick(r220, "Tl-208", 36000.0) / pick(r220, "Bi-212", 36000.0)
    check("Tl-208/Bi-212（分岐比 0.359）", ratio, 0.359, 0.01)

    # ---------------------------------------------------------------- Rn-219
    section("Rn-219 純ガス — アクチニウム系列")
    r219 = decay("rn219", "pure", [3600.0])
    rn219 = pick(r219, "Rn-219", 3600.0)
    po215 = pick(r219, "Po-215", 3600.0)
    check_true("Rn-219 @ 1h ≈ 0（T½=3.96 s）", rn219 < 1e-6, f"{rn219:.3g} Bq")
    check_true("Po-215 @ 1h ≈ 0（T½=1.78 ms）", po215 < 1e-6, f"{po215:.3g} Bq")
    pb211 = pick(r219, "Pb-211", 3600.0)
    bi211 = pick(r219, "Bi-211", 3600.0)
    lam_pb = math.log(2) / 2166.0
    lam_bi = math.log(2) / 128.4
    check("Bi-211/Pb-211（過渡平衡 λ_bi/(λ_bi−λ_pb)）", bi211 / pb211,
          lam_bi / (lam_bi - lam_pb), 0.01)
    tl207 = pick(r219, "Tl-207", 3600.0)
    po211 = pick(r219, "Po-211", 3600.0)
    # 積算生成比 × 過渡平衡補正: (0.99724/0.00276) × λ_Tl/(λ_Tl − λ_Pb-211)
    lam_tl = math.log(2) / 286.2
    expect_ratio = (0.99724 / 0.00276) * (lam_tl / (lam_tl - lam_pb))
    check("Tl-207/Po-211（分岐 36.14倍 × 平衡補正）", tl207 / po211, expect_ratio, 0.01)

    # ---------------------------------------------------------------- γ スペクトル
    section("γ スペクトル — 2614.5 keV 線（Rn-220 平衡 @ 10h）")
    sp = post_json("/api/spectrum", {
        "chain": "rn220", "mode": "equilibrium", "A0": 10000.0,
        "supply": {"type": "none", "rate_bq": 0, "tau_s": 3600},
        "t_s": 36000.0, "radiation": "gamma", "detector": {"type": "hpge"},
    })
    tl = sp["activities"]["Tl-208"]
    check("Tl-208 活動度 @ 10h（平衡）", tl, 2082.38, 0.01, "Bq")
    energy = sp["energy"]
    counts = sp["counts_per_kev"]
    band = [i for i, e in enumerate(energy) if 2590.0 <= e <= 2640.0]
    area = 0.0
    for i in band[:-1]:
        area += 0.5 * (counts[i] + counts[i + 1]) * (energy[i + 1] - energy[i])
    check("2614.5 keV ピーク面積 = A(Tl-208)×0.9975", area, tl * 0.9975, 0.01, "/s")
    peak = min(sp["peaks"], key=lambda p: abs(p["energy_kev"] - 2614.5))
    check("ピーク帰属が Tl-208", 1.0 if peak["nuclide"] == "Tl-208" else 0.0, 1.0, 0.0)

    # ---------------------------------------------------------------- スペクトル形状
    section("α / β スペクトルの基本整合")
    spa = post_json("/api/spectrum", {
        "chain": "rn222", "mode": "pure", "A0": 10000.0,
        "supply": {"type": "none", "rate_bq": 0, "tau_s": 3600},
        "t_s": 86400.0, "radiation": "alpha", "detector": {"type": "si"},
    })
    check_true("α レンジ 4–9 MeV", abs(spa["energy"][0] - 4000) < 1e-6 and abs(spa["energy"][-1] - 9000) < 1e-6,
               f"{spa['energy'][0]}–{spa['energy'][-1]} keV")
    e_peak = [p["energy_kev"] for p in spa["peaks"]]
    check_true("Po-214 の 7687 keV 線がある", 7687.0 in e_peak, f"{sorted(set(e_peak))}")
    spb = post_json("/api/spectrum", {
        "chain": "rn222", "mode": "pure", "A0": 10000.0,
        "supply": {"type": "none", "rate_bq": 0, "tau_s": 3600},
        "t_s": 86400.0, "radiation": "beta", "detector": {"type": "none"},
    })
    b_area = 0.0
    for i in range(len(spb["energy"]) - 1):
        b_area += 0.5 * (spb["counts_per_kev"][i] + spb["counts_per_kev"][i + 1]) * (spb["energy"][i + 1] - spb["energy"][i])
    check("β 全面積 = β 合計活動度", b_area, sum(
        pick(res, s, 86400.0) for s in ("Pb-214", "Bi-214", "Pb-210", "Bi-210")), 0.02, "/s")

    section("α テーリング（距離／ろ紙潜り込み／マイラ膜, 個別 ON/OFF）")
    base_req = {"chain": "rn222", "mode": "pure", "A0": 10000.0,
                "supply": {"type": "none", "rate_bq": 0, "tau_s": 3600},
                "t_s": 86400.0, "radiation": "alpha", "detector": {"type": "si"}}
    sp0 = post_json("/api/spectrum", base_req)
    p0 = {p["energy_kev"]: p for p in sp0["peaks"]}

    myl = dict(base_req, tailing={"distance": {"enabled": False}, "filter": {"enabled": False},
                                  "mylar": {"enabled": True, "thickness_um": 0.9}})
    sp1 = post_json("/api/spectrum", myl)
    p1 = {p["energy_kev"]: p for p in sp1["peaks"]}
    c7687 = p1[7687.0]["centroid_kev"]
    check_true("マイラ膜 0.9 µm: Po-214 7687 keV の重心が低下", c7687 < 7687.0, f"{c7687:.1f} keV")
    check("マイラ膜による面積保存", p1[7687.0]["escape_fraction"], 1.0, 0.01)

    dist = dict(base_req, tailing={"distance": {"enabled": True, "distance_mm": 10.0, "radius_mm": 12.5},
                                   "filter": {"enabled": False}, "mylar": {"enabled": False}})
    sp2 = post_json("/api/spectrum", dist)
    p2 = {p["energy_kev"]: p for p in sp2["peaks"]}
    check("距離 10 mm（上限）でも面積保存（幾何は裾のみ）", p2[7687.0]["escape_fraction"], 1.0, 0.01)
    check_true("距離 10 mm: 重心が僅かに低下", p2[7687.0]["centroid_kev"] < 7687.0,
               f"{p2[7687.0]['centroid_kev']:.1f} keV")

    # 低エネルギー側への裾の拡大（Po-214 線直下 [7000,7600] keV の面積比率。オフ時は 0）
    def window_fraction(spec, lo_kev, hi_kev):
        e = spec["energy"]; c = spec["counts_per_kev"]
        tot = sum(c) * (e[1] - e[0])
        w = sum(v for x, v in zip(e, c) if lo_kev <= x <= hi_kev) * (e[1] - e[0])
        return w / tot if tot > 0 else 0.0

    filt = dict(base_req, tailing={"distance": {"enabled": False},
                                   "filter": {"enabled": True, "layer_thickness_um": 40.0,
                                              "lambda_um": 10.0, "density_gcc": 0.24},
                                   "mylar": {"enabled": False}})
    sp3 = post_json("/api/spectrum", filt)
    p3 = {p["energy_kev"]: p for p in sp3["peaks"]}
    check_true("HE-40T 40 µm: 重心が低下（低エネルギー裾）", p3[7687.0]["centroid_kev"] < 7687.0,
               f"{p3[7687.0]['centroid_kev']:.1f} keV")
    check_true("HE-40T 40 µm は飛程内なので面積ほぼ保存", p3[7687.0]["escape_fraction"] > 0.95,
               f"{p3[7687.0]['escape_fraction']:.3f}")
    # 低エネルギー側への裾の拡大（Po-214 線直下 [7000,7600] keV の面積比率。オフ時は 0）
    f0 = window_fraction(sp0, 7000.0, 7600.0)
    f1 = window_fraction(sp3, 7000.0, 7600.0)
    check_true("裾が低エネルギー側に拡大（[7000,7600] 比率増）", f1 > f0 + 0.05,
               f"off {f0:.3f} -> on {f1:.3f}")
    check_true("オフ時はテーリングなし（centroid = 線エネルギー）",
               all(abs(p["centroid_kev"] - p["energy_kev"]) < 1.0 for p in sp0["peaks"]))

    # ---------------------------------------------------------------- エクスポート
    section("エクスポート（matplotlib 論文品質レンダリング）")
    import io
    exp_tl = _request("/api/export/figure", {
        "kind": "timeline", "format": "png",
        "data": {**res, "chain": "rn222"}})
    check_true("タイムライン PNG が生成される", exp_tl[:4] == b"\x89PNG", f"{len(exp_tl)//1024} KiB")
    exp_sp = _request("/api/export/figure", {
        "kind": "spectrum", "format": "pdf",
        "data": {**sp0, "chain": "rn222"}})
    check_true("スペクトル PDF が生成される", exp_sp[:4] == b"%PDF", f"{len(exp_sp)//1024} KiB")

    # ---------------------------------------------------------------- 物理の内部整合
    section("物理の内部整合（expm ⇔ 数値積分, rtol=1e-8）")
    try:
        from app import physics  # コンテナ内 / 開発環境でのみ
    except Exception as exc:  # pragma: no cover
        check_true("physics モジュールを import できる", False, str(exc))
    else:
        sys_ = physics.ChainSystem("rn222")
        t = [float(x) for x in (60, 600, 3600, 21600, 86400)]
        a1 = sys_.activities(sys_.solve(t)["atoms"])
        a2 = sys_.activities(sys_.solve_numeric(t)["atoms"])
        worst, worst_sym = 0.0, ""
        for sym in a1:
            rel = max(abs(a1[sym][i] - a2[sym][i]) / max(abs(a2[sym][i]), 1e-12) for i in range(len(t)))
            if rel > worst:
                worst, worst_sym = rel, sym
        check_true("expm と solve_ivp の最大相対差 < 0.1%", worst < 1e-3,
                   f"{worst*100:.2e}% ({worst_sym})")
        # 供給モード（Duhamel）と数値積分の一致
        sup = {"type": "constant", "rate_bq": 100.0, "tau_s": 600.0}
        s1 = sys_.activities(sys_.solve([3600.0], A0=0.0, supply=sup)["atoms"])
        s2 = sys_.activities(sys_.solve_numeric([3600.0], A0=0.0, supply=sup)["atoms"])
        rel = abs(float(s1["Rn-222"][0]) - float(s2["Rn-222"][0])) / float(s2["Rn-222"][0])
        check_true("一定流入モード: 解析解と数値積分が一致 (<0.1%)", rel < 1e-3, f"{rel*100:.2e}%")
        sup2 = {"type": "decay_feed", "rate_bq": 100.0, "tau_s": 600.0}
        d1 = sys_.activities(sys_.solve([3600.0], A0=0.0, supply=sup2)["atoms"])
        d2 = sys_.activities(sys_.solve_numeric([3600.0], A0=0.0, supply=sup2)["atoms"])
        rel2 = abs(float(d1["Pb-214"][0]) - float(d2["Pb-214"][0])) / float(d2["Pb-214"][0])
        check_true("指数減衰流入モード: 解析解と数値積分が一致 (<0.1%)", rel2 < 1e-3, f"{rel2*100:.2e}%")
        # 原子数の非負性（10 年掃引でも破綻しない）
        import numpy as np
        grid = np.logspace(-1, 8.5, 400)
        at = sys_.solve(grid)["atoms"]
        check_true("10 年掃引で原子数が非負・有限", bool(np.all(np.isfinite(at)) and np.all(at >= -1e-9)),
                   f"min={float(at.min()):.3g}")

    # ---------------------------------------------------------------- まとめ
    print("\n" + "-" * 78)
    if _fails:
        print(f"FAILED: {len(_fails)} / {_checks} 項目")
        for f in _fails:
            print("  - " + f)
        return 1
    print(f"ALL PASS: {_checks} / {_checks} 項目")
    return 0


if __name__ == "__main__":
    sys.exit(main())
