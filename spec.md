# radon-chain 実装仕様 v1.0 (2026-10-21)

ラドン・トロン壊変系列の時間発展可視化 + エネルギースペクトル + 壊変図式。
Docker 1コンテナ、ポート 8096、オフライン動作（CDN不使用）。

## 物理

- 壊変計算は行列指数関数 expm(At)。Batemanの解析解は使わない（分岐で破綻するため）。
- 核データは `data/nuclides.json` のみから読む。コードに数値を埋めない。
- 内部は原子数N、表示はBq（A = λN）。
- 時刻グリッドは対数等間隔（半減期が164µs〜22年の11桁にまたがるため）。
- t=0は対数軸に置けないので、時刻グリッドは t_min=0.1s から始める（UIで明記）。
- 供給モード（ガスの流入）: none / constant（A_s Bqで流入継続）/ decay_feed（指数減衰しながら流入、時定数指定）。
  供給がある場合は Duhamel 積分または数値積分（solve_ivp, rtol=1e-8）で解く。
  供給なしの expm 結果と数値積分が一致することをテストで確認（同一条件で差 <0.1%）。

## 初期条件

- 既定は「平衡」: `chains.*.equilibrium_A0` の値をそのまま初期アクティビティとする。
  （短寿命娘核が親と同活動量。Pb-210以下の長寿命核は0スタート）
- もう一択は「純ガス」: ガスのみ A0=10000 Bq、娘は0。
- 初期総活動は 10000 Bq を基準（UIで変更可）。

## API

- GET  /api/chains → 核データ一式（chains + nuclides）
- POST /api/decay → {chain, mode: pure|equilibrium, A0, supply: {type, rate_bq, tau_s}, t_min_s, t_max_s, n_points} → {times[], activities{nuclide:[]}, totals{alpha[], beta[], gamma[]}}
- POST /api/spectrum → {chain, mode, A0, supply, t_s, radiation: alpha|beta|gamma, detector: {type: hpge|nai|si}|{fwhm_kev, e_ref_kev}} → {energy[], counts_per_kev[]}

## 検証（必須・完了報告に実行結果を添える）

回帰テスト（pure, Rn-222 10000 Bq）。許容差 ±1%:

| t | Rn-222 | Po-218 | Pb-214 | Bi-214 | Po-214 |
|---|--------|--------|--------|--------|--------|
| 60 s | 9999 | 2005 | 26.7 | 0.31 | 0.31 |
| 3600 s | 9925 | 9930 | 7572 | 4906 | 4906 |
| 86400 s | 8342 | 8347 | 8387 | 8418 | 8418 |

- t=86400: Pb-210 0.746, Bi-210 0.048, Po-210 8.0e-5
- t=30 d: Pb-210 4.685, Bi-210 4.459, Po-210 0.394
- Rn-222 chain equilibrium モード: t=1hで全短寿命核が10000 Bq前後（Rn-222減衰分だけ緩やかに低下）
- pure, Rn-220 10000 Bq: t=60s → Rn-220 4733, Po-216 4745, Pb-212 7.6。t=1800s → Rn-220≈0, Pb-212 14.07, Bi-212 3.99, Tl-208 1.24。t=36000s → Pb-212 7.58, Bi-212 8.36, Po-212 5.35, Tl-208 3.02（Tl-208/Bi-212=0.359 は分岐比と一致）。
- Rn-219 chain: t=1hで Bi-211≈0。Bi-211壊変後、Tl-207積算生成 = Po-211積算生成 × (0.99724/0.00276) を確認。
- ガンマ合計: Rn-220 chain equilibrium で t=10h の Tl-208 活動 × 0.9975 × 2614.5 keV の線がγスペクトル2614.5keVに立つこと。

E2E:
- `docker compose up -d --build` 成功
- `curl -s localhost:8096/` が200でHTMLを返す
- `curl -s localhost:8096/api/chains` がJSONを返す
- 上記回帰値をAPIレスポンスに対してpythonで検証するスクリプトを tests/test_regression.py に置き、通ること
- restart: unless-stopped

## UI（画面品質を最重視）

単一HTML + Plotly.js を同梱（CDN不使用。`pip install plotly` して site-packages から plotly.min.js をコピーするのが確実）。

### ページ1: 時間発展
- 横軸=時間(秒/分/時/日/年を自動切替、log/linearトグル)、縦軸=Bq(log/linearトグル)。
- 核種ごとの曲線。色は壊変モードで決める: α=赤系、β=青系、mixed=オレンジ。安定核種は描かない。
- γ線を出す核種には緑の点マーカーを重ね、γ線強度に比例して点の大きさを変える。
- 「放射線種別合計」トグル: α活動合計(赤)/β活動合計(青)/γ線放出率合計(緑, photons/s) の3本。
- チェーン選択（Rn-222 / Rn-220 / Rn-219）、初期条件（平衡/純ガス）、初期活動、供給モード、時間範囲プリセット（3h/24h/30d/1y/10y+カスタム）。
- カーソルhover時刻をスペクトルページに引き継ぐ（クエリパラメータかlocalStorage）。

### ページ2: スペクトル
- 時刻スライダー（logスケール）+ 数値入力。その時刻の activities を計算して使う。
- タブで α / β / γ を切替。
  - α: 4〜9 MeV。離散線をガウス畳み込み。検出器プリセット: HPGe(FWHM 15keV @5.5MeV) / Si PIPS(20keV @5.5MeV) / カスタム。
  - γ: 0〜2.8 MeV。プリセット: HPGe(1.5keV @1332) / NaI(Tl)(7% @662) / カスタム。
  - β: 0〜3.5 MeV。許容遷移の形状近似 f(E) ∝ √E·(Emax−E)² で描く。端点は nuclides.json の beta_max_kev。画面に「βは近似」と明記。
- 縦軸 counts/s/keV。寄与核種を凡例に表示し、カーソルで各峰の核種帰属がわかるようにする。

### ページ3: 壊変図式
- 系列の分岐をSVG/HTMLで図示。ノード=核種（半減期つき）、矢印=壊変（α=赤、β=青、分岐は二本）。
- 3チェーンをタブ切替。

### デザイン
- 日本語UI。モダンで落ち着いたダークテーマ。余白・タイポグラフィを丁寧に。
- ヘッダにアプリ名「壊変系列ビューア RadonChain」。

## 構成

```
radon-chain/
  docker-compose.yml   (port 8096, restart unless-stopped)
  Dockerfile           (python:3.12-slim, pip: fastapi uvicorn numpy scipy plotly)
  data/nuclides.json   (作成済み・変更しないこと)
  app/main.py          (FastAPI)
  app/physics.py       (expm, 供給込みソルバ)
  static/index.html + app.js + plotly.min.js
  tests/test_regression.py
```

## 落とし穴（実装時に注意）

- Po-214 の半減期 164µs と Pb-210 の 22年が混在する。対数時刻グリッド必須。
- equilibrium モードでPo-214のA0=10000は「活動量」として与える。原子数への変換は λ で割る（Po-214は桁が爆発するので float で問題ないが expm の入力は原子数）。
- γ合計は「光子放出率(photon/s)」であり Bq ではない。軸ラベルを区別する。
- Bi-212/Bi-211 は mixed。曲線色はオレンジ系1色、α合計とβ合計には分岐比で両方に効く。
