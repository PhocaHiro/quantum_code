# secp256k1のECAddとGKZ近似

現行実験の入口は **[semantic_ecadd.py](semantic_ecadd.py)**、結果の説明は **[reports/semantic_report.txt](reports/semantic_report.txt)** です。
明示的にkを下げた追加実験は **[reports/k_sweep_report.txt](reports/k_sweep_report.txt)**、集計は **[k_sweep_results/analysis.json](k_sweep_results/analysis.json)** です。
固定初期点から32回の点加算を通す追加検証の引継ぎ仕様は **[ECADD32_SPEC.md](ECADD32_SPEC.md)** です（仕様のみ。追加実装・本検証は未実施）。
実験の入口、集計、ネイティブ実装、レポート、共通部品、旧実験を以下の構成で分けています。

```text
ECC/
├── semantic_ecadd.py              # 現行実験のCLI・回路展開・検証
├── sweep_semantic_k.py            # kを指定した追加実験のCLI
├── requirements-kickmix.txt       # ローカル追加依存
├── analysis/                     # 保存結果の集計・レポート生成
│   ├── analyze_semantic_k_sweep.py
│   └── write_semantic_report.py
├── native/                       # 現行のC++変換器とビルド
│   ├── semantic_native.cpp
│   └── build_semantic_native.py
├── reports/                      # 結果を説明するレポート
│   ├── semantic_report.txt
│   └── k_sweep_report.txt
├── common/                       # 現行・旧実験で共有する部品
│   ├── __init__.py                # プロジェクト位置・依存の読み込み・SHA256
│   ├── planner.py                 # Qualtranの回路分解
│   └── curve.py                   # 曲線定数・照合用の古典点演算
├── tests/                        # 現行テスト・共有の実行補助関数
├── diagnostics/                  # 現行実験の反例・観測失敗の診断
├── semantic_results/             # 現行の結果JSON・回路・中間プラン
├── k_sweep_results/              # 追加実験の結果・集計JSON・比較図
└── legacy/                       # 旧実験のコード・結果・記録
    ├── kickmix/                  # 旧変換器・テスト・各kickmix_*出力
    └── qualtran/                 # 以前のQualtran検証・上流ソース確認
```

現行コードと現行テストは `legacy/` に依存しません。
旧実験も `common/` を使います。旧テストの実行補助関数は `tests/simulation.py` で共有します。
旧実験の実行方法と移動先は **[legacy/README.md](legacy/README.md)** を参照してください。

## 環境と実行方法

以下は `ECC/` ディレクトリから実行します。
既存のPython環境は `../.venv`、追加ライブラリは `.deps/`、C++ビルド用のpybind11は `.build-deps/` にあります。
ビルドにはC++20対応のコンパイラが必要です。現在のビルドスクリプトはmacOS用です。

```sh
# 追加依存のセットアップ（既存環境を分けて保持）
uv --cache-dir /private/tmp/ecc-uv-cache pip install --python ../.venv/bin/python --target .deps -r requirements-kickmix.txt
uv --cache-dir /private/tmp/ecc-uv-cache pip install --python ../.venv/bin/python --target .build-deps pybind11

# 現行変換器のビルド
../.venv/bin/python native/build_semantic_native.py

# 現行テスト（旧変換器のビルドは不要）
../.venv/bin/python -m unittest discover -s tests -t . -v

# 本実験：乱数102400件＋例外5件、厳密版・補助seedは各10240件＋例外5件
../.venv/bin/python semantic_ecadd.py --epsilon 1e-3 --windows 16 \
  --shots 102405 --baseline-shots 10245 --secondary-shots 10245 --seeds 1 2 3

# 保存結果から説明を生成（回路の再実行はしない）
../.venv/bin/python -m analysis.write_semantic_report
```

本実験は既存の `semantic_results/` を上書きします。別に保存する場合は `--output-dir 別名` を指定できます。
レポート生成・診断スクリプトの参照先は `semantic_results/` に固定されています。
レポート生成は結果JSONに環境情報などを追記します。
生成したレポートは `reports/` に保存します。ネイティブ拡張 `_semantic_native*.so` は `ECC/` 直下に生成します。

## 結果と診断

| ファイル | 内容 |
|---|---|
| [reports/semantic_report.txt](reports/semantic_report.txt) | 結果、誤差の意味、上流実装への補正、限界、再現手順。 |
| [semantic_results/summary.json](semantic_results/summary.json) | 全実行の集計。ゲート数、k、T数、失敗数、信頼上限、実験時のソースハッシュ。 |
| `semantic_results/exact.json` / `k27_seed*.json` | 厳密版／近似版の個別結果。失敗例、回路SHA256、seed、ワイヤ対応など。 |
| `semantic_results/*.kmb` | 実行したkickmix回路。大きなビルド生成物。 |
| `semantic_results/plan.json` | Qualtranから展開した中間回路。`--reuse-plan` で再利用可能。 |
| [diagnostics/diagnose_semantic_reference.py](diagnostics/diagnose_semantic_reference.py) | 上流のフラグ処理の反例を再現。 |
| [diagnostics/diagnose_semantic_failure.py](diagnostics/diagnose_semantic_failure.py) | 観測した位相失敗を厳密版と近似版で再実行。 |

診断は次のコマンドで実行します。保存済みのJSONと `.kmb` が必要です。

```sh
../.venv/bin/python -m diagnostics.diagnose_semantic_reference
../.venv/bin/python -m diagnostics.diagnose_semantic_failure
```

整理時には保存済みの結果JSON・回路・中間プランを保持しています。
結果JSON内の絶対パスやソースハッシュは実験当時の記録なので、移動前のパスが残っています。
`semantic_native.cpp` は `native/semantic_native.cpp`、集計・レポート生成スクリプトは `analysis/`、説明レポートは `reports/` に移動しています。
`.deps/`、`.build-deps/`、`__pycache__/`、`_semantic_native*.so`、`.kmb`、中間プランはGit管理外です。

## 今回の範囲

座標256ビットのsecp256k1を対象に、通常のToffoliを厳密に保ち、256制御以上の判定を近似します。
Montgomery乗算の内部キャリー・還元符号等を補正したECAdd本体を比較し、外側の点選択QROMは含めません。
εは16回分の追加近似誤差を乱数平均チャネルで評価する予算です。実シミュレーションは点加算1回です。
ε=`1e-3` ではk=27、今回の合成モデルによるT数削減は約4.608%です。
kickmixの観測失敗率とこのεの違いはレポートに記載しています。

## kを下げた追加実験

`sweep_semantic_k.py` はdiamond距離からkを選ぶ代わりに、指定したkの実回路を生成して公式kickmixで検証します。
探索用の `pilot` と、別の入力・測定乱数を使う `confirm` / `refine` を分け、各stageの実行条件を先に保存します。
元の `semantic_results/` は読み取りだけで、新しい回路・結果は `k_sweep_results/` に保存します。

```sh
# 新しい保存先で広く探索。失敗数は出力ビット・位相・最終補助ビットの不一致の和集合。
../.venv/bin/python sweep_semantic_k.py --stage pilot \
  --k 0 8 12 16 18 20 21 22 23 24 27 --random-shots 8192 \
  --output-dir k_sweep_results_new

# 保存結果を再集計。複数のseed用サブディレクトリも一括で読み取る。
../.venv/bin/python -m analysis.analyze_semantic_k_sweep
```

実際に使った確認コマンドは [reports/k_sweep_report.txt](reports/k_sweep_report.txt) に記録しています。
同じstageを異なる条件で上書きせず、条件を変える場合は別の `--output-dir` を使います。
今回の整理でもソースの配置・ハッシュが変わるため、追加実験には新しい保存先を指定してください。
保存済みstageの条件・ハッシュは当時の記録を保持し、その結果は従来どおり再集計できます。
例外5件を二項標本から除外し、回路seedごとにClopper–Pearson上限を計算して、多重比較を補正します。
[比較図](k_sweep_results/tradeoff.png) は観測失敗率とT数削減の関係を示します。

許容する局所失敗率に加え、16回・32回の反復利用と再実行を含むT数を比較しています。
kickmixの軌道失敗率から位相推定全体の成功率を直接計算することはできず、レポート中の独立軌道モデルは比較用です。
通常の2制御Toffoliを厳密に保つという置換範囲は前回と同じです。
