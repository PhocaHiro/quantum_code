# secp256k1のECAddとGKZ近似

現行実験の入口は **[paper_ecadd.py](paper_ecadd.py)**、結果の説明は **[reports/paper_ecadd_report.md](reports/paper_ecadd_report.md)** です。
実測失敗率による以前のk探索（95%基準）は **[reports/k_sweep_report.txt](reports/k_sweep_report.txt)**、集計は **[k_sweep_results/analysis.json](k_sweep_results/analysis.json)** です。
固定初期点から32回の点加算を通す追加検証の引継ぎ仕様は **[ECADD32_SPEC.md](ECADD32_SPEC.md)** です（仕様のみ。追加実装・本検証は未実施）。
1点加算の全軌道失敗率を論文の信頼水準で再検証し、新しい標本と事前登録したk候補の結果を `paper_results/` に保存します。32回版や逆元のゼロ判定省略版とは別実験です。
実験の入口、集計、ネイティブ実装、レポート、共通部品を以下の構成で分けています。

```text
ECC/
├── paper_ecadd.py                 # 現行の実回路検証・事前登録・集計
├── semantic_ecadd.py              # 回路展開・入力生成・実回路検証の共通部品
├── sweep_semantic_k.py            # kを指定した追加実験のCLI
├── requirements-kickmix.txt       # ローカル追加依存
├── analysis/                     # 保存結果の集計・レポート生成
│   ├── analyze_semantic_k_sweep.py
│   └── write_paper_ecadd_report.py
├── native/                       # 現行のC++変換器とビルド
│   ├── semantic_native.cpp
│   └── build_semantic_native.py
├── reports/                      # 結果を説明するレポート
│   ├── paper_ecadd_report.md
│   └── k_sweep_report.txt
├── common/                       # 回路展開・検証で共有する部品
│   ├── __init__.py                # プロジェクト位置・依存の読み込み・SHA256
│   ├── planner.py                 # Qualtranの回路分解
│   └── curve.py                   # 曲線定数・照合用の古典点演算
├── tests/                        # 現行テスト・共有の実行補助関数
├── diagnostics/                  # 現行実験の反例・観測失敗の診断
├── paper_results/                # 現行の結果・事前登録・分割標本
├── semantic_results/             # 再利用する回路・メタデータ・算術反例
└── k_sweep_results/              # 追加実験の結果・集計JSON・比較図
```

旧変換器・旧CLI・旧レポート生成器は削除しました。現在のテストは `tests/simulation.py` を共有します。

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

# 現行テスト
../.venv/bin/python -m unittest discover -s tests -t . -v

# 登録済みの実回路検証を再開・再現する。k=22,24,25,26,27も同様。
../.venv/bin/python paper_ecadd.py run --output-dir paper_results/2026-12-13 --k 0

# 保存結果から説明を生成（回路の再実行はしない）
../.venv/bin/python -m analysis.write_paper_ecadd_report --output-dir paper_results/2026-12-13
```

新しい独立試験は別の `--output-dir` を指定して `paper_ecadd.py prepare` で事前登録します。
同じ保存先の再実行は保存済み標本の再読込・再開であり、独立な追試ではありません。
`prepare` は共通の `semantic_results/plan.json`、厳密版・k27/seed1のメタデータ、既存k探索の回路を再利用します。
planや回路バイナリが未転送の場合は生成し、既存メタデータのSHA256と照合します。
完了実験の実行時ソースは `execution_sources.json` に原文とハッシュを保存しています。
整理後もその原本を照合して再集計できますが、実行時からソースが変わった登録に新しい標本を追加することは禁止します。独立した新しい実験を登録してください。
生成したレポートは `reports/` に保存します。ネイティブ拡張 `_semantic_native*.so` は `ECC/` 直下に生成します。

## 結果と診断

| ファイル | 内容 |
|---|---|
| [reports/paper_ecadd_report.md](reports/paper_ecadd_report.md) | 現行の実回路検証結果、単一回路／多重比較の基準、限界、再現手順。 |
| [paper_results/2026-12-13/summary.json](paper_results/2026-12-13/summary.json) | 実測失敗数・信頼上限・Toffoli数・T数の集計。 |
| `paper_results/2026-12-13/configuration.json` / `*/shards/*.json` | 事前登録と全60分割標本の一次記録。 |
| `paper_results/2026-12-13/execution_sources.json` | 実行時ソースの原文とSHA256を保持した来歴データ。実行するコードではない。 |
| `semantic_results/exact.json` / `k27_seed1.json` / 対応する `.kmb` | 現行検証が再利用する回路・メタデータ。旧試験の情報も含むため依存資料として保持。 |
| `semantic_results/plan.json` | Qualtranから展開した共通の中間回路。 |
| [diagnostics/diagnose_semantic_reference.py](diagnostics/diagnose_semantic_reference.py) | 上流のフラグ処理の反例を再現。 |
| `paper_results/2026-12-13/phase_failure_replay.json` | 現行検証で観測した位相だけの失敗を、厳密版と近似版で再実行した診断。 |

診断は次のコマンドで実行します。保存済みのJSONと `.kmb` が必要です。

```sh
../.venv/bin/python -m diagnostics.diagnose_semantic_reference
```

理論誤差予算でkを選んだ旧集計 `semantic_results/summary.json`、旧レポート `reports/semantic_report.txt`、不要な補助seed2/3の結果・回路、旧位相診断出力は削除しました。
現行検証の依存資料と算術反例は保持しています。k探索は理論値だけでなく実回路の失敗を測った別実験なので、その結果も保持しています。
旧レポート生成器、旧位相診断、旧変換器とその専用テスト、理論誤差予算からkを選ぶCLIと専用テストも削除しました。
Montgomery補正・回路展開・入力生成・実回路検証・算術反例の診断は現行で使うため保持しています。
結果JSON内の絶対パスやソースハッシュは実験当時の記録なので、移動前のパスが残っています。
`semantic_native.cpp` は `native/semantic_native.cpp`、集計・レポート生成スクリプトは `analysis/`、説明レポートは `reports/` に移動しています。
`.deps/`、`.build-deps/`、`__pycache__/`、`_semantic_native*.so`、`.kmb`、中間プランはGit管理外です。

## 今回の範囲

座標256ビットのsecp256k1を対象に、通常のToffoliを厳密に保ち、256制御以上の判定を近似します。
Montgomery乗算の内部キャリー・還元符号等を補正したECAdd本体を比較し、外側の点選択QROMは含めません。
現行の採用基準は、102400件の全ECAdd軌道から計算した失敗率の片側上限0.1%以下です。
単一回路の基準ではk=24、6回路の候補選択を補正した基準ではk=25が確認した候補中で最小コストでした。
理論誤差予算を現行の採用基準に使いません。今回も点加算1回であり、32回を連結した結果ではありません。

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

## 無限遠点からの32段検証

`ecadd32.py` は16ビット窓をG側16段、固定Q側16段の順に実行します。
各段の点lookupと、その逆演算を実ゲートで実行します。初期点は無限遠点です。
反点フラグを有限点のx座標一致とy座標反転の両方で制御し、Step 6でフラグを消去します。
進行中の軌道は同じkickmix Simulatorに保持されます。古典参照で求めた中間点は診断に使います。

```sh
# ECC/ で既存の依存環境を利用
../.venv/bin/python native/build_semantic_native.py

# 従来の主要グリッド 0,22,24,25,26,27。--k を繰り返して絞り込める
../.venv/bin/python ecadd32.py prepare ecadd32_results
../.venv/bin/python ecadd32.py register ecadd32_results --stage pilot
../.venv/bin/python ecadd32.py run ecadd32_results --stage pilot
../.venv/bin/python ecadd32.py report ecadd32_results --stage pilot

# pilot報告を確認し、選んだkを1個固定する。ここでは例として25
../.venv/bin/python ecadd32.py register ecadd32_results --stage confirm --k 25
../.venv/bin/python ecadd32.py run ecadd32_results --stage confirm
../.venv/bin/python ecadd32.py report ecadd32_results --stage confirm
```

厳密版を同じ標本数で検証するときは `--stage baseline` を使います。短時間の動作確認には
`--stage smoke --k 0 --shots 16` で登録し、同じstageの `run` と `report` を実行します。
本確認は固定した単一回路に対する独立102,400軌道で、片側Clopper–Pearson上限0.1%が
統計上の採用基準です。予備試験の既定は8,192軌道と候補数補正付き95%上限です。
強制診断は別途記録されます。本確認の登録後に別候補を採用する場合は、全試験の
誤認定予算を事前に配分した別計画が必要です。

`prepare` と `run` は論理コア数と利用可能メモリから並列度を決めます。明示設定は
`--workers` と `--memory-gib` です。`run` はワーカーごとに複数の標本shardで回路を共用し、
`--shards-per-worker` で同時に保持するバッチ数を制限できます。旧環境での実行例は
`run ecadd32_results --stage confirm --workers 1 --low-memory --shards-per-worker 1` です。
中断後に同じ `run` を再実行すると、登録・回路・標本区間が一致する保存済みshardを再利用します。
異なる環境へ移す場合は、依存パッケージのバージョンとkickmixの固定コミットをそろえます。
回路バイナリ用の空き容量も確保してください。32段の外側lookupバイナリだけで約7 GiBです。

### Kaliski逆元の独立検証

```sh
../.venv/bin/python ecadd32_inverse.py ecadd32_inverse_results
```

従来の厳密逆元と固定反復版について、値・位相・一時作業ビットと、compute・利用・adjoint後の
入力復元を確認し、CCX数・T数・量子ビット数を保存します。入力0は最初に1回判定します。
固定反復版を32段にも適用する場合は、別フォルダで `prepare --fixed-inverse` を指定し、
`k=0` の `smoke` または `baseline` で検証できます。
