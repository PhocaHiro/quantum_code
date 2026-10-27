# secp256k1のECAddとGKZ近似：ファイル案内

今回の実装の入口は **`semantic_ecadd.py`**、結果の説明は **[semantic_report.txt](semantic_report.txt)** です。
`semantic_*` が今回の実験です。`kickmix_*` には旧実験と、現行でも使う共通部品が混在しています。

## 今回使うファイル

| ファイル | 役割 |
|---|---|
| [semantic_ecadd.py](semantic_ecadd.py) | 実行入口。Qualtranの回路展開、多重制御判定の抽出、εからのk決定、公式kickmixによる検証・結果保存。 |
| [semantic_native.cpp](semantic_native.cpp) | GKZのランダムパリティ近似を実回路に変換し、kickmix形式の`.kmb`を出力するC++実装。シミュレーション自体は公式kickmixが行う。 |
| [build_semantic_native.py](build_semantic_native.py) | C++実装を`_semantic_native*.so`にビルドする。 |
| [kickmix_ecadd.py](kickmix_ecadd.py) | **現行でも必要。** `semantic_ecadd.py`が回路展開の共通部品`Planner`、曲線定数、照合用の古典点演算などをimportする。直接実行するCLIは旧実験用。 |
| [write_semantic_report.py](write_semantic_report.py) | 保存済みの`semantic_results/`からレポートを生成し、JSONに環境情報などを追記する。回路の再実行はしない。 |
| [requirements-kickmix.txt](requirements-kickmix.txt) | ローカル追加依存のkickmixとNumPyのバージョン指定。 |

既存のPython環境は`../.venv`、追加ライブラリは`.deps/`、C++ビルド用のpybind11は`.build-deps/`にあります。
`_semantic_native*.so`はビルド生成物です。

## 結果を見る場所

| ファイル | 内容 |
|---|---|
| [semantic_report.txt](semantic_report.txt) | まず読む説明。結果、誤差の意味、上流実装への補正、限界、再現手順。 |
| [semantic_results/summary.json](semantic_results/summary.json) | 全実行の集計。ゲート数、k、T数、失敗数、信頼上限、ソースのハッシュ。 |
| `semantic_results/exact.json` / `k27_seed*.json` | 厳密版／近似版の個別結果。失敗例、回路SHA-256、seed、ワイヤ対応など。 |
| `semantic_results/*.kmb` | 実際に実行したkickmix回路。大きなバイナリファイル。 |
| `semantic_results/plan.json` | Qualtranから展開した中間回路。`--reuse-plan`で再利用できる。 |

### 診断・テスト

| ファイル | 役割 |
|---|---|
| [diagnose_semantic_reference.py](diagnose_semantic_reference.py) | 近似なしでも残る上流のフラグ処理の反例を再現。結果は`semantic_results/reference_counterexample.json`。 |
| [diagnose_semantic_failure.py](diagnose_semantic_failure.py) | 主検証で観測した位相失敗の入力を、厳密版と近似版で再実行。結果は`semantic_results/observed_failure_diagnosis.json`。 |
| [test_semantic_ecadd.py](test_semantic_ecadd.py) | 今回の近似、通常Toffoliの厳密性、乗算の内部キャリー、測定位相、誤差予算などのテスト。 |
| [test_kickmix_ecadd.py](test_kickmix_ecadd.py) | 共通部品のテスト。**現行テストもこのファイルの実行補助関数をimportする。** |
| `kickmix_native.cpp` / `build_kickmix_native.py` / `_kickmix_native*.so` | 旧変換器とそのビルド。`test_kickmix_ecadd.py`経由で現行テストにも必要。現行の本実験は`_semantic_native`を使う。 |

## 実行方法

以下はこの`ECC/`ディレクトリから、セットアップ済みの環境で実行します。

```sh
# C++を変更した場合の再ビルド
../.venv/bin/python build_kickmix_native.py
../.venv/bin/python build_semantic_native.py

# テスト
../.venv/bin/python -m unittest test_kickmix_ecadd test_semantic_ecadd -v

# 今回の本実験を再実行：乱数102400件＋例外5件、補助seed等は各10240件＋例外5件
../.venv/bin/python semantic_ecadd.py --epsilon 1e-3 --windows 16 \
  --shots 102405 --baseline-shots 10245 --secondary-shots 10245 --seeds 1 2 3

# 保存結果から説明を生成
../.venv/bin/python write_semantic_report.py
```

本実験の再実行は既存の`semantic_results/`を上書きします。別に保存する場合は`--output-dir 別名`を指定できます。
ただし、レポート生成・診断スクリプトの参照先は現在`semantic_results/`に固定されています。

## 旧実験・以前からあるファイル

- `diagnose_kickmix_baseline.py`、`analyze_kickmix_results.py`、`write_kickmix_report.py`：旧実験の診断・集計用。今回の結果を確認する際は使いません。
- `kickmix_results/`、`kickmix_corrected/`、`kickmix_small/`、`kickmix_small_check/`、`kickmix_report.txt`：旧実験の出力。**0.0303%という旧結論は撤回済み**です。
- `verify_ecadd.py`、`ecadd_results.json`、`ecadd_summary.json`、`upstream_identity.json`：以前のQualtran検証とソース確認の記録。今回のkickmix本実験の入口・出力ではありません。

## 今回の範囲

座標256ビットのsecp256k1を対象に、通常のToffoliを厳密に保ち、256制御以上の判定を近似します。
Montgomery乗算の内部キャリー・還元符号等を補正したECAdd本体を比較し、外側の点選択QROMは含めません。
εは16回分の追加近似誤差を乱数平均チャネルで評価する予算です。実シミュレーションは点加算1回で、16回を連結したものではありません。
ε=`1e-3`ではk=27、今回の合成モデルによるT数削減は約4.608%です。kickmixの観測失敗率とこのεの違いはレポートに記載しています。
