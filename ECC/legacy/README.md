# 旧実験と検証記録

現行の `semantic_*` 実験より前のコードと出力を保存しています。
現行の入口は [../semantic_ecadd.py](../semantic_ecadd.py)、結果は [../reports/semantic_report.txt](../reports/semantic_report.txt) です。

## kickmix/

旧変換器、旧CLI、診断・集計・レポート生成、旧テストをまとめています。
**0.0303%という旧結論は撤回済み**です。通常Toffoliまで近似し、大きな判定を一部取り逃していた実験です。

`kickmix_results/`、`kickmix_corrected/`、`kickmix_small/`、`kickmix_small_check/` と `kickmix_report.txt` も同じディレクトリに移しています。
これらの出力はローカル保存・Git管理外です。保存済みJSON内のパス・ハッシュや旧レポートのコマンドは実験時の記録です。

以下は `ECC/` から実行します。

```sh
# 旧変換器だけをビルド
../.venv/bin/python legacy/kickmix/build_kickmix_native.py

# 旧実験の回帰テスト（9件）
../.venv/bin/python -m unittest legacy.kickmix.test_kickmix_ecadd -v

# 旧CLIの使い方
../.venv/bin/python -m legacy.kickmix.kickmix_ecadd --help

# 保存済みの旧実験を診断・集計・レポート化
../.venv/bin/python -m legacy.kickmix.diagnose_kickmix_baseline
../.venv/bin/python -m legacy.kickmix.analyze_kickmix_results
../.venv/bin/python -m legacy.kickmix.write_kickmix_report
```

旧CLIの `--output-dir` は `legacy/kickmix/` が基準です。既定ではその下の `kickmix_results/` に保存します。
`--plan-path` はコマンドを実行するディレクトリが基準なので、例えば `legacy/kickmix/kickmix_results/plan.json` を指定します。
旧変換器の `_kickmix_native*.so` は `legacy/kickmix/` に生成されます。

## qualtran/

| ファイル | 内容 |
|---|---|
| [verify_ecadd.py](qualtran/verify_ecadd.py) | インストール済みQualtranの分解・反例を検証する以前のコード。 |
| `ecadd_results.json` / `ecadd_summary.json` | 以前の検証結果。ローカル保存・Git管理外。 |
| [upstream_identity.json](qualtran/upstream_identity.json) | 当時の上流ソース確認記録。 |

```sh
../.venv/bin/python -m legacy.qualtran.verify_ecadd --help
```

検証の既定出力は `legacy/qualtran/ecadd_results.json` です。
