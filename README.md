# quantum-code

量子回路の実験用リポジトリです。secp256k1の点加算（ECAdd）とGKZ近似の実験を `ECC/` にまとめています。

- [ECCの構成・環境・実行方法](ECC/README.md)
- [1点加算の実回路再検証レポート](ECC/reports/paper_ecadd_report.md)
- [実測失敗率によるk探索のレポート（95%基準）](ECC/reports/k_sweep_report.txt)
- [32回点加算と逆元の別実験の仕様](ECC/ECADD32_SPEC.md)

実験コマンドは `ECC/` から実行します。Python環境はリポジトリ直下の `.venv/` を使用します。
