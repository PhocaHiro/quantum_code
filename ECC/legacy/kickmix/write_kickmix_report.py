#!/usr/bin/env python3
"""Attach reproducibility metadata and write the experiment report from saved results."""
import importlib.metadata
import inspect
import json
import platform
from pathlib import Path
from legacy.kickmix.kickmix_ecadd import HERE,digest
import numpy as np
from qualtran.bloqs.cryptography.ecc import ec_add
from qualtran.bloqs.mod_arithmetic import mod_multiplication


def main():
    source_files=[HERE/"kickmix_ecadd.py",HERE/"kickmix_native.cpp",HERE/"test_kickmix_ecadd.py",
        *[HERE.parents[1]/name for name in ("common/__init__.py","common/planner.py","common/curve.py","tests/simulation.py")],
        Path(inspect.getfile(ec_add)),Path(inspect.getfile(mod_multiplication))]
    env=dict(date_jst="2026-10-26",python=platform.python_version(),numpy=np.__version__,
             packages={name:dict(version=importlib.metadata.version(name),
                 direct_url=json.loads(importlib.metadata.distribution(name).read_text("direct_url.json") or "null"))
                 for name in ("qualtran","kickmix")},
             source_sha256={str(path):digest(path) for path in source_files})
    summaries={}
    for name in ("kickmix_results","kickmix_corrected"):
        directory=HERE/name
        data=json.loads((directory/"summary.json").read_text())
        data["environment"]=env
        data["input_distribution"]=dict(seed=49152,random_points=1020,random_control="uniform 0..15",
            special_cases=["selection zero","doubling","inverse","input infinity"],
            random_nonzero_control_shots=963,selection_zero_total_shots=58)
        data["lowering_notes"]=[
            "Actual ECAdd and arithmetic circuit decompositions; no arithmetic classical callback shortcuts.",
            "QROAM block-size-one lowering avoids int64 overflow; SingleWindowModMul table evaluated with Python integers.",
            "QROAMCleanAdjoint has no upstream executable decomposition; supplied explicit HMR plus phase-lookup circuit. Its resource cost need not equal upstream analytical costs.",
            "Equals is lowered directly to XOR and a multi-controlled predicate; exposed MultiAnd prefix junk is preserved through its binary ladder.",
            "Every original predicate site with at least two controls is sampled independently, including AND compute, HMR phase fixups, MCX and Fredkin decompositions. OR uses De Morgan conjugation.",
            "Synthesized exact gates inside the approximation are the base implementation and are not recursively approximated.",
            "Hash row reduction and full-rank simplification preserve each sampled oracle exactly.",
            "T accounting: 4 per clean-target AND, 7 per general CCX, zero for binary measurement-based AND uncompute. These are synthesis estimates for this lowering, not an optimized universal T minimum.",
            "HMR/R trajectories check phase as well as output bits. Nonzero garbage at a reset is detected probabilistically through phase; final-zero scratch alone would not suffice.",
            "Two fixed compiled hash seeds, 1024 basis inputs each, with independent measurement seeds. This is not a state-vector simulation, a proof over all secp256k1 points, or a Fiat-Shamir security certificate."
        ]
        for r in data["runs"]:
            r["ensemble_diamond_bound_to_exact_lowering"]=min(1,4*r["manifest"]["replaced_sites"]*2.0**(-r["k"])) if r["k"] else 0
            r["t_reduction_percent"]=100*(1-r["manifest"]["t_count"]/data["runs"][0]["manifest"]["t_count"])
            stem="exact" if r["k"]==0 else f'k{r["k"]}_seed{r["seed"]}'
            (directory/(stem+".json")).write_text(json.dumps(r,indent=2)+"\n")
        (directory/"summary.json").write_text(json.dumps(data,indent=2)+"\n")
        summaries[name]=data
    lines=["旧実験（今回の条件に対する結論としては撤回）",
        "通常Toffoliまで近似し、分解前の大きなMultiAnd等を取り逃していた。",
        "0.0303%は今回の要求を満たす削減率ではない。再計算はECCのreports/semantic_report.txt / semantic_results/summary.jsonを参照。", "",
        "secp256k1 / Qualtran / 近似多制御ゲートの kickmix シミュレーション", "実施日: 2026-10-26 JST", "",
        "対象: ECWindowAddR 1回 = QROAM lookup + ECAdd 1回 + lookup uncompute。",
        "座標体は256ビットの secp256k1。加算ウィンドウ4、乗算ウィンドウ4。",
        "Qualtranの条件 2*p-1 < 2**n と4の倍数を満たすため、Montgomeryレジスタは n=260。",
        "基点GはSEC 2の標準基点。制御s=0..15に対し Q -> Q+[s]G を検査。",
        "出力、保持される制御ビット、HMR/Rの位相、最終作業ビットを公式kickmixで検査。", "",
        "主な結果", "",
        "全置換の対象は14,510,195箇所。うち2制御が14,499,898箇所、260制御が6箇所、520制御が4箇所。",
        "長い制御を持つゲートが少なく、十分なkでは小さいゲートのハッシュがほぼ全階数となるため、削減は小さい。",
        "k=40ではT見積もりが42,801,193から42,788,233へ12,960減少（0.03028%）。",
        "k=8は両seedで全1,024入力が失敗。k=24はseed依存が大きく、実用的な誤差設定とはいえない。", "",
        "元のQualtran分解の問題", "",
        "1. Montgomery乗算の最終還元で、target>=pのとき AddK(+p) が使用される。正しくは AddK(-p)。",
        "   元の低位回路は1,024入力中31件で出力が数学的な点加算と不一致だった。",
        "   baseline_step_diagnosis.json のcase 34、Step 2ではlamの誤差がちょうど2*p。",
        "   --correct-montgomery-reduction は、このcompute/uncomputeの符号のみを比較用plan内で修正する。",
        "   インストール済みQualtranのソースファイルは変更していない。",
        "2. 制御s=0ではテーブルから無限遠点(a,b)=(0,0), lam_r=0を読み込む。",
        "   ECAdd内部で後始末の合わないフラグが残り、HMR/Rでランダムな位相誤りとなる。",
        "   符号修正した厳密版でも残る失敗はこの制御ゼロの入力であり、近似に起因する失敗と分けている。",
        "   したがって、元のQualtran回路を完全に正しいECCユニタリとして認定する結果ではない。", ""]
    for key,title in (("kickmix_results","元の還元符号を保持した回路"),("kickmix_corrected","還元符号だけを修正した比較回路")):
        lines += [title,"k / seed | 総失敗/1024 | 出力不一致 | 位相不一致 | 厳密版からの出力差 | T見積もり | 実シミュレーション秒"]
        for r in summaries[key]["runs"]:
            c=r["counts"]
            lines.append(f'{r["k"]:2} / {r["seed"]} | {c.get("fail",0):4} | {c["bit_fail"]:4} | {c["phase_fail"]:4} | {r["bit_differences_from_exact"]:4} | {r["manifest"]["t_count"]:,} | {r["simulation_seconds"]:.3f}')
        lines.append("")
    lines += ["還元符号修正版: 非ゼロ制御のランダム963入力の出力・位相検査", "k / seed | 合格/963"]
    for r in summaries["kickmix_corrected"]["runs"]:
        lines.append(f'{r["k"]:2} / {r["seed"]} | {r["groups"]["random_nonzero"]["pass"]}/963')
    lines += ["", "すべての実行で最終作業ビットの不一致は0。",
        "全ウィンドウ加算の厳密版は約7,080万命令、最大3,917量子ビット。1,024ショットのシミュレーション本体は約3.3秒。",
        "回路生成・ファイル読込・入力生成はこの3.3秒に含めない。", "",
        "近似モデル", "",
        "m制御の条件判定について、z_i = x_i XOR cv_i とし、ランダムな k x m 二進行列 A で Az=0 を判定する。",
        "一致入力z=0は常に正しく、不一致入力の誤検出確率は2**(-k)。ORもDe Morgan変換で同じ回路に帰着する。",
        "各元ゲート出現ごとに新たな行列を選ぶ。行基本変形で独立行だけ残し、全階数なら厳密な元の判定へ簡約する。",
        "これは固定されたサンプル回路のダイヤモンド距離保証ではなく、乱数平均チャネルに対する保証。",
        "論文の1ゲート上界4*2**(-k)を足すと、k=40で元の低位回路に対する上界は約5.28e-5。",
        "この上界は元のQualtranの算術・後始末の不具合を修正するものではない。", "",
        "変換時の補足"]
    lines += ["- "+note for note in summaries["kickmix_results"]["lowering_notes"]]
    lines += ["", "再現手順（ECCディレクトリから）", "",
        "uv --cache-dir /private/tmp/ecc-uv-cache pip install --python ../.venv/bin/python --target .deps -r requirements-kickmix.txt",
        "uv --cache-dir /private/tmp/ecc-uv-cache pip install --python ../.venv/bin/python --target .build-deps --no-deps pybind11==2.12.0",
        "../.venv/bin/python legacy/kickmix/build_kickmix_native.py",
        "../.venv/bin/python -m unittest -v legacy.kickmix.test_kickmix_ecadd",
        "../.venv/bin/python -m legacy.kickmix.kickmix_ecadd --shots 1024 --k 8 24 40 --seeds 1 2 --output-dir kickmix_results",
        "../.venv/bin/python -m legacy.kickmix.analyze_kickmix_results",
        "../.venv/bin/python -m legacy.kickmix.diagnose_kickmix_baseline",
        "../.venv/bin/python -m legacy.kickmix.kickmix_ecadd --plan-path legacy/kickmix/kickmix_results/plan.json --correct-montgomery-reduction --shots 1024 --k 24 40 --seeds 1 2 --output-dir kickmix_corrected",
        "../.venv/bin/python -m legacy.kickmix.write_kickmix_report", "",
        "検証: 9テスト合格（極性、OR、測定位相、作業領域、エンディアン、ハッシュ分布、大整数QROAM、乗算ウィンドウ、還元符号修正）。",
        "各.kmbは実行済み回路。各.jsonにSHA-256、物理ワイヤ対応、ゲート数、失敗例、seedを保存。",
        "以前のQualtran検証コード・結果はlegacy/qualtran/に保存。", "",
        "出典", "https://arxiv.org/pdf/2510.07223 (Algorithm 1, Theorem 12)",
        "https://arxiv.org/pdf/2610.23832 (Section II: kickmix, HMR/R, basis trajectory verification)",
        "https://qualtran.readthedocs.io/en/latest/bloqs/cryptography/ecc/ecc.html",
        "https://github.com/quantumlib/Qualtran/tree/638777fac4379bc62e2a1e4a52cf1a1753895d48/kickmix",
        "https://www.secg.org/sec2-v2.pdf (Section 2.4.1: secp256k1)", ""]
    (HERE/"kickmix_report.txt").write_text("\n".join(lines))
    print("Saved kickmix_report.txt and environment metadata")


if __name__=="__main__":main()
