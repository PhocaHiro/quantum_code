#!/usr/bin/env python3
"""Summarize saved, executed wide-predicate experiments without rerunning them."""
import importlib.metadata
import inspect
import json
import platform
from pathlib import Path
from datetime import datetime
from zoneinfo import ZoneInfo

from semantic_ecadd import HERE,count_predicates,choose_k,digest
import numpy as np
from qualtran.bloqs.cryptography.ecc import ec_add
from qualtran.bloqs.mod_arithmetic import mod_division,mod_multiplication


def main():
    directory=HERE/"semantic_results"
    summary=json.loads((directory/"summary.json").read_text())
    plan=json.loads((directory/"plan.json").read_text())
    programs,root=plan["programs"],plan["root"]
    summary["predicates_all_windows"]=summary["predicates"]["total"]*summary["parameters"]["windows"]
    summary["predicates_by_step"]={programs[c]["name"]:count_predicates(programs,c,256) for c,_,_ in programs[root]["ops"]}
    summary["scope"]="ECAdd core; outer 16-bit point lookup and unlookup excluded; internal multiplication QROMs executed"
    summary["reference_adaptations"]=[
        "256-bit external coordinates with internal carry-preserving Montgomery work registers",
        "conditional final subtraction of p, correcting upstream +p",
        "arbitrary-precision QROM constants; explicit HMR phase unlookup",
        "undefined tangent at infinity assigned the nonzero sentinel 1"]
    summary["error_bound_reference"]="additional approximation error relative to adapted exact circuit, averaged over ideal independent uniform hash matrices"
    summary["independent_hashes_required_per_site_and_per_window"]=True
    summary["fixed_sample_circuit_diamond_bound_certified"]=False
    diagnostic=directory/"reference_counterexample.json"
    if diagnostic.exists():
        d=json.loads(diagnostic.read_text())
        summary["remaining_reference_counterexample"]={"file":str(diagnostic),"counts":d["counts"],
            "meaning":"valid secp256k1 inputs; upstream Step1 defect; independent of GKZ approximation"}
    summary["input_distribution"]={
        "first_point":"[s]G, s uniform on 0..65535 (one 16-bit window)",
        "second_point":"uniform on the secp256k1 prime-order subgroup including infinity",
        "sampler":"coordinate rejection, plus an independent identity event of probability 1/ORDER",
        "forced_edge_cases":"first 5 shots, excluded from binomial confidence bounds",
        "challenge_seed":"SHA256(circuit SHA256 bytes || public fixed salt); independent inputs per compiled circuit",
        "salt":"ECC semantic verification 2026-10-26 v1",
        "verification_status":"reproducible fuzz testing; no private-salt security certificate"}
    summary["t_model"]={"clean_target_and":4,"general_ccx":7,"measurement_and_uncompute":0,
        "status":"synthesis estimate for this lowering, not optimal T count or Litinski analytical total"}
    files=[HERE/name for name in ("semantic_ecadd.py","native/semantic_native.cpp","tests/test_semantic_ecadd.py",
        "common/__init__.py","common/planner.py","common/curve.py","tests/simulation.py",
        "native/build_semantic_native.py","analysis/write_semantic_report.py",
        "diagnostics/diagnose_semantic_reference.py","diagnostics/diagnose_semantic_failure.py")]
    files += [Path(inspect.getfile(m)) for m in (ec_add,mod_division,mod_multiplication)]
    summary["environment"]={"report_written_jst":datetime.now(ZoneInfo("Asia/Tokyo")).isoformat(),
        "python":platform.python_version(),"numpy":np.__version__,
        "packages":{name:{"version":importlib.metadata.version(name),
            "direct_url":json.loads(importlib.metadata.distribution(name).read_text("direct_url.json") or "null")}
            for name in ("qualtran","kickmix")},
        "source_sha256":{str(path):digest(path) for path in files}}
    summary["validation"]={"semantic_unit_tests_passed":7,"small_multiplier_exhaustive_pairs":63001,
        "secp256k1_multiplier_roundtrip_cases":144,"prior_exporter_unit_tests_passed":9}
    baseline=next(r for r in summary["runs"] if r["k"]==0)
    summary["primary_compiled_seed"]=1
    summary["hash_parameters_preselected_before_fuzz_testing"]=True
    observed=directory/"observed_failure_diagnosis.json"
    if observed.exists():
        summary["observed_failure_diagnosis"]={"file":str(observed),
            "counts":{k:v["counts"] for k,v in json.loads(observed.read_text()).items()}}
    t0=baseline["manifest"]["t_count"]
    for r in summary["runs"]:
        t=r["manifest"]["t_count"]
        r["t_reduction"]=t0-t;r["t_reduction_percent"]=100*(t0-t)/t0
        r["same_original_predicate_histogram_as_exact"]=(r["manifest"]["control_count_histogram"]==baseline["manifest"]["control_count_histogram"])
        r["additional_ensemble_diamond_bound_per_addition"]=4*summary["predicates"]["total"]*2.0**-r["k"] if r["k"] else 0
        stem="exact" if r["k"]==0 else f'k{r["k"]}_seed{r["seed"]}'
        (directory/(stem+".json")).write_text(json.dumps(r,indent=2)+"\n")
    summary["eighteen_gate_assumption"]={"sites_per_addition":18,"windows":16,"total_sites":288,
        "k":choose_k(18,16,1e-3),"ensemble_diamond_bound":4*288*2.0**-21,
        "limitation":"does not cover the 2048 wide inverse predicates in the compiled implementation"}
    (directory/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    k=summary["k"];n=summary["predicates"]["total"]
    lines=["secp256k1 / 256ビットECAdd / 通常Toffoliを厳密に保つGKZ近似とkickmix検証", "",
        "今回の条件を満たす再計算。従来のlegacy/kickmix/kickmix_report.txtの0.0303%という結論を置き換える。", "",
        "対象と回路", "",
        "・座標256ビット、p=2^256-2^32-977、標準基点G。乗算内部ウィンドウ4。",
        "・ECAdd本体1回を実回路として展開。外側の16ビット点選択QROM/UnQROMは対象外。",
        "・16ビット点加算ウィンドウのsを0..65535から一様に選び、[s]G+Qを検証。",
        "・T数もECAdd本体の値。16回の値は本体を16倍した集計で、16回を連結した実行結果ではない。",
        "・通常の2制御Toffoli、3/4制御の小ゲートはすべて厳密。256以上の制御を持つ判定を全置換。",
        "・256/257/512/768制御のMCX、Equals、OR/ゼロ判定、MultiAndの計算・後始末を扱う。",
        "・Litinski論文のn-Toffoliというコスト分類にはn個の通常Toffoliをまとめたものも含まれる。",
        "  その分類を丸ごと近似せず、実際に大きな制御述語を計算している部分だけを抽出した。",
        "・MultiAndの非公開prefix junkは外で利用されない範囲を保持し、同じハッシュで後始末する。",
        "  Kaliski Step1はflagからのCNOT、ECAdd Step6はflagからのMultiTargetCNOTだけが間に入る。",
        "・回路生成はQualtranの分解に基づき、算術演算を古典関数の呼出しに置き換えていない。", "",
        "事前に決めたk", "",
        f"1点加算: {n:,}か所。内訳: 256制御10、257制御2050、512制御5、768制御4。",
        "257制御2050のうち2048は逆元計算のゼロ判定。512反復×4回のcompute/uncompute展開。",
        "MultiAndの計算と測定による後始末は同じ近似判定1か所として数える。", ""]
    for name,c in summary["predicates_by_step"].items():lines.append(f'{name}: {c["total"]:,}か所')
    lines += ["",f'N = 16 × {n:,} = {16*n:,}',
        f'k = {k} < 256',
        f'4N 2^-k = {summary["ensemble_diamond_bound_all_windows"]:.15g} < 0.001',
        f'k={k-1}では上限が倍になり予算を超える。探索的にkを選んでいない。',
        "仮に18か所/点加算だけを置換するなら、N=288、k=21、上限0.00054931640625。",
        "この仮定では、実装に含まれる2048個の逆元計算内判定を覆えない。", "",
        "実行結果", "",
        "k / seed | 乱数入力の失敗/件数 | 例外5件の失敗 | T数 | 本体シミュレーション秒"]
    for r in summary["runs"]:
        random=r["groups"]["uniform_window"];edge=r["counts"]["fail"]-random["fail"]
        lines.append(f'{r["k"]:2} / {r["seed"]} | {random["fail"]}/{random["shots"]:,} | {edge}/5 | {r["manifest"]["t_count"]:,} | {r["simulation_seconds"]:.3f}')
    approx=next(r for r in summary["runs"] if r["k"])
    t1=approx["manifest"]["t_count"]
    lines += ["",f'T数: {t0:,} → {t1:,}、削減 {t0-t1:,} ({100*(t0-t1)/t0:.8f}%)。',
        "各ハッシュは階数27。削減は4×[10(256-27)+2050(257-27)+5(512-27)+4(768-27)]。",
        f'16点加算本体分: {16*t0:,} → {16*t1:,}。',
        "コストモデルはclean-target AND=4T、general CCX=7T、測定によるAND後始末=0T。",
        "これは生成した回路の合成見積もりであり、最適T数やLitinskiの全体見積もりではない。",
        f'実命令数: {baseline["instructions"]:,} → {approx["instructions"]:,}。',
        "パリティ用CNOTが増えるため、T数削減は総命令数や古典実行時間の削減を意味しない。", "",
        "二つの誤差の意味", "",
        "1. GKZ: 独立一様なランダム行列で平均した混合チャネルの追加ダイヤモンド距離。",
        "   各出現と各点加算ウィンドウで独立な行列を使うモデル。固定seed回路の最悪値保証ではない。",
        "   今回の0.001はこの16回合計の予算で、参照は下記の修正をした厳密回路。",
        "2. kickmix: 各固定回路に、入力分布からの乱数入力とHMR/R測定乱数を与えた失敗確率。",
        "   出力(a,b,x,y,lam_r)、最終補助ビット、蓄積位相を照合。位相の理想値は+1。",
        "   位相検査はR/HMRが汚れたビットを消す場合も確率的に検出する。",
        "   論文Eq.(4)の片側Clopper-Pearson上限を計算し、例外5件は母数から除く。", ""]
    for r in summary["runs"]:
        lines.append(f'k={r["k"]}, seed={r["seed"]}: failure upper (δ=2^-128)={r["failure_upper_delta_2_neg_128"]:.12g}, 95%={r["failure_upper_95_percent"]:.12g}')
    primary=max((r for r in summary["runs"] if r["k"]),key=lambda r:r["random_shots"])
    lines += ["",f'主検証seed={primary["seed"]}: 観測失敗率={primary["empirical_random_failure_rate"]:.12g}。',
        f'仮定を満たす対象状態のtrace distanceへの換算上限は {primary["conditional_trace_distance_upper_delta_2_neg_128"]:.12g}。',
        "観測された位相失敗の入力を32回再実行し、厳密参照版と比較した診断も別途保存。",
        "semantic_results/observed_failure_diagnosis.jsonを参照。これらの再試行は信頼上限の標本に追加していない。"]
    lines += ["", "論文Section II.3では、各測定分枝V_rが入力状態のsupport上で単射である等の仮定の下、",
        "対象状態のtrace distance <= 2 sqrt(失敗確率)。102400件で失敗0なら失敗率上限は約8.66e-4。",
        "それをtrace distanceに換算した上限は約0.05886であり、trace distance<0.001の実測認定ではない。",
        "今回の一様点入力は位相推定の一様振幅固有状態を想定した分布。任意の入力状態を認定しない。",
        "1点加算のfuzz検証を16点加算全体の固定回路の保証と解釈しない。", "",
        "上流実装との相違と限界", "",
        "・上流Montgomery乗算は2p-1<2^nという余裕桁の条件があり、secp256k1のn=256にそのまま使えない。",
        "  外部n=256とradix R=2^256、64個の4ビット乗算窓を維持し、内部作業幅だけ260にした。",
        "  各窓の加算中は264ビットを保持し、最終還元後に余裕桁を解放する。",
        "・上流最終還元の+pを-pに修正。これは厳密版・近似版共通のexport用変更。",
        "・大整数QROMをPython整数で作成。分解のないUnQROMに明示的HMRと位相lookupを補った。",
        "・無限遠点では未定義の接線lam_rを1とした。0とすると上流のフラグ後始末が失敗する。",
        "・上流Step1のctrlはf2のみで反点を判定するため、a!=xかつb=-yの稀な入力で問題が残る。",
        "  diagnostics/diagnose_semantic_reference.pyで有効なsecp256k1入力を構成し、厳密版32/32件の出力失敗を保存。",
        "  semantic_results/reference_counterexample.jsonを参照。主検証の乱数標本とは別の診断。",
        "  上流実装を全曲線点で正しいと証明した結果ではない。追加GKZ誤差と既存算術の問題は別。",
        "・インストールされたQualtranは変更していない。以前の検証コードと記録はlegacy/qualtran/に保存。",
        "・回路SHA256に公開saltを連結した再現可能な試験。非公開saltの競技用認証ではない。", "",
        "検証と再現", "",
        "小さい8ビット素体p=251でMontgomery乗算63001全入力を検査。",
        "256ビット乗算は境界入力・乱数入力の計算/後始末、近似MultiAndの位相、制御ブロックをテスト。",
        "../.venv/bin/python native/build_semantic_native.py",
        "../.venv/bin/python -m unittest discover -s tests -t . -v",
        "旧変換器の回帰テスト: ../.venv/bin/python -m unittest legacy.kickmix.test_kickmix_ecadd -v",
        "../.venv/bin/python semantic_ecadd.py --shots 102405 --baseline-shots 10245 --secondary-shots 10245 --seeds 1 2 3",
        "../.venv/bin/python -m analysis.write_semantic_report", "",
        "semantic_results/*.kmb: 実行した回路。*.json: 失敗数・SHA256・seed・ワイヤ・ゲート数。",
        "semantic_results/summary.json: 全条件・コストモデル・上流とローカルのソースSHA256。", "",
        "出典", "https://arxiv.org/html/2510.07223v1 (Algorithm 1, Theorem 12)",
        "https://arxiv.org/html/2610.23832v1 (Section II.3, Eq.3/4)",
        "https://arxiv.org/html/2306.08585 (16-bit windows; two phase estimations)",
        "https://github.com/quantumlib/Qualtran/tree/638777fac4379bc62e2a1e4a52cf1a1753895d48", ""]
    reports=HERE/"reports"
    reports.mkdir(exist_ok=True)
    (reports/"semantic_report.txt").write_text("\n".join(lines))
    print("Wrote reports/semantic_report.txt and annotated summary.json")


if __name__=="__main__":main()
