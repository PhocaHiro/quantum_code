#!/usr/bin/env python3
"""Confidence intervals and cost/error tradeoffs for saved explicit-k runs."""
from __future__ import annotations

import argparse
from collections import defaultdict
import json
import math
from pathlib import Path

from semantic_ecadd import HERE, digest
from sweep_semantic_k import save
from scipy.special import betaincinv, betainccinv
from scipy.optimize import minimize_scalar


def upper(failures, shots, delta=.05):
    """One-sided exact binomial upper limit; stable even for delta=2**-128."""
    if not 0 <= failures <= shots or shots <= 0 or not 0 < delta < 1:
        raise ValueError("Invalid binomial confidence parameters")
    if failures == shots:
        return 1.0
    if failures == 0:
        return -math.expm1(math.log(delta) / shots)
    return float(betainccinv(failures+1, shots-failures, delta))


def interval(failures, shots, alpha=.05):
    lower = float(betaincinv(failures, shots-failures+1, alpha/2)) if failures else 0.0
    return lower, upper(failures, shots, alpha/2)


def trajectory_cost(t_count, failure_rate, additions):
    """Illustrative independent-trajectory retry model, NOT quantum success."""
    if failure_rate >= 1:
        return math.inf
    return additions*t_count*math.exp(-additions*math.log1p(-failure_rate))


def fit_collision_model(runs, t27):
    """Exploratory saturation fit, not a quantum success model or certificate."""
    rows = [r for r in runs if r["stage"] == "pilot" and r["k"]]
    if not rows or not any(r["failures"] for r in rows):
        return None
    def objective(log_a):
        a = math.exp(log_a)
        return -sum(r["failures"]*math.log(-math.expm1(-a*2.0**-r["k"]))
                    - (r["random_shots"]-r["failures"])*a*2.0**-r["k"] for r in rows)
    fitted = minimize_scalar(objective, bounds=(0, math.log(1e7)), method="bounded")
    a = math.exp(fitted.x)
    optima = {}
    for m in (1, 16, 32):
        # Use log cost to avoid overflow at very small k.
        best = min(range(2, 65), key=lambda k: math.log(m*(t27+8276*(k-27)))+m*a*2.0**-k)
        optima[str(m)] = best
    return dict(model="p(k)=1-exp(-a*2^-k)", fitted_a=a, data="pilot only; exploratory",
                independent_trajectory_cost_minimizing_k=optima,
                predicted_p_k27=-math.expm1(-a*2.0**-27),
                limitation="No quantum success inference, no confidence interval, and not a verified optimum")


def summarize(directory):
    directory = directory.resolve()
    stages = {}
    runs = []
    for stage in ("pilot", "confirm", "refine"):
        configs = sorted(directory.glob(f"**/{stage}/configuration.json"))
        if not configs:
            continue
        configurations = [(p, json.loads(p.read_text())) for p in configs]
        joint = dict(configurations[0][1])
        joint["pairs"] = [pair for _, c in configurations for pair in c["pairs"]]
        if len({tuple(pair) for pair in joint["pairs"]}) != len(joint["pairs"]):
            raise ValueError(f"Duplicate k/seed in stage {stage}")
        stages[stage] = dict(configuration=joint, completed=0, multiplicity=len(joint["pairs"]),
                             configuration_files=[str(p.relative_to(HERE)) for p in configs])
        jobs = [(p, c, k, seed) for p, c in configurations for k, seed in c["pairs"]]
        for config_path, configuration, k, seed in jobs:
            stem = "exact" if k == 0 else f"k{k}_seed{seed}"
            path = config_path.parent / (stem+".json")
            if not path.exists():
                continue
            r = json.loads(path.read_text())
            if r["configuration_sha256"] != digest(config_path):
                raise ValueError(f"Configuration digest mismatch: {path}")
            group = r["groups"]["uniform_window"]
            f, n = group["fail"], group["shots"]
            entry = dict(stage=stage, k=k, seed=seed, failures=f, random_shots=n,
                         failure_rate=f/n, interval_95=interval(f, n),
                         interval_95_stage_family=interval(f, n, .05/len(joint["pairs"])),
                         upper_95=upper(f, n),
                         upper_95_stage_family=upper(f, n, .05/len(joint["pairs"])),
                         upper_delta_2_neg_128=upper(f, n, 2.0**-128),
                         edge_failures=r["counts"]["fail"]-f,
                         random_failure_components={key: group.get(key) for key in
                                                    ("bit_fail", "phase_fail", "scratch_fail")},
                         random_phase_only_failures=(f-group["bit_fail"])
                         if group.get("scratch_fail") == 0 else None,
                         t_count=r["manifest"]["t_count"],
                         instructions=r["instructions"], simulation_seconds=r["simulation_seconds"],
                         circuit_sha256=r["circuit_sha256"], result_file=str(path.relative_to(HERE)))
            runs.append(entry)
            stages[stage]["completed"] += 1
    runs.sort(key=lambda r: (("pilot", "confirm", "refine").index(r["stage"]), r["k"], r["seed"]))
    exact = json.loads((HERE/"semantic_results/exact.json").read_text())
    t0 = exact["manifest"]["t_count"]
    sites = 2069
    t27 = t0 - 4*(10*(256-27)+2050*(257-27)+5*(512-27)+4*(768-27))
    for r in runs:
        r["t_reduction_percent"] = 100*(t0-r["t_count"])/t0
        r["additional_t_reduction_vs_k27"] = t27-r["t_count"] if r["k"] else None
        p = r["failure_rate"]
        r["conditional_single_addition_trace_distance_upper_95_family"] = min(1, 2*math.sqrt(r["upper_95_stage_family"]))
        r["trajectory_only_models"] = {str(m): dict(
            independent_any_failure=-math.expm1(m*math.log1p(-p)) if p < 1 else 1,
            union_upper_95_family=min(1, m*r["upper_95_stage_family"]),
            t_per_success=trajectory_cost(r["t_count"], p, m),
            relative_to_error_free_k27=trajectory_cost(r["t_count"], p, m)/(m*t27),
            relative_to_error_free_k27_interval_95_family=[
                trajectory_cost(r["t_count"], limit, m)/(m*t27)
                for limit in r["interval_95_stage_family"]],
            conditional_hybrid_trace_distance_upper=min(1, 2*m*math.sqrt(r["upper_95_stage_family"])))
            for m in (1, 16, 32)}
    by_stage = {}
    for stage in ("confirm", "refine"):
        confirmation = defaultdict(list)
        for r in runs:
            if r["stage"] == stage and r["k"]:
                confirmation[r["k"]].append(r)
        recommendations = {}
        for threshold in (.01, .001, .0001, .05/32, .01/32):
            eligible = [k for k, rs in confirmation.items()
                        if len(rs) == sum(1 for kk, _ in stages[stage]["configuration"]["pairs"] if kk == k)
                        and all(r["edge_failures"] == 0 and r["upper_95_stage_family"] <= threshold for r in rs)]
            recommendations[str(threshold)] = min(eligible) if eligible else None
        by_stage[stage] = recommendations
    return dict(stages=stages, runs=runs, t_exact=t0, t_k27=t27,
                random_shots_total=sum(r["random_shots"] for r in runs),
                forced_edge_shots_total=5*len(runs),
                completed=all(s["completed"] == s["multiplicity"] for s in stages.values()),
                t_saved_per_k_decrement=4*sites, threshold_minima_by_stage=by_stage,
                exploratory_collision_fit=fit_collision_model(runs, t27),
                interpretation="Each fixed circuit separately; 95% simultaneous within stage. No pooling of seeds or stages. Full algorithm success is not measured.")


def write_report(directory, summary, destination):
    runs = summary["runs"]
    lines = ["secp256k1 / GKZ近似の明示的k探索とkickmix検証", "実施日: 2026-11-02 JST", ""]
    lines += [f'乱数入力は合計{summary["random_shots_total"]:,}件、強制例外は{summary["forced_edge_shots_total"]}件。'
              '各回路・各stageの標本は信頼区間の計算で分ける。', ""]
    for stage, target, label in (("confirm", .001, "局所失敗率0.1%"), ("refine", .01, "局所失敗率1%")):
        selected = summary["threshold_minima_by_stage"][stage].get(str(target))
        if selected is not None:
            selected_runs = [r for r in runs if r["stage"] == stage and r["k"] == selected]
            t = selected_runs[0]["t_count"]
            lines.append(f'{label}を許容するなら、{len(selected_runs)}つの固定回路seedで確認した候補はk={selected}。'
                         f'T数は{t:,}、k=27より{summary["t_k27"]-t:,} T少ない。')
    lines += ["kを小さくしても追加のT削減は小さく、再実行の収支と量子計算全体の成功率を別に考える必要がある。", "",
        "評価対象", "",
        "通常の2制御Toffoliは厳密。以前と同じECAdd本体の2069個の大制御述語だけを近似する。",
        "256ビット座標・乗算内部260ビット・Montgomery補正・上流の既知の反例は前回と共通。",
        "外側の点QROM、逆QROM、QFT、最終古典復元を含む位相推定全体は実行していない。",
        "前回のsemantic_results/とreports/semantic_report.txtは保持し、別ディレクトリに保存した。", "",
        "失敗確率の採用基準", "",
        "(A) 点加算の実験上の目安: p<=1%（攻めた設定）、0.1%（主な比較）、0.01%（慎重）。",
        "    pは入力出力・位相・最終補助ビットのいずれかが違うkickmix軌道の確率。",
        "(B) 反復利用の目安: 32回の軌道のどこかが失敗する確率を5%以下、または1%以下。",
        "    同じp上限が全段で成り立つモデルでunion boundは32p。閾値は0.15625%、0.03125%。",
        "    16回は位相推定1ブロック、2ブロックなら32回。実際の異なる窓基点は今回未検証。",
        "(C) 経済性: 許容率を満たしても、成功1回当たりのT数が増えるなら削減の目的に合わない。",
        "    比較用の独立軌道モデル C_m=m*T(k)/(1-p)^m を使う。量子成功率の式ではない。",
        "    最終候補を古典検証できても、位相誤差による成功率低下をpだけから同定できない。", "",
        "量子誤差との関係", "",
        "kickmix論文II.3の仮定（測定分枝の単射性、対象状態と同じ入力分布など）の下で、",
        "1回の状態のtrace distanceはD<=2*sqrt(p)。p=0.1%でもD上限は約6.32%。",
        "m回にhybrid argumentを使えばD_total<=2*sum_j sqrt(p_j)。32回でD_total<=10%には、",
        "各段同じpならp<=(0.1/64)^2=2.44140625e-6が必要。局所0.1%から全体を認定できない。",
        "今回のCP上限をこの式に代入しても、分枝単射性や実際の全窓分布を検証したことにはならない。",
        "従って『軌道失敗率の許容値』『量子計算の最終失敗率』『統計のfalse-pass確率δ』を区別する。", "",
        "統計と再現性", "",
        "各stageでk・回路seed・標本数を実行前にconfiguration.jsonへ登録。",
        "pilotを見て候補を選ぶことを許し、confirmは別saltによる独立標本で評価する。",
        "例外5件は二項標本から除外。seedを混ぜて単一回路の保証としない。",
        "95%の片側Clopper-Pearson上限に、stage内の登録回路数によるBonferroni補正を使う。",
        "pilot・confirm・refineを合算しない。refineはconfirmの結果を受けた別標本の追試。",
        "stageごとの同時95%であり、全stageを合わせた同時95%という主張はしない。",
        "δ=2^-128もJSONへ併記するが、95%という探索の判断基準とは違う。",
        "公開salt・疑似乱数による再現可能なfuzz実験であり、秘匿saltの暗号学的認証ではない。", "",
        "観測結果", "",
        "stage | k/seed | 失敗/乱数件数 | 観測p[%] | 同時95%片側上限[%] | 例外失敗/5 | T数 | 削減[%]"]
    for r in runs:
        lines.append(f'{r["stage"]:7} | {r["k"]:2}/{r["seed"]} | {r["failures"]}/{r["random_shots"]} | '
                     f'{100*r["failure_rate"]:.6f} | {100*r["upper_95_stage_family"]:.6f} | '
                     f'{r["edge_failures"]}/5 | {r["t_count"]:,} | {r["t_reduction_percent"]:.6f}')
    lines += ["", "確認標本でのseed間の範囲（平均して単一回路の認定に使わない）", "",
              "stage | k | 観測pの最小〜最大[%] | 全seed中最大の片側上限[%] | T数"]
    for stage in ("confirm", "refine"):
        for k in sorted({r["k"] for r in runs if r["stage"] == stage}):
            rs = [r for r in runs if r["stage"] == stage and r["k"] == k]
            lines.append(f'{stage} | {k} | {100*min(r["failure_rate"] for r in rs):.6f}〜'
                         f'{100*max(r["failure_rate"] for r in rs):.6f} | '
                         f'{100*max(r["upper_95_stage_family"] for r in rs):.6f} | {rs[0]["t_count"]:,}')
    phase_example = next((r for r in runs if r["stage"] == "confirm" and r["k"] == 20 and r["seed"] == 1), None)
    if phase_example:
        lines += ["", f'例: confirm k=20/seed=1の{phase_example["failures"]}件の失敗中、'
                  f'{phase_example["random_phase_only_failures"]}件は出力ビットが正しい位相だけの失敗。出力座標だけの検査では見逃す。']
    diagnosis_path = directory/"failure_diagnosis.json"
    if diagnosis_path.exists():
        lines += ["", "失敗例の再実行（統計標本へ追加しない）:"]
        for stem, diagnostic in json.loads(diagnosis_path.read_text()).items():
            compared = diagnostic["results"]
            lines.append(f'{stem}: 厳密版 {compared["exact"]["counts"]["fail"]}/{compared["exact"]["shots"]}、'
                         f'近似版 {compared["approximate"]["counts"]["fail"]}/{compared["approximate"]["shots"]}。')
    lines += ["", "全seedでstage内の同時95%上限を満たした最小の実測k（未試験kを除外する下限証明ではない）", ""]
    for stage, recommendations in summary["threshold_minima_by_stage"].items():
        for threshold, k in recommendations.items():
            lines.append(f'{stage}: p <= {100*float(threshold):.6f}% : ' +
                         (f'k={k}' if k is not None else "このstageでは認定できず"))
    lines += ["", "T数の限界と再実行の収支", "",
        f'厳密版 {summary["t_exact"]:,} T、前回k=27は {summary["t_k27"]:,} T。',
        f'kを1減らす追加削減は {summary["t_saved_per_k_decrement"]:,} T、全体の約0.01990 percentage points。',
        "T(k)=39,677,025+8,276*(k-27)（今回の全ハッシュが階数kの場合）。",
        "k=2まで下げてもこの式では全体削減は約5.106%。kの追加低減だけによる改善余地は小さい。",
        "1段分の追加削減は約0.0209%なので、16回なら失敗率増加が約1.3e-5/点加算、",
        "32回なら約6.5e-6/点加算を超えると、独立軌道再実行モデルではその1段分の利得を失う。", "",
        "独立軌道モデル: 16回/32回のT数を『エラーなしk=27』で割った比（1未満が改善）", "",
        "stage | k/seed | 16回 | 32回 | 注: 位相推定の成功率・最適kの認定ではない"]
    for r in runs:
        if r["k"] and (r["stage"] != "pilot" or r["k"] in (8, 12, 16, 18, 24, 27)):
            lines.append(f'{r["stage"]:7} | {r["k"]:2}/{r["seed"]} | '
                         f'{r["trajectory_only_models"]["16"]["relative_to_error_free_k27"]:.6g} | '
                         f'{r["trajectory_only_models"]["32"]["relative_to_error_free_k27"]:.6g}')
    lines += ["失敗0件の行でもp=0と認定したわけではない。コスト比の同時95%区間もanalysis.jsonに保存。"]
    fit = summary["exploratory_collision_fit"]
    if fit:
        lines += ["", "探索データだけにp(k)=1-exp(-a*2^-k)を当てはめた参考モデル:",
            f'a={fit["fitted_a"]:.3f}、k=27の予測p={fit["predicted_p_k27"]:.8g}。',
            "このモデルと独立軌道の再実行を仮定したT数最小のkは " +
            ', '.join(f'{m}回:k={k}' for m, k in fit["independent_trajectory_cost_minimizing_k"].items()) + "。",
            "モデル適合・未実行kの外挿であり、量子計算の最適kを実証した結果ではない。"]
    lines += ["", "参考: ランダム行列平均チャネルのGKZ上限を緩めた場合", "",
        "4*m*2069*2^-kを使い、m=16/32、追加距離予算を0.1%、1%、5%、10%とした最小k:"]
    for budget in (.001, .01, .05, .1):
        ks = [next(k for k in range(1, 256) if 4*m*2069*2.0**-k < budget) for m in (16,32)]
        lines.append(f'予算 {100*budget:g}% : 16回 k={ks[0]}、32回 k={ks[1]}')
    lines += ["固定seed回路の最悪値保証ではない。前回のk=27は16回・0.1%という強い予算に対応。", "",
        "再現コマンド", ""]
    for stage, data in summary["stages"].items():
        for relative in data["configuration_files"]:
            config_path = HERE/relative
            c = json.loads(config_path.read_text())
            ks = list(dict.fromkeys(k for k, _ in c["pairs"]))
            seeds = list(dict.fromkeys(s for k, s in c["pairs"] if k))
            lines.append(f'../.venv/bin/python sweep_semantic_k.py --stage {stage} --k ' +
                         ' '.join(map(str,ks)) + ' --seeds ' + ' '.join(map(str,seeds)) +
                         f' --random-shots {c["random_shots_per_pair"]}' +
                         f' --output-dir {config_path.parent.parent.relative_to(HERE)}')
    lines += ["../.venv/bin/python -m analysis.analyze_semantic_k_sweep", "",
        "../.venv/bin/python -m diagnostics.diagnose_k_sweep_failures", ""]
    validation_path = directory/"validation.json"
    if validation_path.exists():
        validation = json.loads(validation_path.read_text())
        if validation["random_shots"] == summary["random_shots_total"]:
            lines += ["検証", "",
                f'既存・追加の計{validation["unit_tests_passed"]}テスト通過。全stage完了、述語数・階数・T数の式を照合。',
                "k=27/seed=1は前回の回路SHA256と一致。validation.jsonとtest_output.txtを参照。", ""]
    lines += [
        "出典", "",
        "https://arxiv.org/html/2510.07223v1 (GKZ混合チャネルと固定回路の区別)",
        "https://arxiv.org/html/2610.23832v1#S2.SS3 (分枝単射性、Eq.3/4、CP上限)",
        "https://arxiv.org/html/2306.08585 (Section 1、16窓×2位相推定)", ""]
    destination.write_text("\n".join(lines))


def plot(summary, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8))
    fig.subplots_adjust(left=.08, right=.98, bottom=.23, top=.88, wspace=.32)
    colors = {"pilot": "#8d99ae", "confirm": "#007f8b", "refine": "#a05b28"}
    seen = set()
    for r in summary["runs"]:
        if not r["k"]:
            continue
        stage, k, p = r["stage"], r["k"], r["failure_rate"]
        low, high = r["interval_95"]
        x = k + (r["seed"]-2)*.12 if stage != "pilot" else k
        if p:
            axes[0].vlines(x, low, high, color=colors[stage], alpha=.75)
        axes[0].scatter(x, p if p else r["upper_95"], marker="o" if p else "v", color=colors[stage],
                        s=26, label=stage if stage not in seen else None)
        seen.add(stage)
    axes[0].axhline(.001, color="#dc7c22", ls="--", label="0.1% per addition")
    axes[0].axhline(.05/32, color="#984ea3", ls=":", label="5% / 32 trajectory proxy")
    axes[0].set(yscale="log", xlabel="Hash width k", ylabel="Failure probability",
                title="Kickmix failure probability")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=.2)
    ks = sorted({r["k"] for r in summary["runs"] if r["k"]})
    ts = [summary["t_k27"]+8276*(k-27) for k in ks]
    axes[1].plot(ks, [100*(summary["t_exact"]-t)/summary["t_exact"] for t in ts], "o-", color="#007f8b")
    axes[1].axvline(27, color="#8d99ae", ls="--", label="Previous k=27")
    axes[1].set(xlabel="Hash width k", ylabel="T-count reduction vs exact (%)",
                title="T-count savings vs exact")
    axes[1].grid(alpha=.2)
    axes[1].legend(fontsize=8)
    fig.text(.5, .025, "Bits, phase and scratch checked. Bars: individual 95% Clopper-Pearson intervals.\n"
             "Downward triangles: 95% upper bounds with zero observed failures. Seeds are offset horizontally.",
             ha="center", va="bottom", fontsize=8)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=HERE/"k_sweep_results")
    args = parser.parse_args()
    summary = summarize(args.output_dir)
    save(args.output_dir/"analysis.json", summary)
    reports = HERE/"reports"
    reports.mkdir(exist_ok=True)
    write_report(args.output_dir, summary, reports/"k_sweep_report.txt")
    plot(summary, args.output_dir/"tradeoff.png")
    print("Wrote reports/k_sweep_report.txt, analysis.json and tradeoff.png")


if __name__ == "__main__":
    main()
