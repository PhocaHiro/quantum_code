#!/usr/bin/env python3
"""Write a report for a completed, fresh whole-ECAdd verification campaign."""
from __future__ import annotations

import argparse
from datetime import datetime
import json
import math
from pathlib import Path
from zoneinfo import ZoneInfo

from paper_ecadd import HERE, load_configuration, summarize


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    out = args.output_dir.resolve()
    summarize(out)
    c, _ = load_configuration(out)
    s = json.loads((out / "summary.json").read_text())
    if not s["complete"]:
        raise ValueError("All registered circuits must finish before writing the final report")
    rows = s["runs"]
    selected = next((r for r in rows if r["k"] == s["selected_k"]), None)
    single_passing = [r for r in rows if r["k"] and r["edge_failures"] == 0
                      and r["upper_delta_2_neg_128"] <= c["target_failure_rate"]]
    single_selected = min(single_passing, key=lambda r: r["ccx_count"]) if single_passing else None
    lines = ["# 1点加算全体のkickmix再検証", "",
        f'報告日時：{datetime.now(ZoneInfo("Asia/Tokyo")).isoformat()}。', "",
        "## 対象と主な結果", "",
        "以前と同じECAdd本体の全ゲートを、理論誤差の値ではなく、実行軌道の失敗で評価し直した。"
        "固定初期点からの32回版・逆元の反復ゼロ判定省略版は実行していない。", ""]
    if single_selected:
        r = single_selected
        lines += [f'各回路を単独で評価する論文の式では、確認した候補中の最小CCXは **k={r["k"]}**。'
            f'失敗{r["failures"]}/{r["random_shots"]:,}、片側上限{100*r["upper_delta_2_neg_128"]:.8f}%。'
            f'CCX削減{r["ccx_reduction_percent"]:.8f}%、T削減{r["t_reduction_percent"]:.8f}%。'
            '候補選択全体の信頼水準は、以下の多重比較補正による判断と区別する。', ""]
    if selected:
        lines += [f'登録した候補中で合格し、CCX数が最小だったのは **k={selected["k"]}, circuit seed=1**。'
            f'失敗 {selected["failures"]}/{selected["random_shots"]:,}、'
            f'全6回路の多重比較補正後の片側上限 **{100*selected["upper_family"]:.8f}%**。', "",
            f'CCX数 **{selected["ccx_count"]:,}**、厳密版比 **{selected["ccx_reduction_percent"]:.8f}%削減**。'
            f'T数 **{selected["t_count"]:,}**、厳密版比 **{selected["t_reduction_percent"]:.8f}%削減**。', ""]
    else:
        lines += ["今回登録した近似候補では、全体の片側失敗率上限0.1%以下を認定できなかった。", ""]
    lines += ["合格は、今回の入力分布・固定回路・確認した候補集合に条件づけられる。"
              "未試験kや他の回路seedを含む最適性の証明ではない。", "",
        "## 事前登録した方法", "",
        f'- 各回路の独立ランダム軌道：{c["random_shots"]:,}件。例外5件を別枠で実行。',
        "- 入力：sを0..65535から一様に選び第1点を[s]Gとし、第2点を無限遠点も含む群全体から一様に選ぶ。",
        "- 検査：全出力・保持レジスタ、蓄積位相+1、全最終補助ビット。いずれかが違う軌道を1失敗とする。",
        "- 判定：片側Clopper–Pearson上限<=0.001。非ゼロ失敗を許容する。",
        "- 論文と同じ単一回路のdelta=2^-128に加え、候補選択を含む6回路全体でBonferroni補正を行う。",
        "- 主判定は各回路delta=2^-128/6。全体のfalse-pass予算を2^-128に保つ。",
        "- 標本数・候補・回路ハッシュを固定してから新しいsampling nonceを発行。入力／測定／各shardのseedを分離。",
        "- 過去のpilot/confirm、本検証の異なるkや回路seedを合算しない。結果による標本追加・候補交換はしない。",
        "- 候補は過去の探索結果を参考に事前指定したk=22,24,25,26,27、seed=1と厳密版。",
        "- 10240件単位の互いに素なshardを合算。各shardには入力ハッシュ・seed・失敗例・実行時間を保存。", "",
        "## 実測結果", "",
        "上限は百分率。『論文の単一回路上限』と『全6回路の補正後上限』を区別する。", "",
        "| k | 失敗/102400 | 観測失敗率[%] | 単一回路上限[%] | 補正後上限[%] | 例外失敗/5 | 主判定 |",
        "|---:|---:|---:|---:|---:|---:|---|"]
    for r in rows:
        label = "厳密" if r["k"] == 0 else str(r["k"])
        lines.append(f'| {label} | {r["failures"]} | {100*r["failure_rate"]:.8f} | '
            f'{100*r["upper_delta_2_neg_128"]:.8f} | {100*r["upper_family"]:.8f} | '
            f'{r["edge_failures"]} | {"合格" if r["passes"] else "未認定"} |')
    lines += ["", "失敗成分は重複するため足し合わせない。", "",
        "| k | 出力・保持ビット不一致 | 位相不一致 | 最終scratch不一致 | シミュレーション秒 |",
        "|---:|---:|---:|---:|---:|"]
    for r in rows:
        g = r["groups"]["uniform_window"]
        lines.append(f'| {r["k"]} | {g["bit_fail"]} | {g["phase_fail"]} | {g["scratch_fail"]} | {r["simulation_seconds"]:.3f} |')
    replay_path = out / "phase_failure_replay.json"
    if replay_path.exists():
        replay = json.loads(replay_path.read_text())
        lines += ["", "補助診断：k22で観測した位相だけの失敗入力を32回ずつ再実行した。", ""]
        for r in replay["runs"]:
            lines.append(f'- {r["name"]}：失敗{r["counts"]["fail"]}/32、'
                         f'ビット不一致{r["counts"]["bit_fail"]}、位相不一致{r["counts"]["phase_fail"]}。')
        lines += ["", "この再実行は原因確認用で、二項標本・合否判定には加えていない。"]
    lines += ["", "## 1点加算当たりのコスト", "",
        "| k | CCX数 | CCX削減[%] | T数 | T削減[%] | 命令数 | 量子ビット数 |",
        "|---:|---:|---:|---:|---:|---:|---:|"]
    for r in rows:
        lines.append(f'| {r["k"]} | {r["ccx_count"]:,} | {r["ccx_reduction_percent"]:.8f} | '
            f'{r["t_count"]:,} | {r["t_reduction_percent"]:.8f} | '
            f'{r["manifest"]["instructions"]:,} | {r["manifest"]["qubits"]:,} |')
    lines += ["", "CCX数はkickmix命令の実数。T数はclean-target AND=4T、一般CCX=7T、"
        "測定によるAND後始末=0Tの従来モデル。両者の削減率を混同しない。"
        "パリティ用CNOTが増えるため、T削減は命令数や古典実行時間の削減を意味しない。", "",
        "## 従来結果との対応", "",
        "従来もECAdd本体全体の実回路fuzz検査は行っていた。k=27を選んだ規準が、"
        "16回分の追加GKZ平均チャネル誤差の理論予算だった。追加k探索は主に同時95%上限で選んでいた。"
        "本再検証では理論式4N*2^-kを採用判定に使わず、全ECAdd軌道の失敗数で判定した。", "",
        "従来主検証のk27/seed1は1/102400、単一回路上限約0.09104%で、"
        "その入力分布における0.1%条件は既に満たしていた。今回は新しい入力・測定標本で再実行した。", "",
        "同程度の観測失敗率でも、95%から1-2^-128へ信頼水準を上げると上限は大きくなる。"
        "過去に95%基準で合格したkが今回未認定でも、直ちに観測結果の矛盾を意味しない。", "",
        "## 解釈と残る制約", "",
        "- 対象は256ビットECAdd本体1回。内部算術・内部QROM・uncomputeを実行する。外側の点選択QROM/逆QROM、QFT、秘密鍵復元は含めない。",
        "- 通常Toffoliは厳密、256制御以上の2069判定を近似。反復ゼロ判定は維持。",
        "- 比較条件を揃えるため、従来のMontgomery補正・無限遠点sentinel等を維持し、残存Step1の反点判定不具合は修正していない。",
        "- a!=x,b=-yの既知反例は、従来のsemantic_results/reference_counterexample.jsonに厳密版32/32件の出力不一致として保存されている。今回の局所ランダム認定は全入力で正しいという証明ではない。",
        "- 例外5件は従来の無限遠点・倍算・反点であり、全例外の網羅ではない。既知反例をランダム標本へ混ぜて二項上限を変えることはしない。",
        "- 論文の単射性・対象状態と同じ入力分布等の仮定の下で、状態距離をD<=2sqrt(p)へ換算できる。任意入力のdiamond距離保証ではない。",
        "- 固定初期点から始まる実際の途中点分布や32段の誤り伝播は未測定。今回の認定から実際の32回列の失敗率を直接計算できない。",
        "- ユーザー提案の32回法との評価差・過大評価の大きさは、32回側を実行してから同じ条件で比較する必要がある。今回だけで差を実測したとは記載しない。", ""]
    lines += ["将来の32回版でStep1等の算術補正を追加した場合は、1回側も同じ補正・近似範囲に揃えて"
              "測り直す必要がある。入力分布・反復回数による差と、回路変更による差を混同しない。", ""]
    if selected:
        lines += [f'参考：採用回路のp上限からの条件付き状態距離上限は '
                  f'{min(1,2*math.sqrt(selected["upper_family"])):.8f}。'
                  '軌道失敗率0.1%と同じ量ではない。', ""]
    lines += ["## 再現と一次記録", "",
        f'保存先：`{out.relative_to(HERE)}`。`configuration.json`に候補・SHA・乱数nonce・全条件・環境を保存。',
        "各回路のmanifest、集計JSON、全shardの結果JSONを保持する。",
        "コード整理後も、実行時のソース原本をexecution_sources.jsonの来歴データとして保存し、"
        "事前登録のSHA256を変更せず照合できる。現在のソースが異なる場合は保存結果の再集計のみ可能で、"
        "その登録へ新しい標本を追加することは禁止する。新しい実行には別の保存先で事前登録する。",
        "既存exact/k22/k24/k27の.kmbは元の保存場所を参照し、k25/k26だけ新規生成した。"
        ".kmbと元のplanはGit管理外。回路再生成時はmanifestのSHAを照合する。", "",
        "```sh",
        f'../.venv/bin/python paper_ecadd.py prepare --output-dir {out.relative_to(HERE)}',
        f'../.venv/bin/python paper_ecadd.py run --output-dir {out.relative_to(HERE)} --k 0',
        "# k=22,24,25,26,27も同様。登録済み標本の再開は重複せず、条件は変更不可。",
        f'../.venv/bin/python -m analysis.write_paper_ecadd_report --output-dir {out.relative_to(HERE)}',
        "```", "",
        "同じconfigurationとnonceを再利用することは結果の再現であり、新しい独立追試ではない。", "",
        "出典：[kickmix論文Section II.3、Eq.(4)](https://arxiv.org/html/2610.23832v1#S2.SS3)。", ""]
    destination = HERE / "reports/paper_ecadd_report.md"
    destination.write_text("\n".join(lines))
    print("Report:", destination)


if __name__ == "__main__":
    main()
