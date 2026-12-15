"""Run preregistered ECAdd local cohorts and compare with the 32-stage records."""
from argparse import Namespace
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import multiprocessing as mp
import math
from pathlib import Path
import secrets
import sys
import time

from common import digest
from ecadd32 import lock, registered_files, resources, verify_files
from ecadd32_circuit import CORE_WIRES, STAGES, environment, read_json, source_hashes, write_json
from semantic_ecadd import failure_upper
from ecadd_local_compare_engine import (checkpoint,kl_upper,measure_group,prepare_inputs,summarize)

def local_registration(root,previous,k,plan,env):
    out=root/f'local-k{k:02d}'
    out.mkdir(exist_ok=True)
    archive=root/'whole-k23' if k==23 else previous
    full,sha=registered_files(archive,'confirm')
    row=next(row for row in full['circuits'] if row['k']==k)
    trajectory=read_json(archive/'report-confirm.json')
    whole=next(result for result in trajectory['results'] if result['k']==k)
    if (full['shots']!=plan['n'] or trajectory['registration_sha256']!=sha
            or not whole['complete'] or whole['circuit_id']!=row['circuit_id'] or whole['n']!=plan['n']):
        raise ValueError(f'Invalid whole reference for k={k}')
    core_record=read_json(archive/row['path'])
    cores=[part['core'] for part in core_record['stages']]
    if ([stage['index'] for stage in core_record['stages']]!=list(range(STAGES))
            or len({core['sha256'] for core in cores})!=STAGES
            or any(core['cost']['inputs']!=CORE_WIRES or core['cost']['outputs']!=CORE_WIRES
                   for core in cores)):
        raise ValueError(f'Unexpected core layout for k={k}')
    fixed=dict(schema=1,k=k,n=plan['n'],delta=plan['correctness_family_alpha']/plan['correctness_upper_bounds'],
        target=full['target'],source_registration_sha256=sha,source_circuit_sha256=row['circuit_id'],
        source_report_sha256=digest(archive/'report-confirm.json'),cores=cores,ranges=plan['ranges'],
        cohort_k=plan['whole23_anchor_k'] if k==23 else k,
        cohort_registration_sha256=plan['historical_registration_sha256'],
        comparison_plan_sha256=digest(root/'comparison-plan.json'),
        source_sha256=source_hashes(),kickmix_sha256=env['kickmix_sha256'],
        runner_sha256=digest(Path(__file__)),engine_sha256=digest(Path(__file__).with_name('ecadd_local_compare_engine.py')),
        scalar_rng='Python random.Random.getrandbits(256), no rejection',
        choice_rng='Separate Python random.Random.randrange(32), zero-based, independent of both scalars',
        measurement_rng='SHA256 local HMR v1, fresh per-k nonce, core index, shard index; Kickmix uint64 seeds',
        validation='Check sum, ideal phase, zero scratch, and preserved addend coordinates and tangent; no outer QROM',
        whole={key:whole[key] for key in ('k','n','f','p_hat','p_upper')})
    path=out/'manifest.json'
    if not path.exists():
        write_json(path,fixed | dict(created_utc=datetime.now(timezone.utc).isoformat(),environment=env,
            cumulative_seed=secrets.randbits(256),circuit_choice_seed=secrets.randbits(256),
            measurement_nonce=secrets.token_hex(32)))
    registration=read_json(path)
    if any(registration.get(key)!=value for key,value in fixed.items()):
        raise ValueError(f'Registration changed for k={k}')
    return out,registration,digest(path)


def interval(p,n,tail,method,f=None):
    if method=='CP':
        return [max(0.,1-failure_upper(n-f,n,tail)),failure_upper(f,n,tail)]
    return [max(0.,1-kl_upper(1-p,n,tail)),kl_upper(p,n,tail)]


def comparison(results,plan,repo):
    alpha=plan['comparison_family_alpha']/plan['comparisons']
    tail=alpha/4
    assurance=plan['correctness_family_alpha']/plan['correctness_upper_bounds']
    legacy_path=repo/'paper_results/2026-12-13/summary.json'
    legacy={r['k']:r for r in read_json(legacy_path)['runs'] if r['complete']}
    rows=[]
    for result in results:
        k,n=result['k'],result['n']
        w=result['whole']
        wci=interval(w['p_hat'],n,tail,'CP',w['f'])
        row=dict(k=k,n=n,whole=w | dict(comparison_component_interval=wci,
                                       simultaneous_upper=failure_upper(w['f'],n,assurance)))
        for name,method in [('main','CP'),('secondary','KL')]:
            outcome=result[name]
            local=interval(outcome['p'],n,tail,method,outcome['f'])
            contrast=[32*local[0]-wci[1],32*local[1]-wci[0]]
            row[name]=outcome | dict(comparison_component_interval=local,difference=outcome['extrapolation']-w['p_hat'],
                difference_interval=contrast,significant=contrast[0]>0 or contrast[1]<0)
        if k in legacy:
            r=legacy[k];ln,lf=r['random_shots'],r['failures']
            row['legacy_one_addition']=dict(n=ln,f=lf,interval=interval(lf/ln,ln,tail,'CP',lf))
        rows.append(row)
    return dict(comparison_plan=plan,interval_component_tail=tail,contrast_alpha=alpha,
                correctness_per_upper_alpha=assurance,legacy_source_sha256=digest(legacy_path),results=rows)


def render(root,value,elapsed):
    lines=['# ECAdd32 と修正後1点加算の比較 k=22〜27','',
      '各kの局所検証は、該当する32段版で使った32本のECAddコアと、G側の256ビットスカラー102,400個を再利用した。各kについて独立に生成した累積点側のスカラーと組にし、全32本で同じ組を使用した。保持レジスタ・出力点・作業ビット・位相を検査した。外側のQROMは32段版に含まれる。',
      '32段版の k=23 は k=22 のG・Q入力集合を同じ順序で再利用した。回路ハッシュの生成規則と測定乱数の導出規則は従来と同じで、k=23 の回路・測定seedは固有である。他の5条件の32段結果は保存済み集計を使用した。',
      '', '## 失敗率と保証用の片側上限','',
      '全体の誤認定予算 2⁻¹²⁸ を18本に均等配分した。対象は6条件の32段失敗率と、同じ6条件それぞれの局所主評価・局所補助評価である。局所評価の保証対象は一様ランダムにコアを選ぶ仮想回路の平均失敗率。主評価と32段版はClopper–Pearson、局所補助評価は独立な入力102,400組に対する二値KLのChernoff上限を使った。各コア単独の保証はこの18本に含めていない。','',
      '| k | 32段 失敗数 / 上限 | 局所主評価 失敗数 / 上限 | 局所補助評価 失敗数 / 上限 |',
      '|---:|---:|---:|---:|']
    pc=lambda x:f'{100*x:.8f}%'
    for r in value['results']:
        w,a,b=(r[k] for k in ('whole','main','secondary'))
        lines.append(f'| {r["k"]} | {w["f"]} / {pc(w["simultaneous_upper"])} | {a["f"]} / {pc(a["upper"])} | {b["f"]} / {pc(b["upper"])} |')
    lines.extend(['','32段と局所主評価の分母は各102,400。局所補助評価は各3,276,800実行の平均で、保証用の独立標本数は102,400。','','## 32倍の外挿と32段実測の差','',
      '差は「局所の観測失敗率×32 − 32段実測失敗率」とした。6条件×2比較に対し、両側有意水準0.05/12を割り当てた。各比較では局所率・32段率の両側区間に残りの誤差予算を半分ずつ配分し、区間の端点から差の区間を構成した。これは標本の共有を許す保守的な方法である。0を含む差の区間は有意差なしとした。外挿値に32段回路の失敗確率を保証する意味はない。',
      '既存の32段結果、同じkのG側スカラー、k=22とk=23の共通G・Q集合を使用しているため、この比較は完全に独立した確認実験ではない。','',
      '| k | 32段実測 | 主評価の局所率 / 32倍 | 主評価の差の区間 / 判定 | 補助評価の局所率 / 32倍 | 補助評価の差の区間 / 判定 |',
      '|---:|---:|---:|---:|---:|---:|'])
    for r in value['results']:
        def ci(name):
            z=r[name];l,h=z['difference_interval']
            return f'[{pc(l)}, {pc(h)}] / {"有意" if z["significant"] else "有意差なし"}'
        a,b=r['main'],r['secondary']
        lines.append(f'| {r["k"]} | {pc(r["whole"]["p_hat"])} | {pc(a["p"])} / {pc(a["extrapolation"])} | {ci("main")} | {pc(b["p"])} / {pc(b["extrapolation"])} | {ci("secondary")} |')
    lines.extend(['','## 参考：旧1点加算の保存済み結果','',
                  '旧1点加算の主実験について、新しい差の評価に使う成分区間と同じ両側水準でClopper–Pearson区間を再計算した。旧版の回路・入力分布に対する参考値であり、上記の12比較と18本の保証には含めていない。',
                  '', '| k | 旧1点加算の失敗数 / 標本数 | 再計算した両側区間 |','|---:|---:|---:|'])
    for r in value['results']:
        old=r.get('legacy_one_addition')
        if old:
            lo,hi=old['interval']
            lines.append(f'| {r["k"]} | {old["f"]} / {old["n"]:,} | [{pc(lo)}, {pc(hi)}] |')
        else:
            lines.append(f'| {r["k"]} | 主実験の記録なし | — |')
    lines.extend(['',f'局所の実行・集計時間 {elapsed/60:.2f} 分。各条件の入力・seed・全コア成否行列は local-kXX フォルダに保存。',''])
    (root/'comparison-report.md').write_text('\n'.join(lines))


def run(root,previous):
    start=time.monotonic()
    with lock(root/'.local-run.lock'):
        plan=read_json(root/'comparison-plan.json')
        if digest(previous/'ECADD32_GKZ_RESULTS.json')!=plan['historical_summary_sha256']:
            raise ValueError('Historical results changed')
        binary_root=root/'whole-k23'
        prep=read_json(binary_root/'preparation.json')
        env=environment(native=False)
        if source_hashes()!=prep['sources'] or env['kickmix_sha256']!=prep['dependencies']['kickmix_sha256']:
            raise ValueError('Source or Kickmix build changed')
        registrations=[local_registration(root,previous,k,plan,env) for k in plan['k_values']]
        records=[core for _,p,_ in registrations for core in p['cores']]
        with ThreadPoolExecutor(max_workers=12) as pool:
            for _ in pool.map(lambda core:verify_files(binary_root,[core]),records):
                pass
        peak=max(rec['bytes'] for rec in records)
        workers,budget=resources(Namespace(workers=None,memory_gib=None),576,3*peak+(1<<30))
        jobs,ready,used_seeds=[],[],set()
        for out,local,sha in registrations:
            meta=prepare_inputs(out,previous,local,workers)
            seeds={seed for subs in meta['measurement_seeds'] for seed in subs}
            if len(seeds)!=STAGES*len(local['ranges']) or seeds & used_seeds:
                raise ValueError('Duplicate measurement seed across conditions')
            used_seeds.update(seeds)
            (out/'shards').mkdir(exist_ok=True)
            for idx,core in enumerate(local['cores']):
                chunks=[[] for _ in range(3)]
                for shard,(lo,hi) in enumerate(local['ranges']):
                    if checkpoint(out,local,meta,sha,idx,shard,[lo,hi],False) is None:
                        chunks[shard//10].append((shard,lo,hi,meta['measurement_seeds'][idx][shard]))
                jobs.extend((local['k'],out,idx,core,chunk,sha) for chunk in chunks if chunk)
            ready.append((out,local,meta,sha))
        print(f'Frozen all six local cohorts, {len(jobs)} groups on {workers} workers, {(budget or 0)/(1<<30):.1f} GiB',flush=True)
        done=0
        if jobs:
            with ProcessPoolExecutor(max_workers=workers,mp_context=mp.get_context('spawn')) as pool:
                todo={pool.submit(measure_group,out,binary_root,idx,core,chunk,sha):k
                      for k,out,idx,core,chunk,sha in jobs}
                for future in as_completed(todo):
                    idx,n,elapsed=future.result()
                    done+=1
                    print(f'k={todo[future]} core={idx:02d}: {n} shards, {elapsed:.1f}s ({done}/{len(jobs)})',flush=True)
        elapsed=time.monotonic()-start
        values=[summarize(out,p,m,sha,elapsed,workers) for out,p,m,sha in ready]
        joined=comparison(values,plan,previous.parent.parent)
        write_json(root/'comparison-summary.json',joined)
        render(root,joined,elapsed)

if __name__=='__main__':
    run(*(Path(v).resolve() for v in sys.argv[1:3]))
