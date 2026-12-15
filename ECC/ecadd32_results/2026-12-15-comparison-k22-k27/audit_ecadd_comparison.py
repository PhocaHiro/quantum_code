"""Audit all saved outcomes and expose the recalculated historical intervals."""
from pathlib import Path
import math
import sys

import mpmath as mp
import numpy as np
from scipy.stats import beta

from common import digest
from ecadd32_circuit import read_json, write_json

def cp(f,n,tail):
    lo=float(beta.ppf(tail,f,n-f+1)) if f else 0.
    hi=float(beta.isf(tail,f+1,n-f)) if f<n else 1.
    return lo,hi

def check_cp_upper(f,n,p,delta):
    q=mp.mpf(p)
    pmf=(1-q)**n
    cdf=pmf
    for j in range(f):
        pmf*=((n-j)/(mp.mpf(j)+1))*q/(1-q)
        cdf+=pmf
    assert abs(mp.log(cdf/delta)) < mp.mpf('1e-8')

def audit(root):
    previous=root.parent/'2026-12-14'
    full=read_json(previous/'confirm.json')
    k23=read_json(root/'whole-k23/confirm.json')
    assert full['ranges']==k23['ranges']
    for j in range(len(full['ranges'])):
        old=read_json(previous/'results/confirm/k22'/f'{j:05d}.json')['seeds']
        new=read_json(root/'whole-k23/results/confirm/k23'/f'{j:05d}.json')['seeds']
        assert k23['input_hashes'][j]==new['input_sha256']==old['input_sha256']
        assert old['measurement']!=new['measurement']
    output=root/'comparison-summary.json'
    summary=read_json(output)
    assert [r['k'] for r in summary['results']]==list(range(22,28))
    assert summary['comparison_plan']['historical_registration_sha256']==digest(previous/'confirm.json')
    tail=summary['interval_component_tail']
    delta=mp.mpf(2)**-128/18
    assert math.isclose(summary['correctness_per_upper_alpha'],float(delta))
    mp.mp.dps=65
    seeds=set()
    for row in summary['results']:
        k,n=row['k'],row['n']
        loc=root/f'local-k{k:02d}'
        t=read_json(loc/'summary.json')
        config=read_json(loc/'manifest.json')
        sampling=read_json(loc/'inputs-manifest.json')
        flags=np.load(loc/'failure-masks.npy')
        choices=np.load(loc/'selected-cores.npy')
        assert digest(loc/'failure-masks.npy')==t['outcome_matrix']['sha256']
        assert flags.shape==(102400,32) and choices.shape==(102400,)
        assert np.count_nonzero(flags)==row['secondary']['f']
        assert np.count_nonzero(flags[np.arange(n),choices])==row['main']['f']
        source_npy=np.load(loc/'input-scalars.npy',mmap_mode='r')
        assert source_npy.shape==(n,2,32)
        assert len(list((loc/'shards').glob('*.json')))==960
        new={s for rec in sampling['measurement_seeds'] for s in rec}
        assert len(new)==960 and new.isdisjoint(seeds)
        seeds |= new
        source=root/'whole-k23' if k==23 else previous
        assert digest(source/f'circuit-k{k:02d}.json')==t['source_circuit_sha256']
        assert digest(loc/'manifest.json')==t['registration_sha256']
        core_digest=[part['core']['sha256'] for part in read_json(source/f'circuit-k{k:02d}.json')['stages']]
        assert core_digest==[core['sha256'] for core in config['cores']]
        for method in ('whole','main'):
            r=row[method]; u=r['simultaneous_upper'] if method=='whole' else r['upper']
            check_cp_upper(r['f'],n,u,delta)
            assert all(abs(a-b)<1e-12 for a,b in zip(cp(r['f'],n,tail),r['comparison_component_interval']))
        x,y=map(mp.mpf,(row['secondary']['p'],row['secondary']['upper']))
        kl=(x*mp.log(x/y) if x else 0)+(1-x)*mp.log((1-x)/(1-y))
        assert abs(n*kl+mp.log(delta))<1e-8
    pilot_file=root.parent.parent/'k_sweep_results/analysis.json'
    old=next(r for r in read_json(pilot_file)['runs'] if r['k']==23 and r['stage']=='pilot')
    f,n=old['failures'],old['random_shots']
    bounds=cp(f,n,tail)
    summary['legacy_k23_pilot_reference']=dict(k=23,stage='pilot',f=f,n=n,
        interval=bounds,source_sha256=digest(pilot_file))
    summary['audit']=dict(local_outcome_count=6*102400*32,shards=6*960,
        original_k22_k23_match=True,kickmix_measurement_seeds_unique=len(seeds),
        simultaneous_upper_bounds_verified=18)
    write_json(output,summary)
    report=root/'comparison-report.md'
    before=report.read_text()
    marker='## 再計算した32段版の両側区間'
    if marker not in before:
        sections=['',marker,'','従来の32段版の保存済み失敗数も含め、差の評価に再利用した両側区間を示す。','',
                  '| k | 失敗数 / 軌道 | 再計算した両側区間 |','|---:|---:|---:|']
        for row in summary['results']:
            w=row['whole'];lo,hi=w['comparison_component_interval']
            sections.append(f'| {row["k"]} | {w["f"]} / {w["n"]:,} | [{lo*100:.8f}%, {hi*100:.8f}%] |')
        sections.extend(['',f'旧 k=23 には探索用の保存記録もある。8,192件中{f}件で、同じ成分区間の水準で再計算した参考区間は [{bounds[0]*100:.8f}%, {bounds[1]*100:.8f}%]。旧探索の記録として扱い、主比較の12本と保証用の18本には含めていない。',''])
        with report.open('a') as stream:
            stream.write('\n'.join(sections))
    print('Audit verified 19,660,800 local executions, 5,760 shards, 18 bounds and identical k22/k23 G/Q inputs.')
    for r in summary['results']:
        print(r['k'],r['whole']['f'],r['main']['f'],r['secondary']['f'],r['main']['significant'],r['secondary']['significant'])

if __name__=='__main__':
    audit(Path(sys.argv[1]).resolve())
