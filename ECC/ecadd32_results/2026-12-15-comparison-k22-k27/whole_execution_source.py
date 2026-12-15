"""Run the missing ECAdd32 k=23 condition on the historical k=22 cohort."""
from argparse import Namespace
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import partial
import hashlib
import multiprocessing as mp
from pathlib import Path
import random
import secrets
import sys
import time

from common import digest
from ecadd32 import (check_manifest, lock, ranges_for, read_shard, registered_files, report, resources,
                    shard_identity, shard_path)
from ecadd32_circuit import (Batch, N, environment, forced_inputs, memory_peak_bytes, read_json,
                            run_batches, seed_for, source_hashes, write_json)

def measure(out, cfg, sha, row, group, env, save_memory):
    preparation = read_json(out/'preparation.json')
    circuit = read_json(out/row['path'])
    q = tuple(preparation['q'])
    batches, ids, seeds = [], [], []
    for shard,interval in group:
        start,end = interval
        seed = cfg['input_seeds'][shard] if shard >= 0 else None
        m_seed = seed_for('HMR measurements v1',cfg['seed'],cfg['stage'],row['circuit_id'],shard)
        if seed is None:
            inputs = forced_inputs(q,preparation['test_key'])
        else:
            rng = random.Random(seed)
            inputs = [(None,rng.getrandbits(N),rng.getrandbits(N)) for _ in range(end-start)]
        sample_hash = hashlib.sha256(b''.join(a.to_bytes(32,'big')+b.to_bytes(32,'big')
                                           for _,a,b in inputs)).hexdigest()
        if shard >= 0 and sample_hash != cfg['input_hashes'][shard]:
            raise ValueError('The historical G/Q cohort changed')
        batches.append(Batch(inputs,start,m_seed))
        ids.append(shard_identity(cfg,sha,row,shard,interval))
        seeds.append(dict(input=seed,measurement=m_seed,input_sha256=sample_hash))
    records,elapsed = run_batches(out,circuit,batches,q,memory_saving=save_memory)
    for ident,seed,result in zip(ids,seeds,records):
        path = shard_path(out,'confirm',23,ident['shard_id'])
        write_json(path,ident | dict(result=result,seeds=seed,group_seconds=elapsed,
            environment=env,group=[s for s,_ in group],worker_peak_bytes=memory_peak_bytes()))
    return group,elapsed

def run(root,previous):
    out=root/'whole-k23'
    plan=read_json(root/'comparison-plan.json')
    lock_path=out/'.run-confirm.lock'
    with lock(lock_path):
        prep=read_json(out/'preparation.json')
        env=environment(native=False)
        if prep['sources']!=source_hashes() or env['kickmix_sha256']!=prep['dependencies']['kickmix_sha256']:
            raise ValueError('Source or Kickmix build changed')
        historical,hsha=registered_files(previous,'confirm')
        if hsha != plan['historical_registration_sha256']:
            raise ValueError('Historical registration changed')
        hist=next(row for row in historical['circuits'] if row['k']==22)
        inputs = [read_shard(shard_path(previous,'confirm',22,i),
                    shard_identity(historical,hsha,hist,i,interval))['seeds']
                  for i,interval in enumerate(plan['ranges'])]
        circpath=out/'circuit-k23.json'
        circ=read_json(circpath)
        check_manifest(out,circ)
        item=dict(k=23,path=circpath.name,circuit_id=digest(circpath))
        fixed=dict(schema=1,stage='confirm',circuits=[item],shots=plan['n'],
            target=.001,delta=plan['correctness_family_alpha']/plan['correctness_upper_bounds'],
            ranges=plan['ranges'],shard_size=historical['shard_size'],
            preparation_sha256=digest(out/'preparation.json'), anchor_registration_sha256=hsha,
            anchor_circuit_id=hist['circuit_id'], anchor_k=22,
            input_seeds=[record['input'] for record in inputs],
            input_hashes=[record['input_sha256'] for record in inputs],
            comparison_plan_sha256=digest(root/'comparison-plan.json'),
            runner_sha256=digest(Path(__file__)),
            seed_derivation='Historical k22 G/Q inputs. Original SHA256 HMR rule with fresh k23 nonce, circuit ID, and shard ID.')
        path=out/'confirm.json'
        if not path.exists():
            write_json(path,fixed | dict(seed=secrets.token_hex(32),timestamp=time.time()))
        cfg,sha=registered_files(out,'confirm')
        if any(cfg.get(k)!=v for k,v in fixed.items()):
            raise ValueError('k23 registration differs')
        seeds=[seed_for('HMR measurements v1',cfg['seed'],'confirm',item['circuit_id'],shard)
               for shard in range(-1,len(inputs))]
        if len(set(seeds))!=len(seeds) or set(seeds)&{r['measurement'] for r in inputs}:
            raise ValueError('Measurement seed reuse')
        pending=[]
        shard_path(out,'confirm',23,0).parent.mkdir(parents=True,exist_ok=True)
        for shard,interval in ranges_for(cfg,prep):
            dest=shard_path(out,'confirm',23,shard)
            if not dest.exists():
                pending.append((shard,interval))
            else:
                read_shard(dest,shard_identity(cfg,sha,item,shard,interval))
        if pending:
            groups=[[job] for job in pending]
            if len(groups)>1 and pending[0][0]==-1:
                groups[1]=groups[0]+groups[1]
                groups.pop(0)
            peak=max(x[key]['bytes'] for x in circ['stages'] for key in ('lookup','core'))
            base=4*peak+(1<<29)
            workers,budget=resources(Namespace(workers=None,memory_gib=None),len(groups),base)
            save_memory=budget is None or budget//workers<base
            print(f'Whole k23: {len(groups)} groups on {workers} workers; registration {sha}',flush=True)
            execute=partial(measure,out,cfg,sha,item,env=env,save_memory=save_memory)
            with ProcessPoolExecutor(max_workers=workers,mp_context=mp.get_context('spawn')) as pool:
                for future in as_completed([pool.submit(execute,g) for g in groups]):
                    group,elapsed=future.result()
                    print('Whole k23:',[shard for shard,_ in group],round(elapsed,1),flush=True)
        report(Namespace(out=out,stage='confirm'))

if __name__=='__main__':
    run(*(Path(arg).resolve() for arg in sys.argv[1:3]))
