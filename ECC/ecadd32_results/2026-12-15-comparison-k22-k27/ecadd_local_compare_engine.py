#!/usr/bin/env python3
"""Check the exact exported ECAdd32 cores on a common full-width input cohort."""
from argparse import ArgumentParser, Namespace
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from functools import partial
import hashlib
import math
import multiprocessing as mp
from pathlib import Path
import random
import secrets
import sys
import time

from common import digest
from common.curve import add
from ecadd32 import (CONFIRM_SHOTS, GIB, lock, read_shard, registered_files, resources,
                    shard_identity, shard_path, verify_files)
from ecadd32_circuit import (CORE_WIRES, G, MONTGOMERY, N, P256, STAGES, bit_matrix, environment,
                            memory_peak_bytes, read_json, reference_tables, seed_for, source_hashes,
                            write_json)
from semantic_ecadd import case_values, failure_upper

FIELDS = ('a', 'b', 'x', 'y', 'lam_r', 'sum_x', 'sum_y')
MASKS = {'point': 1, 'phase': 2, 'scratch': 4, 'preserved': 8}


def save_array(path, data):
    import numpy as np

    temp = path.with_suffix('.tmp')
    try:
        with temp.open('wb') as stream:
            np.save(stream, data, allow_pickle=False)
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


def original_scalars(source,plan):
    full, sha = registered_files(source,'confirm')
    if sha != plan['cohort_registration_sha256'] or full['ranges'] != plan['ranges']:
        raise ValueError('Original sampling registration changed')
    cohort = plan['cohort_k']
    row = next(row for row in full['circuits'] if row['k'] == cohort)
    scalars, provenance = [], []
    for shard,interval in enumerate(plan['ranges']):
        path = shard_path(source,'confirm',cohort,shard)
        stored = read_shard(path,shard_identity(full,sha,row,shard,interval))
        seeds = stored['seeds']
        want_seed = seed_for('scalar inputs v1',full['seed'],'confirm',row['circuit_id'],shard)
        if seeds['input'] != want_seed:
            raise ValueError('Archived input seed disagrees with source registration')
        rng = random.Random(want_seed)
        pairs = [(rng.getrandbits(N),rng.getrandbits(N)) for _ in range(interval[1]-interval[0])]
        both = b''.join(a.to_bytes(32,'big')+b.to_bytes(32,'big') for a,b in pairs)
        if hashlib.sha256(both).hexdigest() != seeds['input_sha256']:
            raise ValueError('Regenerated G/Q scalars disagree with the original input hash')
        scalars.extend(a for a,_ in pairs)
        provenance.append(dict(shard=shard,interval=interval,archive_sha256=digest(path),
                               input_seed=want_seed,input_gq_sha256=seeds['input_sha256'],
                               original_measurement_seed=seeds['measurement']))
    return scalars,provenance


def make_points(scalars):
    import numpy as np

    tables = reference_tables(G)[:32]
    def point(scalar):
        acc = None
        for i,table in enumerate(tables):
            acc = add(acc,table[(scalar >> (8*i)) & 255])
        return acc
    data = bytearray()
    for a,b in scalars:
        first,second = point(a),point(b)
        registers = case_values(first,second,N,P256)
        sx,sy = add(first,second) or (0,0)
        values = [registers[field] for field in FIELDS[:5]]+[sx*MONTGOMERY%P256,sy*MONTGOMERY%P256]
        for value in values:
            data.extend(value.to_bytes(32,'big'))
    return np.frombuffer(data,dtype=np.uint8).reshape(-1,len(FIELDS),32)


def prepare_inputs(out,source,plan,workers):
    import numpy as np

    record = out/'inputs-manifest.json'
    if record.exists():
        meta = read_json(record)
        if meta['registration_sha256'] != digest(out/'manifest.json'):
            raise ValueError('Input data refers to a different experiment')
        verify_files(out,meta['artifacts'])
        return meta
    start = time.monotonic()
    scalars,provenance = original_scalars(source,plan)
    rng = random.Random(plan['cumulative_seed'])
    pairs = [(a,rng.getrandbits(N)) for a in scalars]
    raw = b''.join(a.to_bytes(32,'big')+b.to_bytes(32,'big') for a,b in pairs)
    save_array(out/'input-scalars.npy',np.frombuffer(raw,dtype=np.uint8).reshape(-1,2,32))
    choice_rng = random.Random(plan['circuit_choice_seed'])
    choices = np.fromiter((choice_rng.randrange(STAGES) for _ in pairs),dtype=np.uint8,count=len(pairs))
    save_array(out/'selected-cores.npy',choices)
    jobs = [pairs[lo:hi] for lo,hi in plan['ranges']]
    with ProcessPoolExecutor(max_workers=workers,mp_context=mp.get_context('spawn')) as pool:
        points = np.concatenate(list(pool.map(make_points,jobs)))
    save_array(out/'input-registers.npy',points)
    seeds = [[seed_for('local HMR v1',plan['measurement_nonce'],core,shard)
              for shard in range(len(plan['ranges']))] for core in range(STAGES)]
    flat = [s for row in seeds for s in row]
    if len(set(flat)) != len(flat) or set(flat) & {p['original_measurement_seed'] for p in provenance}:
        raise ValueError('Reused measurement seed')
    paths = [out/name for name in ('input-scalars.npy','selected-cores.npy','input-registers.npy')]
    meta = dict(registration_sha256=digest(out/'manifest.json'),input_count=len(pairs),
                scalar_order=['addend_G_scalar_from_32_stage','independent_accumulator_G_scalar'],
                register_order=list(FIELDS), encoding='uint8 arrays with final axis of 32 bytes in big-endian order; registers use Montgomery form',
                original_inputs=provenance,measurement_seeds=seeds,
                artifacts=[dict(path=p.name,sha256=digest(p),bytes=p.stat().st_size) for p in paths],
                preparation_seconds=time.monotonic()-start)
    write_json(record,meta)
    print(f'Frozen {len(pairs):,} shared inputs; all {len(provenance)} original G/Q shard digests verified',flush=True)
    return meta


def measure_group(out,source,core_index,core,jobs,registration):
    import kickmix as km
    import numpy as np

    started = time.monotonic()
    circuit = km.Circuit.from_file(str(source/core['path']))
    if circuit.num_qubits != core['cost']['qubits']:
        raise ValueError('Loaded circuit has a different qubit count')
    regs = np.load(out/'input-registers.npy',mmap_mode='r',allow_pickle=False)
    wires = {name:[km.q(w) for w in indices] for name,indices in CORE_WIRES.items()}
    externally_used = {w for indices in CORE_WIRES.values() for w in indices}
    scratch = [km.q(w) for w in range(circuit.num_qubits) if w not in externally_used]
    for shard,lo,hi,seed in jobs:
        start = time.monotonic()
        n = hi-lo
        expected = np.unpackbits(regs[lo:hi],axis=2,bitorder='big').astype(np.bool_)
        sim = km.Simulator(batch_size=n,seed=seed)
        for i,name in enumerate(FIELDS[:5]):
            sim.write_across_shots(wires[name],expected[:,i,:].T)
        sim.do(circuit)
        bad = np.zeros(n,dtype=np.uint8)
        for i,name in ((5,'x'),(6,'y'),(0,'a'),(1,'b'),(4,'lam_r')):
            mismatch = (sim.read_across_shots(wires[name]) != expected[:,i,:].T).any(axis=0)
            bad[mismatch] |= MASKS['point' if i >= 5 else 'preserved']
        bad[np.asarray(sim.read_phase_flipped_across_shots())] |= MASKS['phase']
        bad[sim.read_across_shots(scratch).any(axis=0)] |= MASKS['scratch']
        stem = out/'shards'/f'{core_index:02d}-{shard:02d}'
        array = stem.with_suffix('.npy')
        save_array(array,bad)
        write_json(stem.with_suffix('.json'),dict(registration_sha256=registration,core=core_index,shard=shard,
            sample_range=[lo,hi],seed=seed,circuit_sha256=core['sha256'],data_sha256=digest(array),
            failures=int(np.count_nonzero(bad)),seconds=time.monotonic()-start,
            peak_worker_bytes=memory_peak_bytes()))
    return core_index,len(jobs),time.monotonic()-started


def checkpoint(out,plan,meta,registration,core,shard,interval,required):
    import numpy as np

    n = core
    stem = out/'shards'/f'{n:02d}-{shard:02d}'
    path = stem.with_suffix('.json')
    if not path.exists() and not required:
        return None
    state = read_json(path)
    expected = dict(registration_sha256=registration,core=n,shard=shard,
                    sample_range=interval,seed=meta['measurement_seeds'][n][shard],
                    circuit_sha256=plan['cores'][n]['sha256'])
    array = stem.with_suffix('.npy')
    if any(state[k]!=v for k,v in expected.items()) or digest(array)!=state['data_sha256']:
        raise ValueError(f'Mismatched checkpoint {stem}')
    data = np.load(array,allow_pickle=False)
    if (data.shape!=(interval[1]-interval[0],) or data.dtype!=np.uint8
            or data.max()>sum(MASKS.values()) or np.count_nonzero(data)!=state['failures']):
        raise ValueError(f'Invalid masks for {stem}')
    return data,state


def kl_upper(p,n,delta):
    if p == 0:
        return -math.expm1(math.log(delta)/n)
    if p == 1:
        return 1.0
    lo,hi = p,1.0
    threshold = -math.log(delta)/n
    for _ in range(100):
        q = (lo+hi)/2
        if not lo<q<hi:
            break
        kl = p*math.log(p/q) + (1-p)*(math.log1p(-p)-math.log1p(-q))
        if kl >= threshold:
            hi = q
        else:
            lo = q
    return hi


def summarize(out,plan,meta,registration,elapsed,workers):
    import numpy as np

    rows = np.zeros((plan['n'],STAGES),dtype=np.uint8)
    timing = 0.0
    peak = 0
    for core in range(STAGES):
        for shard,(lo,hi) in enumerate(plan['ranges']):
            data,state = checkpoint(out,plan,meta,registration,core,shard,[lo,hi],True)
            rows[lo:hi,core] = data
            timing += state['seconds']
            peak = max(peak,state['peak_worker_bytes'])
    path = out/'failure-masks.npy'
    save_array(path,rows)
    choices = np.load(out/'selected-cores.npy',allow_pickle=False)
    n,delta = plan['n'],plan['delta']
    fail = rows != 0
    per_core = [int(x) for x in fail.sum(axis=0)]
    selected = int(fail[np.arange(n),choices].sum())
    count = sum(per_core)
    p1,p2 = selected/n,count/(n*STAGES)
    result = dict(k=plan['k'],n=n,delta=delta,registration_sha256=registration,
        source_circuit_sha256=plan['source_circuit_sha256'],source_registration_sha256=plan['source_registration_sha256'],
        total_core_executions=n*STAGES,main=dict(f=selected,p=p1,upper=failure_upper(selected,n,delta),extrapolation=p1*32),
        secondary=dict(f=count,p=p2,upper=kl_upper(p2,n,delta),extrapolation=p2*32),
        whole=plan['whole'],per_core=[dict(index=i,sha256=plan['cores'][i]['sha256'],f=f,p=f/n,
                 categories={name:int(np.count_nonzero(rows[:,i]&flag)) for name,flag in MASKS.items()})
                 for i,f in enumerate(per_core)],
        failed_input_rows=int(fail.any(axis=1).sum()),max_failed_cores_per_input=int(fail.sum(axis=1).max()),
        outcome_matrix=dict(path=path.name,sha256=digest(path),shape=list(rows.shape),mask_bits=MASKS),
        workers=workers,elapsed_seconds=elapsed,summed_shard_seconds=timing,peak_worker_bytes=peak)
    write_json(out/'summary.json',result)
    print(result['main'],result['secondary'],flush=True)
    return result


