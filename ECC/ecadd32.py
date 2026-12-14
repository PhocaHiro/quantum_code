#!/usr/bin/env python3
"""Build, preregister, run, and report fixed 32-stage ECAdd experiments."""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import contextmanager
from datetime import datetime, timezone
import fcntl
import hashlib
from functools import partial
import json
import multiprocessing
import os
from pathlib import Path
import random
import re
import secrets
import subprocess
import sys
import time

from common import digest
from ecadd32_circuit import (
    G, N, STAGES, TEST_KEY, TEST_KEY_LABEL, WINDOW, Batch, build_cores, build_lookup,
    cost_summary, curve_point, environment, forced_inputs, memory_peak_bytes,
    mul, read_json, run_batches, seed_for, source_hashes, window_bases, write_json,
)
from semantic_ecadd import failure_upper

GRID = (0, 22, 24, 25, 26, 27)
DELTA = 2.0**-128
TARGET = .001
CONFIRM_SHOTS = 102400
GIB = 1 << 30


@contextmanager
def lock(path):
    with path.open('a') as stream:
        fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield


def available_memory():
    if sys.platform == 'darwin':
        try:
            stats = subprocess.check_output(['vm_stat'], text=True)
            unit = int(re.search(r'page size of (\d+) bytes', stats)[1])
            pages = re.findall(r'Pages (?:free|inactive|speculative):\s+(\d+)', stats)
            return unit*sum(map(int, pages))
        except (OSError, subprocess.SubprocessError, TypeError, ValueError):
            return None
    try:
        mem = re.search(r'^MemAvailable:\s+(\d+)', Path('/proc/meminfo').read_text(), re.M)
        available = int(mem[1])*1024
        # Respect a Linux cgroup limit when the container has one.
        controller = Path('/sys/fs/cgroup')
        if (controller/'memory.max').is_file():
            limit = (controller/'memory.max').read_text().strip()
            if limit != 'max':
                available = min(available, int(limit)-int((controller/'memory.current').read_text()))
        return max(0, available)
    except (OSError, TypeError, ValueError):
        return None


def resources(args, jobs, per_worker):
    cpus = getattr(os, 'process_cpu_count', os.cpu_count)() or 1
    memory = int(args.memory_gib*GIB) if args.memory_gib is not None else available_memory()
    usable = (memory*4//5 if args.memory_gib is None else memory) if memory is not None else None
    memory_workers = max(1, usable//per_worker) if usable is not None else 1
    workers = min(args.workers or cpus, memory_workers, jobs)
    return workers, usable


def circuit_manifest(out, k):
    return out / f'circuit-k{k:02d}.json'


def prepare(args):
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    with lock(out/'.prepare.lock'):
        (out/'circuits').mkdir(exist_ok=True)
        q = curve_point(tuple(args.q)) if args.q else mul(TEST_KEY, G)
        d = TEST_KEY if not args.q else None
        ks = sorted(set(args.k if args.k is not None else (0,) if args.fixed_inverse else GRID))
        if args.fixed_inverse and ks != [0]:
            raise ValueError('The independent fixed-iteration inverse experiment uses only k=0')
        environment_info = environment()
        configuration = dict(schema=1, experiment='ecadd32-fixed-inverse' if args.fixed_inverse else 'ecadd32-gkz',
                             q=q, test_key=d, test_key_label=TEST_KEY_LABEL if d is not None else None,
                             initial_point=None, bits=N, window=WINDOW, stages=STAGES,
                             scalar_range=[0, 2**N], hash_root=args.circuit_seed, qrom='exact XOR lookup twice',
                             arithmetic=['confirmed Montgomery widths and reduction',
                                         'finite f2 is the inverse-point flag'], sources=source_hashes(),
                             dependencies={key: environment_info[key] for key in
                                           ('packages', 'source_commits', 'kickmix_sha256', 'native_sha256')})
        config_path = out/'preparation.json'
        if config_path.exists():
            if read_json(config_path) != read_json_string(configuration):
                raise ValueError('Preparation conditions differ. Use a fresh output directory.')
        else:
            write_json(config_path, configuration)
            write_json(out/'environment.json', environment_info)
        lookups_path = out/'lookups.json'
        workers, memory = resources(args, STAGES, 2*GIB)
        print(f'Prepare using up to {workers} workers, memory budget {memory}', flush=True)
        if lookups_path.exists():
            lookups = read_json(lookups_path)
            verify_files(out, [stage[key] for stage in lookups for key in ('table', 'lookup')])
        else:
            with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context('spawn')) as pool:
                lookups = list(pool.map(partial(build_lookup, out=out), range(STAGES), window_bases(q)))
            write_json(lookups_path, lookups)
        for k in ks:
            path = circuit_manifest(out, k)
            if path.exists():
                check_manifest(out, read_json(path))
                continue
            cores = build_cores(out, k, args.circuit_seed, args.fixed_inverse, workers)
            stages = [lookup | {'core': core} for lookup, core in zip(lookups, cores)]
            if any(stage['core']['cost']['replaced_sites'] == 0 for stage in stages) and k:
                raise ValueError('Approximate circuit has no replaced predicates')
            write_json(path, dict(schema=1, k=k, stages=stages, cost=cost_summary(stages),
                                  preparation_sha256=digest(config_path)))
            print(f'k={k} frozen as {digest(path)}', flush=True)


def read_json_string(value):
    # Normalize tuples so comparing fresh specifications with saved JSON is exact.
    return json.loads(json.dumps(value))


def verify_files(out, files):
    for name, record in {f['path']: f for f in files}.items():
        path = out/name
        if path.stat().st_size != record['bytes'] or digest(path) != record['sha256']:
            raise ValueError(f'Circuit artifact changed: {path}')


def check_manifest(out, manifest):
    if manifest['preparation_sha256'] != digest(out/'preparation.json'):
        raise ValueError('Preparation hash mismatch')
    if [stage['index'] for stage in manifest['stages']] != list(range(STAGES)):
        raise ValueError('Missing or out-of-order circuit stage')
    verify_files(out, [stage[key] for stage in manifest['stages'] for key in ('table', 'lookup', 'core')])


def shard_ranges(shots, size):
    return [[start, min(start+size, shots)] for start in range(0, shots, size)]


def register(args):
    out = args.out
    if args.stage in ('confirm', 'baseline'):
        if args.shots not in (None, CONFIRM_SHOTS):
            raise ValueError('Confirmation and baseline require 102400 random trajectories')
        shots = CONFIRM_SHOTS
    else:
        shots = args.shots or (8192 if args.stage == 'pilot' else 16)
    ks = sorted(set(args.k if args.k is not None else GRID if args.stage == 'pilot' else [0]))
    if args.stage == 'confirm' and (len(ks) != 1 or ks[0] == 0):
        raise ValueError('Register one positive k selected from the pilot')
    if args.stage == 'baseline' and ks != [0]:
        raise ValueError('The baseline uses k=0')
    with lock(out/'.prepare.lock'):
        path = out/f'{args.stage}.json'
        if path.exists():
            raise ValueError(f'Already registered: {path}. Resume with run.')
        manifests = []
        for k in ks:
            item = circuit_manifest(out, k)
            check_manifest(out, read_json(item))
            manifests.append(dict(k=k, path=item.name, circuit_id=digest(item)))
        if args.stage == 'confirm':
            pilot = read_json(out/'report-pilot.json')
            registered_pilot = read_json(out/'pilot.json')
            if pilot['registration_sha256'] != digest(out/'pilot.json') or not any(
                r['circuit_id'] == manifests[0]['circuit_id'] for r in registered_pilot['circuits']
            ) or not any(r['k'] == ks[0] and r['complete'] for r in pilot['results']):
                raise ValueError('The frozen candidate must have a completed independent pilot')
        delta = DELTA if args.stage == 'confirm' else .05/len(ks) if args.stage == 'pilot' else None
        shard_size = args.shard_size or (2048 if args.stage in ('confirm', 'baseline') else 512)
        cfg = dict(schema=1, stage=args.stage, circuits=manifests, shots=shots, delta=delta,
                   target=TARGET, seed=secrets.token_hex(32), seed_derivation='SHA256 v1 with separate domains',
                   timestamp=datetime.now(timezone.utc).isoformat(), shard_size=shard_size,
                   ranges=shard_ranges(shots, shard_size), preparation_sha256=digest(out/'preparation.json'))
        write_json(path, cfg)
        print(f'Registered {args.stage}: {shots} random trajectories per circuit', flush=True)


def shard_path(out, stage, k, shard):
    return out/'results'/stage/f'k{k:02d}'/f'{shard:05d}.json'


def registered_files(out, stage):
    path = out/f'{stage}.json'
    cfg = read_json(path)
    sha = digest(path)
    if cfg['preparation_sha256'] != digest(out/'preparation.json'):
        raise ValueError('Registration refers to different preparation conditions')
    for row in cfg['circuits']:
        if digest(out/row['path']) != row['circuit_id']:
            raise ValueError('Frozen circuit manifest changed')
    return cfg, sha


def shard_identity(cfg, reg_sha, row, shard, sample_range):
    return dict(registration_sha256=reg_sha, stage=cfg['stage'], k=row['k'], circuit_id=row['circuit_id'],
                shard_id=shard, sample_range=sample_range)


def read_shard(path, identity):
    data = read_json(path)
    if any(data[key] != value for key, value in identity.items()):
        raise ValueError(f'Invalid or misplaced shard: {path}')
    lo, hi = identity['sample_range']
    if data['result']['n'] != hi-lo or not 0 <= data['result']['counts']['fail'] <= hi-lo:
        raise ValueError(f'Invalid shard sample count: {path}')
    return data


def measure_group(out, cfg, reg_sha, row, group, *, memory_saving, execution_environment):
    manifest = read_json(out/row['path'])
    preparation = read_json(out/'preparation.json')
    batches, identities, seeds = [], [], []
    for shard, sample_range in group:
        begin, end = sample_range
        identities.append(shard_identity(cfg, reg_sha, row, shard, sample_range))
        domain = (cfg['seed'], cfg['stage'], row['circuit_id'], shard)
        rng_seed = seed_for('scalar inputs v1', *domain)
        measurement_seed = seed_for('HMR measurements v1', *domain)
        rng = random.Random(rng_seed)
        inputs = [(None, rng.getrandbits(N), rng.getrandbits(N)) for _ in range(end-begin)]
        if shard == -1:
            inputs = forced_inputs(tuple(preparation['q']), preparation['test_key'])
        batches.append(Batch(inputs, begin, measurement_seed))
        input_bytes = b''.join(a.to_bytes(N//8)+b.to_bytes(N//8) for _, a, b in inputs)
        seeds.append(dict(input=rng_seed if shard >= 0 else None, measurement=measurement_seed,
                          input_sha256=hashlib.sha256(input_bytes).hexdigest()))
    results, elapsed = run_batches(out, manifest, batches, tuple(preparation['q']), memory_saving=memory_saving)
    for identity, result, seed in zip(identities, results, seeds):
        path = shard_path(out, cfg['stage'], row['k'], identity['shard_id'])
        write_json(path, identity | dict(result=result, seeds=seed, group_seconds=elapsed,
                   environment=execution_environment,
                   group=[i['shard_id'] for i in identities], worker_peak_bytes=memory_peak_bytes()))
    return len(group), elapsed


def ranges_for(cfg, preparation):
    forced_count = len(forced_inputs(tuple(preparation['q']), preparation['test_key']))
    return [(-1, [0, forced_count]), *enumerate(cfg['ranges'])]


def run(args):
    out = args.out
    with lock(out/f'.run-{args.stage}.lock'):
        cfg, sha = registered_files(out, args.stage)
        if args.k is not None and not set(args.k) <= {row['k'] for row in cfg['circuits']}:
            raise ValueError('Requested k is absent from this registration')
        preparation = read_json(out/'preparation.json')
        if source_hashes() != preparation['sources']:
            raise ValueError('Execution sources differ from registered sources')
        actual_env = environment(native=False)
        registered = preparation['dependencies']
        same_binary = actual_env['kickmix_sha256'] == registered['kickmix_sha256']
        expected_commit = registered['source_commits']['kickmix']
        same_source = expected_commit and actual_env['source_commits']['kickmix'] == expected_commit
        if actual_env['packages'] != registered['packages'] or not (same_binary or same_source):
            raise ValueError('Execution dependencies differ from registered dependencies')
        for row in cfg['circuits']:
            if args.k is not None and row['k'] not in args.k:
                continue
            manifest = read_json(out/row['path'])
            check_manifest(out, manifest)
            pending = []
            path = shard_path(out, args.stage, row['k'], 0)
            path.parent.mkdir(parents=True, exist_ok=True)
            for shard, sample_range in ranges_for(cfg, preparation):
                path = shard_path(out, args.stage, row['k'], shard)
                if path.exists():
                    read_shard(path, shard_identity(cfg, sha, row, shard, sample_range))
                else:
                    pending.append((shard, sample_range))
            if not pending:
                continue
            peak_file = max(stage[key]['bytes'] for stage in manifest['stages'] for key in ('core', 'lookup'))
            worker_base = 3*peak_file+256*(1<<20)
            # Simulator storage is bit-packed. Budget extra for diagnostics and
            # temporary arrays created during unpack and field comparisons.
            per_batch = max(1, cfg['shard_size']*(manifest['cost']['qubits']+manifest['cost']['classical_bits'])*2)
            workers, budget = resources(args, len(pending), worker_base+per_batch)
            memory_saving = args.low_memory or budget is None or budget//workers < worker_base+peak_file
            resident = worker_base if memory_saving else worker_base+peak_file
            capacity = max(1, (budget//workers-resident)//per_batch) if budget is not None else 1
            limit = min(args.shards_per_worker or len(pending), capacity)
            group_count = max(workers, (len(pending)+limit-1)//limit)
            groups = [pending[j*len(pending)//group_count:(j+1)*len(pending)//group_count]
                      for j in range(group_count)]
            group_size = max(map(len, groups))
            print(f'k={row["k"]}: {len(pending)} shards, {min(workers, len(groups))} workers, up to {group_size} shards per worker', flush=True)
            execute = partial(measure_group, out, cfg, sha, row, memory_saving=memory_saving,
                              execution_environment=actual_env)
            if workers == 1:
                for group in groups:
                    done, seconds = execute(group)
                    print(f'Saved {done} shards ({seconds:.1f} s)', flush=True)
            else:
                with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context('spawn')) as pool:
                    for item in as_completed([pool.submit(execute, group) for group in groups]):
                        done, seconds = item.result()
                        print(f'Saved {done} shards ({seconds:.1f} s)', flush=True)


def report(args):
    out = args.out
    cfg, sha = registered_files(out, args.stage)
    prep = read_json(out/'preparation.json')
    output = dict(stage=args.stage, registration_sha256=sha, experiment=prep['experiment'], q=prep['q'],
                  target=cfg['target'], delta=cfg['delta'], results=[])
    exact_path = circuit_manifest(out, 0)
    exact = read_json(exact_path) if exact_path.exists() else None
    for row in cfg['circuits']:
        n, forced, done = 0, None, []
        totals, overlaps, examples, timing = Counter(), Counter(), [], {}
        peak = 0
        stage_counts = [Counter() for _ in range(STAGES)]
        for shard, sample_range in ranges_for(cfg, prep):
            path = shard_path(out, args.stage, row['k'], shard)
            if not path.exists():
                continue
            data = read_shard(path, shard_identity(cfg, sha, row, shard, sample_range))
            result = data['result']
            timing[tuple(data['group'])] = data['group_seconds']
            peak = max(peak, data['worker_peak_bytes'])
            if shard == -1:
                forced = result
                continue
            done.append(shard)
            n += result['n']; totals.update(result['counts']); overlaps.update(result['overlapping'])
            totals['any_intermediate_fail'] += result['any_intermediate_fail']
            examples.extend(result['examples'][:max(0, 16-len(examples))])
            for dest, src in zip(stage_counts, result['stage_checks']):
                dest.update(src)
        complete = n == cfg['shots'] and forced is not None
        f = totals['fail']
        bound = failure_upper(f, n, cfg['delta']) if complete and cfg['delta'] else None
        # A forced failure is reported independently of the random-sample bound.
        passed = (bound <= TARGET and not forced['counts']['fail']) if args.stage == 'confirm' and bound is not None else None
        circuit = read_json(out/row['path'])
        cost = circuit['cost']
        if exact and exact['preparation_sha256'] == circuit['preparation_sha256']:
            reference = exact['cost']['totals']
            cost['reduction_vs_exact'] = {part: {key: 1-values[key]/reference[part][key]
                for key in ('ccx', 't_count') if reference[part][key]}
                for part, values in cost['totals'].items()}
        output['results'].append(dict(k=row['k'], circuit_id=row['circuit_id'], complete=complete, n=n, f=f,
            p_hat=f/n if n else None, p_upper=bound,
            statistical_pass=bound <= TARGET if args.stage == 'confirm' and bound is not None else None,
            passed=passed, forced=forced, counts=dict(totals),
            overlaps=dict(overlaps), stage_checks=stage_counts, examples=examples, shards=done,
            summed_worker_seconds=sum(timing.values()), peak_worker_bytes=peak, cost=cost))
        print(f'k={row["k"]} N={n}/{cfg["shots"]} f={f} upper={bound} pass={passed}', flush=True)
    write_json(out/f'report-{args.stage}.json', output)
    render_report(out/f'report-{args.stage}.md', output)


def render_report(path, output):
    lines = [f'# ECAdd32 {output["stage"]}', '',
             '固定公開点Q・初期点Oでの32段全体のkickmix軌道。',
             '最終スカラー・点座標・補助ビット・位相の不一致を失敗として数える。', '',
             '| k | ランダム失敗 / 軌道 | 片側上限 | 強制診断の失敗 | 本確認の判定 |',
             '|---:|---:|---:|---:|:---|']
    for row in output['results']:
        up, forced = row['p_upper'], row['forced']
        bound = f'{100*up:.8f}%' if up is not None else '—'
        edge = f'{forced["counts"]["fail"]} / {forced["n"]}' if forced is not None else '—'
        verdict = '合格' if row['passed'] else '認定できず' if row['passed'] is False else '—'
        lines.append(f'| {row["k"]} | {row["f"]} / {row["n"]} | {bound} | {edge} | {verdict} |')
    lines.extend(['', f'事前登録SHA256 `{output["registration_sha256"]}`。',
                  f'二項上限の片側確率 `{output["delta"]}`。', '',
                  '| k | 範囲 | 32段 CCX | 32段 T | 平均 CCX | 平均 T | 厳密版比 CCX / T 削減 |',
                  '|---:|:---|---:|---:|---:|---:|:---|'])
    for row in output['results']:
        cost = row['cost']
        for part, label in (('body', 'ECAdd本体'), ('lookup_unlookup', '点lookup・unlookup'), ('total', '全体')):
            total, avg = cost['totals'][part], cost['per_addition_mean'][part]
            reduction = cost.get('reduction_vs_exact', {}).get(part, {})
            ratio = ' / '.join(f'{100*reduction[key]:.3f}%' if key in reduction else '—'
                               for key in ('ccx', 't_count'))
            lines.append(f'| {row["k"]} | {label} | {total["ccx"]:,} | {total["t_count"]:,} | '
                         f'{avg["ccx"]:,.1f} | {avg["t_count"]:,.1f} | {ratio} |')
    path.write_text('\n'.join(lines)+'\n')


def positive(text):
    n = int(text)
    if n <= 0:
        raise argparse.ArgumentTypeError('Require a positive integer')
    return n


def positive_gib(text):
    import math
    n = float(text)
    if not math.isfinite(n) or n <= 0:
        raise argparse.ArgumentTypeError('Require positive GiB')
    return n


def k_value(text):
    k = int(text)
    if k < 0 or k >= N:
        raise argparse.ArgumentTypeError('Require 0 <= k < 256')
    return k


def cli():
    parser = argparse.ArgumentParser(description=__doc__)
    cmds = parser.add_subparsers(required=True)
    for command in (prepare, register, run, report):
        sub = cmds.add_parser(command.__name__)
        sub.add_argument('out', type=lambda p: Path(p).resolve())
        sub.set_defaults(command=command)
        if command != prepare:
            sub.add_argument('--stage', required=True, choices=('smoke', 'pilot', 'baseline', 'confirm'))
        if command != report:
            sub.add_argument('--k', type=k_value, action='append', help='repeat to select several circuits')
        if command in (prepare, run):
            sub.add_argument('--workers', type=positive, help='maximum workers; defaults to logical CPU count')
            sub.add_argument('--memory-gib', type=positive_gib, help='override the auto-detected memory budget')
        if command == prepare:
            sub.add_argument('--fixed-inverse', action='store_true')
            sub.add_argument('--circuit-seed', type=int, default=1)
            sub.add_argument('--q', nargs=2, type=lambda value: int(value, 0), metavar=('X', 'Y'))
        if command == register:
            sub.add_argument('--shots', type=positive)
            sub.add_argument('--shard-size', type=positive, help='512 for pilot/smoke, 2048 for baseline/confirm')
        if command == run:
            sub.add_argument('--shards-per-worker', type=positive, help='maximum live batches per worker')
            sub.add_argument('--low-memory', action='store_true', help='load a single gate fragment at a time')
    args = parser.parse_args()
    try:
        args.command(args)
    except (OSError, ValueError) as exc:
        parser.exit(1, f'{exc}\n')


if __name__ == '__main__':
    cli()
