"""Fixed circuits and whole-trajectory kickmix execution for ECAdd32."""
from __future__ import annotations

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache, partial
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import subprocess
import time

from common import HERE, digest
from common.curve import G, ORDER, P256, add, mul

N = 256
WINDOW = 16
STAGES = 32
MONTGOMERY = 2**N % P256
CORE_REGS = dict.fromkeys(('a', 'b', 'x', 'y', 'lam_r'), N)
CORE_WIRES = {name: list(range(i*N, (i+1)*N)) for i, name in enumerate(CORE_REGS)}
SCALARS = [list(range(5*N+i*N, 6*N+i*N)) for i in range(2)]
RESERVED = 7*N
TARGET = CORE_WIRES['a'] + CORE_WIRES['b'] + CORE_WIRES['lam_r']
ROW_BYTES = len(TARGET)//8
MONTGOMERY_INVERSE = pow(MONTGOMERY, -1, P256)
TEST_KEY_LABEL = 'ECC ECAdd32 fixed test key v1'
TEST_KEY = 1 + int.from_bytes(hashlib.sha256(TEST_KEY_LABEL.encode()).digest()) % (ORDER-1)
SOURCES = ('ecadd32.py', 'ecadd32_circuit.py', 'ecadd32_bloqs.py', 'semantic_ecadd.py',
           'common/curve.py', 'common/planner.py', 'native/semantic_native.cpp')
COST_FIELDS = ('instructions', 't_count', 'ccx', 'ccx_and', 'ccx_general', 'wide_predicate_sites',
               'replaced_sites', 'unique_hashes', 'hmr', 'reset', 'conditional_phase')


def write_json(path, data):
    tmp = path.with_name(f'.{path.name}.{os.getpid()}.tmp')
    try:
        with tmp.open('w') as f:
            json.dump(data, f, indent=2, sort_keys=True)
            f.write('\n')
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)


def read_json(path):
    return json.loads(path.read_text())


def seed_for(*parts):
    material = json.dumps(parts, separators=(',', ':')).encode()
    return int.from_bytes(hashlib.sha256(material).digest()[:8])


def curve_point(point):
    x, y = point
    if not (0 <= x < P256 and 0 <= y < P256 and (y*y - x*x*x - 7) % P256 == 0):
        raise ValueError('Q must be a finite secp256k1 point')
    return x, y


def window_bases(q):
    for base in (G, q):
        for _ in range(N//WINDOW):
            yield base
            base = mul(2**WINDOW, base)


def write_table(path, base, width=WINDOW):
    """Only classical gate constants are written here; the simulator reads them as gates."""
    if path.exists():
        return
    point = None
    table = bytearray()
    for _ in range(2**width):
        if point is None:
            x, y, tangent = 0, 0, 1
        else:
            x, y = point
            tangent = 3*x*x*pow(2*y, -1, P256) % P256
        for value in (x, y, tangent):
            table.extend((value*MONTGOMERY % P256).to_bytes(N//8))
        point = add(point, base)
    tmp = path.with_suffix('.tmp')
    tmp.write_bytes(table)
    tmp.replace(path)


def artifact(out, path, **fields):
    return dict(path=str(path.relative_to(out)), sha256=digest(path), bytes=path.stat().st_size, **fields)


def build_lookup(stage, base, out):
    import _semantic_native as native

    # Absolute qubit numbers are identical in all files. A stage addresses one
    # of the 32 disjoint little-endian slices of the two scalar registers.
    address = list(range(5*N+WINDOW*stage, 5*N+WINDOW*(stage+1)))
    table = out / 'circuits' / f'table-{stage:02d}.bin'
    lookup = table.with_name(f'lookup-{stage:02d}.kmb')
    write_table(table, base)
    tmp = lookup.with_suffix('.tmp')
    cost = native.expand_lookup(table.read_bytes(), address, TARGET, RESERVED, str(tmp))
    tmp.replace(lookup)
    print(f'Lookup {stage+1:2}/{STAGES} ready', flush=True)
    return dict(index=stage, base=base, address=address, table=artifact(out, table),
                lookup=artifact(out, lookup, cost=cost))


def build_one_core(out, planner, root, k, seed, stage):
    import _semantic_native as native

    suffix = 'exact' if k == 0 else f'k{k:02d}-{stage:02d}'
    path = out / 'circuits' / f'core-{suffix}.kmb'
    tmp = path.with_suffix('.tmp')
    cost = native.expand(planner.programs, root, k, seed, 256, str(tmp), CORE_REGS, CORE_REGS, True)
    if cost['inputs'] != CORE_WIRES or cost['outputs'] != CORE_WIRES:
        raise ValueError('The input and output coordinate wires must match in every stage')
    tmp.replace(path)
    record = artifact(out, path, seed=seed, cost=cost)
    print(f'ECAdd {suffix} ready', flush=True)
    return record


def build_cores(out, k, circuit_seed, fixed_inverse, workers):
    from ecadd32_bloqs import TrajectoryPlanner
    from qualtran.bloqs.cryptography.ecc import ECAdd

    planner = TrajectoryPlanner(fixed_inverse=fixed_inverse)
    root = planner.compile(ECAdd(N, P256, 4))
    build = partial(build_one_core, out, planner, root, k)
    if not k:
        return [build(0, 0)] * STAGES
    seeds = [seed_for('ECAdd32 hash seeds v1', circuit_seed, k, i) for i in range(STAGES)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(build, seeds, range(STAGES)))


def environment(*, native=True):
    import kickmix

    try:
        cxx = subprocess.check_output(['c++', '--version'], text=True, stderr=subprocess.DEVNULL).splitlines()[0]
    except (OSError, subprocess.SubprocessError):
        cxx = None
    packages = {p: importlib.metadata.distribution(p) for p in ('kickmix', 'qualtran', 'numpy')}
    info = dict(python=platform.python_version(), platform=platform.platform(), cpu=platform.processor(),
                logical_cpus=os.cpu_count(), compiler=cxx,
                packages={name: dist.version for name, dist in packages.items()},
                source_commits={name: json.loads(dist.read_text('direct_url.json') or '{}')
                    .get('vcs_info', {}).get('commit_id') for name, dist in packages.items()},
                kickmix_sha256=digest(Path(kickmix.__file__)))
    if native:
        import _semantic_native
        info['native_sha256'] = digest(Path(_semantic_native.__file__))
    return info


def source_hashes():
    return {name: digest(HERE/name) for name in SOURCES}


def forced_inputs(q, d):
    values = {'both_infinity': (0, 0), 'right_infinity': (1, 0), 'left_infinity': (0, 1),
              'max_windows': (2**N-1, 2**N-1), 'window_boundary': (65535, 65536),
              'G_order': (ORDER, 0)}
    if d is not None and mul(d) == q:
        values.update(doubling=(d, 1), inverse=(ORDER-d, 1),
                      tangent_cleanup=((ORDER-2*d) % ORDER, 1))
    return [(name, *pair) for name, pair in values.items()]



def cost_summary(stages):
    per_stage = []
    for stage in stages:
        body = {key: stage['core']['cost'][key] for key in COST_FIELDS}
        lookup = {key: 2*stage['lookup']['cost'][key] for key in COST_FIELDS}
        per_stage.append({'body': body, 'lookup_unlookup': lookup,
                          'total': {key: body[key]+lookup[key] for key in COST_FIELDS}})
    totals = {part: {key: sum(stage[part][key] for stage in per_stage) for key in COST_FIELDS}
              for part in per_stage[0]}
    means = {part: {key: value/STAGES for key, value in fields.items()} for part, fields in totals.items()}
    return dict(per_stage=per_stage, totals=totals, per_addition_mean=means,
                qubits=max(fragment['cost']['qubits'] for stage in stages
                           for fragment in (stage['lookup'], stage['core'])),
                classical_bits=max(fragment['cost']['classical_bits'] for stage in stages
                                  for fragment in (stage['lookup'], stage['core'])),
                t_model={'clean_target_and': 4, 'general_ccx': 7, 'measurement_and_erase': 0},
                counts='static schedule; lookup and XOR unlookup both counted')


def bit_matrix(values, size, order='big'):
    import numpy as np

    packed = b''.join(value.to_bytes(size//8, order) for value in values)
    return np.unpackbits(np.frombuffer(packed, dtype=np.uint8).reshape(-1, size//8), axis=1,
                         bitorder=order).T


def memory_peak_bytes():
    import resource
    import sys

    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss if sys.platform == 'darwin' else rss*1024


@lru_cache(maxsize=2)
def reference_tables(q):
    """Classical 8-bit tables independently generated from G and Q."""
    tables = []
    for base in (G, q):
        for _ in range(N//8):
            points = [None]
            for _ in range(255):
                points.append(add(points[-1], base))
            tables.append(points)
            base = add(points[-1], base)
    return tables


def final_point(a, b, tables):
    point = None
    for k, scalar in enumerate((a, b)):
        for i in range(N//8):
            point = add(point, tables[k*(N//8)+i][(scalar >> (8*i)) & 255])
    return point


class Batch:
    def __init__(self, inputs, sample_start, measurement_seed):
        import kickmix as km
        import numpy as np

        self.inputs = inputs
        self.sample_start = sample_start
        self.seed = measurement_seed
        self.sim = km.Simulator(batch_size=len(inputs), seed=measurement_seed)
        self.scalar_bits = [bit_matrix([row[j+1] for row in inputs], N, 'little') for j in range(2)]
        for wires, bits in zip(SCALARS, self.scalar_bits):
            self.sim.write_across_shots([km.q(w) for w in wires], np.asarray(bits, dtype=np.bool_))
        self.expected_points = [None]*len(inputs)
        self.first_bad_stage = np.full(len(inputs), -1, dtype=int)
        self.counts = Counter()
        self.stage_check_counts = []

    def check(self, stage, table, scratch, q):
        import kickmix as km
        import numpy as np

        index = stage['index']
        side, window = divmod(index, N//WINDOW)
        for j, (previous, row) in enumerate(zip(self.expected_points, self.inputs)):
            offset = ((row[side+1] >> (window*WINDOW)) & (2**WINDOW-1))*ROW_BYTES
            x, y = (int.from_bytes(table[offset+i:offset+i+32]) for i in (0, 32))
            point = (x*MONTGOMERY_INVERSE % P256, y*MONTGOMERY_INVERSE % P256) if x or y else None
            self.expected_points[j] = add(previous, point)
        if index == STAGES-1:
            tables = reference_tables(q)
            independent = [final_point(a, b, tables) for _, a, b in self.inputs]
            if self.expected_points != independent:
                raise ValueError('The stage tables disagree with the independent [a]G+[b]Q reference')
        expected = [tuple(value*MONTGOMERY % P256 for value in (point or (0, 0)))
                    for point in self.expected_points]
        point_bad = np.zeros(len(self.inputs), dtype=bool)
        for key, values in zip(('x', 'y'), zip(*expected)):
            actual = self.sim.read_across_shots([km.q(w) for w in CORE_WIRES[key]])
            point_bad |= (actual != bit_matrix(values, N)).any(axis=0)
        scalar_bad = np.zeros_like(point_bad)
        for wires, bits in zip(SCALARS, self.scalar_bits):
            scalar_bad |= (self.sim.read_across_shots([km.q(w) for w in wires]) != bits).any(axis=0)
        scratch_bad = self.sim.read_across_shots(scratch).any(axis=0)
        phase_bad = np.asarray(self.sim.read_phase_flipped_across_shots())
        failures = scalar_bad | point_bad | scratch_bad | phase_bad
        self.first_bad_stage[(self.first_bad_stage < 0) & failures] = index
        masks = dict(point_fail=point_bad, scalar_fail=scalar_bad, scratch_fail=scratch_bad,
                     phase_fail=phase_bad, fail=failures)
        self.stage_check_counts.append({key: int(mask.sum()) for key, mask in masks.items()})
        return masks

    def result(self, masks):
        import kickmix as km
        import numpy as np

        overlapping = Counter()
        examples = []
        for j in np.flatnonzero(masks['fail']):
            tags = [key for key, mask in masks.items() if key != 'fail' and mask[j]]
            overlapping['+'.join(tags)] += 1
            if len(examples) < 8:
                label, a, b = self.inputs[j]
                point = [int(self.sim.read_within_shot([km.q(w) for w in CORE_WIRES[key][::-1]],
                                                      int(j), out=int)) for key in ('x', 'y')]
                examples.append(dict(sample_id=self.sample_start+int(j), label=label, a=a, b=b,
                                     first_bad_stage=int(self.first_bad_stage[j]), failures=tags,
                                     actual_point_montgomery=point, expected_point=self.expected_points[j]))
        return dict(n=len(self.inputs), counts={key: int(mask.sum()) for key, mask in masks.items()},
                    overlapping=dict(overlapping), examples=examples,
                    stage_checks=self.stage_check_counts,
                    diagnostics={row[0]: dict(first_bad_stage=int(self.first_bad_stage[j]),
                        final_fail=bool(masks['fail'][j])) for j, row in enumerate(self.inputs) if row[0]},
                    any_intermediate_fail=int(((self.first_bad_stage>=0) & (self.first_bad_stage<STAGES-1)).sum()))


def run_batches(out, manifest, batches, q, *, memory_saving=False):
    """Keep each Simulator across fragments. Load each fragment once per group."""
    import kickmix as km

    def load(component):
        return km.Circuit.from_file(str(out/component['path']))

    def execute(fragment):
        for batch in batches:
            batch.sim.do(fragment)

    # The largest fragment can appear late; initialize its highest wire once.
    qubits = manifest['cost']['qubits']
    for batch in batches:
        batch.sim.write_across_shots(km.q(qubits-1), 0)
    keep = set(CORE_WIRES['x'] + CORE_WIRES['y'] + SCALARS[0] + SCALARS[1])
    scratch = [km.q(w) for w in range(qubits) if w not in keep]
    start = time.monotonic()
    stages = manifest['stages']
    shared_core = (load(stages[0]['core']) if not memory_saving and
                   len({stage['core']['sha256'] for stage in stages}) == 1 else None)
    for stage in stages:
        if memory_saving:
            execute(load(stage['lookup']))
            execute(load(stage['core']))
            execute(load(stage['lookup']))
        else:
            lookup = load(stage['lookup'])
            execute(lookup)
            execute(shared_core if shared_core is not None else load(stage['core']))
            execute(lookup)
            del lookup
        # Read-only checks. Approximate errors can propagate across all 32 stages.
        table = (out/stage['table']['path']).read_bytes()
        results = [batch.check(stage, table, scratch, q) for batch in batches]
    elapsed = time.monotonic()-start
    return [batch.result(masks) for batch, masks in zip(batches, results)], elapsed
