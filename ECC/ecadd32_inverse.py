#!/usr/bin/env python3
"""Independent exact Kaliski experiment with and without the per-iteration test."""
import argparse
from datetime import datetime, timezone
from pathlib import Path
import random
import time

from ecadd32_circuit import COST_FIELDS, N, P256, artifact, environment, write_json
from ecadd32_bloqs import FixedKaliski
from semantic_ecadd import SemanticPlanner


def check_inverse(out, shots, seed):
    import _semantic_native as native
    import kickmix as km
    from qualtran import BloqBuilder, QMontgomeryUInt, Register, Signature
    from qualtran.bloqs.arithmetic import Xor
    from qualtran.bloqs.mod_arithmetic.mod_division import KaliskiModInverse

    out.mkdir(parents=True, exist_ok=True)
    with (out/'configuration.json').open('x') as entry:
        import json
        json.dump(dict(experiment='exact-fixed-iteration-kaliski', mod=P256, bits=N, random_shots=shots,
                       seed=seed, timestamp=datetime.now(timezone.utc).isoformat(), environment=environment()), entry)
    rng = random.Random(seed)
    inputs = [0, 1, 2, P256-1, P256-2, *[rng.randrange(P256) for _ in range(shots)]]
    dtype = QMontgomeryUInt(N, P256)
    plans = {'reference': KaliskiModInverse(N, P256), 'fixed_iterations': FixedKaliski(N, P256)}
    results = {}
    for label, inverse in plans.items():
        bb, regs = BloqBuilder.from_signature(Signature([Register('x', dtype), Register('copy', dtype)]))
        value, junk = bb.add(inverse, x=regs['x'])
        value, copy = bb.add(Xor(dtype), x=value, y=regs['copy'])
        x = bb.add(inverse.adjoint(), x=value, junk=junk)
        roundtrip = bb.finalize(x=x, copy=copy)
        planner = SemanticPlanner()
        records = {}
        for purpose, bloq in (('compute', inverse), ('roundtrip', roundtrip)):
            root = planner.compile(bloq)
            path = out/f'{label}-{purpose}.kmb'
            sizes = lambda regs: {r.name: int(r.total_bits()) for r in regs}
            meta = native.expand(planner.programs, root, 0, 0, N, str(path),
                                 sizes(bloq.signature.lefts()), sizes(bloq.signature.rights()))
            c = km.Circuit.from_file(str(path))
            sim = km.Simulator(batch_size=len(inputs), seed=seed)
            ins = [km.q(w) for w in meta['inputs']['x'][::-1]]
            for j, x in enumerate(inputs):
                sim.write_within_shot(ins, j, x)
            start = time.monotonic()
            sim.do(c)
            elapsed = time.monotonic()-start
            keep = {w for wires in meta['outputs'].values() for w in wires}
            scratch = [km.q(w) for w in range(c.num_qubits) if w not in keep]
            dirty = sim.read_across_shots(scratch).any(axis=0) if scratch else [False]*len(inputs)
            phase = sim.read_phase_flipped_across_shots()
            failures = []
            for j, x in enumerate(inputs):
                want = pow(x, -1, P256)*pow(2, 2*N, P256)%P256 if x else 0
                expected = dict(x=want) if purpose == 'compute' else dict(x=x, copy=want)
                actual = {key: int(sim.read_within_shot([km.q(w) for w in meta['outputs'][key][::-1]],
                                                     j, out=int)) for key in expected}
                if actual != expected or phase[j] or dirty[j]:
                    failures.append(dict(sample=j, input=x, actual=actual, expected=expected,
                                         phase_fail=bool(phase[j]), scratch_fail=bool(dirty[j])))
            records[purpose] = artifact(out, path, n=len(inputs), failures=failures, seconds=elapsed,
                cost={key: meta[key] for key in (*COST_FIELDS, 'qubits', 'classical_bits')})
            del c, sim
        results[label] = records
    write_json(out/'result.json', dict(results=results, passed=all(not row['failures']
               for experiment in results.values() for row in experiment.values())))
    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out', type=Path)
    parser.add_argument('--shots', type=int, default=128)
    parser.add_argument('--seed', type=int, default=1)
    args = parser.parse_args()
    if args.shots < 0 or not 0 <= args.seed < 2**64:
        parser.error('Require a nonnegative shot count and a uint64 seed')
    records = check_inverse(args.out.resolve(), args.shots, args.seed)
    for label, phases in records.items():
        for purpose, row in phases.items():
            print(f'{label} {purpose}: {len(row["failures"])}/{row["n"]} failures, '
                  f'{row["cost"]["ccx"]} CCX, {row["cost"]["t_count"]} T, {row["cost"]["qubits"]} qubits')
    raise SystemExit(any(row['failures'] for phases in records.values() for row in phases.values()))
