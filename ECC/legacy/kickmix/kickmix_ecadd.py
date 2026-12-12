#!/usr/bin/env python3
"""Compile actual Qualtran ECAdd decompositions to kickmix, with GKZ random hashes.

Run from ECC with ../.venv/bin/python -m legacy.kickmix.kickmix_ecadd.
This is the previous experiment; the current entry point is semantic_ecadd.py.
"""
from __future__ import annotations

import argparse
from collections import Counter
import importlib.metadata
import json
from pathlib import Path
import random
import time

from common import digest
from common.curve import P256, ORDER, G, add, mul
from common.planner import Planner

HERE = Path(__file__).resolve().parent

import numpy as np
from qualtran.bloqs.cryptography.ecc import ECPoint, ECWindowAddR


def make_cases(mod, base, aw, shots, seed):
    rng = random.Random(seed)
    if mod == P256:
        points = [mul(rng.randrange(1, ORDER)) for _ in range(shots)]
    else:
        all_points = [None] + [(x,y) for x in range(mod) for y in range(mod) if (y*y-x**3-3) % mod == 0]
        points = [all_points[j % len(all_points)] for j in range(shots)]
    selections = [rng.randrange(2**aw) for _ in range(shots)]
    # Include identity lookup, doubling, inverse, and infinity as separate explicit cases.
    cases = [dict(label="random", point=p, selection=s) for p,s in zip(points,selections)]
    cases[:4] = [dict(label="selection_zero",point=base,selection=0),
                 dict(label="doubling",point=base,selection=1),
                 dict(label="inverse",point=(base[0], -base[1] % mod),selection=1),
                 dict(label="input_infinity",point=None,selection=1)]
    return cases


def correct_montgomery_reduction(planner,n,mod):
    """Opt-in correction confined to the two multiplication compute/uncompute plans."""
    from qualtran import QUInt
    from qualtran.bloqs.arithmetic import AddK
    before=len(planner.programs)
    sub=AddK(QUInt(n),-mod).controlled()
    forward=planner.compile(sub);inverse=planner.compile(sub.adjoint())
    edits=0
    for p in planner.programs[:before]:
        if p["name"]!="DirtyOutOfPlaceMontgomeryModMul":continue
        for call in p["ops"]:
            name=planner.programs[call[0]]["name"]
            if name==f"C(AddK(k={mod}))":
                call[0]=forward;edits+=1
            elif name==f"C(Adj(AddK(k={mod})))":
                call[0]=inverse;edits+=1
    if edits!=2:raise RuntimeError(f"Expected 2 Montgomery reduction plan edits, got {edits}")
    return edits


def run_sim(circuit_path, manifest, cases, n, mod, base, seed):
    import kickmix as km
    circuit = km.Circuit.from_file(str(circuit_path))
    sim = km.Simulator(batch_size=len(cases), seed=seed)
    regs = {k: [km.q(q) for q in v[::-1]] for k,v in manifest["inputs"].items()}
    outputs = {k:[km.q(q) for q in v[::-1]] for k,v in manifest["outputs"].items()}
    r = 2**n % mod
    for j,case in enumerate(cases):
        x,y = case["point"] or (0,0)
        for key,val in dict(ctrl=case["selection"],x=x*r % mod,y=y*r % mod).items():
            sim.write_within_shot(regs[key], j, val)
    start=time.monotonic(); sim.do(circuit); elapsed=time.monotonic()-start
    phases=sim.read_phase_flipped_across_shots()
    failures=[]; counts=Counter(); bit_results=[]; groups={}
    external={q for qs in manifest["outputs"].values() for q in qs}
    scratch=[km.q(q) for q in range(circuit.num_qubits) if q not in external]
    scratch_bad=np.any(sim.read_across_shots(scratch),axis=0) if scratch else np.zeros(len(cases),dtype=bool)
    for j,case in enumerate(cases):
        expected = add(case["point"],mul(case["selection"],base,mod),mod) or (0,0)
        expected_raw=dict(ctrl=case["selection"],x=expected[0]*r % mod,y=expected[1]*r % mod)
        actual={key:int(sim.read_within_shot(qs,j,out=int)) for key,qs in outputs.items()}
        bit_ok=actual==expected_raw
        phase_ok=not bool(phases[j])
        clean=not bool(scratch_bad[j])
        passed=bit_ok and phase_ok and clean
        counts["pass" if passed else "fail"]+=1
        counts["bit_fail"]+=not bit_ok
        counts["phase_fail"]+=not phase_ok
        counts["scratch_fail"]+=not clean
        group=case["label"]
        if group=="random": group="random_selection_zero" if case["selection"]==0 else "random_nonzero"
        gc=groups.setdefault(group,Counter())
        gc["shots"]+=1;gc["pass"]+=passed;gc["bit_fail"]+=not bit_ok;gc["phase_fail"]+=not phase_ok
        bit_results.append(actual)
        if not bit_ok or not phase_ok:
            if len(failures)<8:
                failures.append(dict(index=j, **case, expected_raw=expected_raw, actual_raw=actual, phase_flipped=not phase_ok))
    stats=circuit.operation_statistics()
    return dict(shots=len(cases),counts=dict(counts),groups={k:dict(v) for k,v in groups.items()},examples=failures,simulation_seconds=elapsed,
                instructions=len(circuit),qubits=circuit.num_qubits,bits=circuit.num_bits,
                toffoli_like=stats.num_toffoli_like, operations={str(k):v for k,v in stats.items()},
                bit_results=bit_results)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--small",action="store_true")
    parser.add_argument("--n",type=int)
    parser.add_argument("--add-window",type=int,default=4)
    parser.add_argument("--mul-window",type=int,default=4)
    parser.add_argument("--shots",type=int,default=256)
    parser.add_argument("--k",type=int,nargs="+",default=[8,24,40])
    parser.add_argument("--seeds",type=int,nargs="+",default=[1,2,3])
    parser.add_argument("--min-controls",type=int,default=2,help="2 means ALL original nonlinear gates, including binary AND/OR")
    parser.add_argument("--plan-only",action="store_true")
    parser.add_argument("--reuse-plan",action="store_true",help="Load an existing plan in output-dir")
    parser.add_argument("--plan-path",help="Load a previously saved hierarchical plan")
    parser.add_argument("--correct-montgomery-reduction",action="store_true",
                        help="Explicit comparison variant: replace +p with -p in multiplication reduction")
    parser.add_argument("--output-dir",default="kickmix_results")
    args=parser.parse_args()
    if args.shots<4:parser.error("At least 4 shots are needed for the explicit edge cases")
    if any(k<1 for k in args.k):parser.error("Approximation k must be positive; exact baseline is automatic")
    out=HERE/args.output_dir; out.mkdir(exist_ok=True,parents=True)
    mod,base=(7,(1,2)) if args.small else (P256,G)
    n=args.n or (4 if args.small else 260)
    if not (2*mod-1 < 2**n and n % args.mul_window==0):
        parser.error("Qualtran needs 2*p-1 < 2**n and n divisible by mul-window")
    bloq=ECWindowAddR(n=n,R=ECPoint(*base,mod=mod,curve_a=0),add_window_size=args.add_window,mul_window_size=args.mul_window)
    start=time.monotonic(); planner=Planner()
    if args.reuse_plan or args.plan_path:
        saved=json.loads((Path(args.plan_path) if args.plan_path else out/"plan.json").read_text())
        planner.programs=saved["programs"];root=saved["root"]
    else:
        root=planner.compile(bloq)
    if args.correct_montgomery_reduction:
        correct_montgomery_reduction(planner,n,mod)
    print(f"Planned {len(planner.programs)} distinct Bloqs in {time.monotonic()-start:.2f}s",flush=True)
    data=dict(programs=planner.programs,root=root)
    (out/"plan.json").write_text(json.dumps(data))
    if args.plan_only: return
    from legacy.kickmix import _kickmix_native as native
    inputs={r.name:int(r.total_bits()) for r in bloq.signature.lefts()}
    outputs={r.name:int(r.total_bits()) for r in bloq.signature.rights()}
    cases=make_cases(mod,base,args.add_window,args.shots,49152)
    summary=dict(parameters=vars(args)|dict(n=n,mod=mod,base=base),
                 versions={p:importlib.metadata.version(p) for p in ("qualtran","kickmix")},
                 sources=["https://arxiv.org/pdf/2510.07223","https://arxiv.org/pdf/2610.23832"],
                 plan_seconds=time.monotonic()-start,distinct_bloqs=len(planner.programs),runs=[])
    baseline=None
    for k,seed in [(0,0)]+[(k,s) for k in args.k for s in args.seeds]:
        stem=f"exact" if k==0 else f"k{k}_seed{seed}"
        path=out/(stem+".kmb")
        start=time.monotonic()
        manifest=native.expand(planner.programs,root,k,seed,args.min_controls,str(path),inputs,outputs)
        print(stem,"built",manifest["instructions"],"instructions",flush=True)
        result=run_sim(path,manifest,cases,n,mod,base,seed+2**32)
        actual=result.pop("bit_results")
        if baseline is None: baseline=actual
        result["bit_differences_from_exact"]=sum(a!=b for a,b in zip(actual,baseline))
        result.update(k=k,seed=seed,compile_and_sim_seconds=time.monotonic()-start,
                      circuit_sha256=digest(path),manifest=manifest)
        result["ensemble_diamond_bound_to_exact_lowering"]=min(1,4*manifest["replaced_sites"]*2.0**(-k)) if k else 0
        summary["runs"].append(result)
        (out/(stem+".json")).write_text(json.dumps(result,indent=2)+"\n")
        (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
        print(stem,result["counts"],"T=",manifest["t_count"],flush=True)


if __name__=="__main__": main()
