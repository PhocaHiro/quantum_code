#!/usr/bin/env python3
"""Compile actual Qualtran ECAdd decompositions to kickmix, with GKZ random hashes.

Run with ../.venv/bin/python. Local kickmix installation lives in .deps.
The native expander is built by build_kickmix_native.py.
"""
from __future__ import annotations

import os
os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/ecc-mpl")
import argparse
from collections import Counter
import hashlib
import importlib.metadata
import json
from pathlib import Path
import random
import sys
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / ".deps"))

import numpy as np
from qualtran import LeftDangle, Side
from qualtran.bloqs.cryptography.ecc import ECAdd, ECPoint, ECWindowAddR


class Planner:
    """Cache each distinct Bloq once; never call arithmetic classical shortcuts."""

    def __init__(self):
        self.programs = []
        self.cache = {}
        self.names = Counter()

    def compile(self, bloq):
        if bloq in self.cache:
            return self.cache[bloq]
        index = len(self.programs)
        self.cache[bloq] = index
        self.programs.append(None)
        self.names[type(bloq).__name__] += 1
        lefts, rights = list(bloq.signature.lefts()), list(bloq.signature.rights())
        nin = sum(int(r.total_bits()) for r in lefts)
        nout = sum(int(r.total_bits()) for r in rights)
        p = dict(name=str(bloq), nin=nin, nout=nout, kind="", data=[], ops=[], outputs=[], slots=nin)
        name = type(bloq).__name__
        if name in ("Split", "Join", "Cast", "Partition", "Split2", "Join2", "Identity"):
            p["kind"] = "identity"
        elif name in ("Allocate", "ZeroState", "OneState", "IntState"):
            if getattr(bloq, "dirty", False):
                raise NotImplementedError("Dirty allocation needs an explicit borrowed input")
            p["kind"] = "alloc"
            value = int(getattr(bloq, "val", 1 if name == "OneState" else 0))
            p["data"] = [int(x) for x in f"{value:0{nout}b}"]
        elif name in ("Free", "ZeroEffect", "OneEffect", "IntEffect"):
            if getattr(bloq, "dirty", False):
                raise NotImplementedError("Dirty Free requires explicit borrowed-wire validation")
            p["kind"] = "free"
            value = int(getattr(bloq, "val", 1 if name == "OneEffect" else 0))
            p["data"] = [int(x) for x in f"{value:0{nin}b}"]
        elif name in ("XGate", "CNOT", "Toffoli", "ZGate", "CZ", "Swap", "TwoBitSwap", "TwoBitCSwap", "CSwap", "MultiTargetCNOT"):
            p["kind"] = {"XGate":"x", "CNOT":"cx", "Toffoli":"mcx", "ZGate":"z", "CZ":"cz", "Swap":"swap", "TwoBitSwap":"swap", "TwoBitCSwap":"cswap", "CSwap":"cswap", "MultiTargetCNOT":"fanout"}[name]
            if name == "Toffoli":
                p["data"] = [1, 1]
        elif name == "And":
            p["kind"] = "and_del" if bloq.uncompute else "and_init"
            p["data"] = [int(bloq.cv1), int(bloq.cv2)]
        elif name == "MultiControlX":
            p["kind"] = "mcx"
            p["data"] = list(map(int, bloq.concrete_cvs))
        elif name in ("Equals", "EqualsAConstant"):
            p["kind"] = "equals" if name == "Equals" else "equals_const"
            if name == "EqualsAConstant":
                p["data"] = list(map(int, bloq.dtype.to_bits(bloq.val)))
        elif name == "QROAMCleanAdjoint":
            # Upstream only supplies a cost model here, not an executable circuit.
            # Supply explicit X measurements + a phase lookup; never erase data silently.
            p["kind"] = "qrom_del"
            nsel = sum(int(r.total_bits()) for r in bloq.selection_registers)
            nctrl = sum(int(r.total_bits()) for r in bloq.control_registers)
            if len(bloq.selection_registers) != 1 or nctrl:
                raise NotImplementedError("Only uncontrolled one-dimensional QROAM is used here")
            rows = []
            for row in range(bloq.data_shape[0]):
                bits = []
                for data, reg in zip(bloq.data, bloq.target_registers):
                    for val in np.asarray(data[row]).flat:
                        bits.extend(map(int, reg.dtype.to_bits(int(val))))
                rows.append(bits)
            p["data"] = [nsel, len(rows), *[v for row in rows for v in row]]
        else:
            p["kind"] = "composite"
            try:
                cb = self.decomposition(bloq)
            except Exception as exc:
                raise RuntimeError(f"Cannot compile {type(bloq).__name__}: {bloq!r}") from exc
            assigned = {}
            slot = 0
            for reg in lefts:
                for idx in reg.all_idxs():
                    from qualtran import Soquet
                    assigned[Soquet(LeftDangle, reg, idx)] = list(range(slot, slot + int(reg.bitsize)))
                    slot += int(reg.bitsize)
            for bi, incoming, _ in cb.iter_bloqnections():
                sources = {c.right: assigned[c.left] for c in incoming}
                args = []
                for reg in bi.bloq.signature.lefts():
                    for idx in reg.all_idxs():
                        from qualtran import Soquet
                        args.extend(sources[Soquet(bi, reg, idx)])
                child = self.compile(bi.bloq)
                outs = []
                for reg in bi.bloq.signature.rights():
                    for idx in reg.all_idxs():
                        from qualtran import Soquet
                        assigned[Soquet(bi, reg, idx)] = list(range(slot, slot + int(reg.bitsize)))
                        outs.extend(assigned[Soquet(bi, reg, idx)])
                        slot += int(reg.bitsize)
                p["ops"].append([child, args, outs])
            from qualtran import RightDangle, Soquet
            from qualtran._infra.composite_bloq import _binst_to_cxns
            if nout:
                incoming, _ = _binst_to_cxns(RightDangle, binst_graph=cb._binst_graph)
                final = {c.right: assigned[c.left] for c in incoming}
                p["outputs"] = [s for reg in rights for idx in reg.all_idxs() for s in final[Soquet(RightDangle, reg, idx)]]
            p["slots"] = slot
        self.programs[index] = p
        return index

    @staticmethod
    def decomposition(bloq):
        # Upstream QROAM batching uses numpy int64, which overflows on 256-bit
        # constants. With block size 1 it is exactly the ordinary QROM, with
        # freshly allocated targets. Avoid that batching conversion only.
        name=type(bloq).__name__
        if name=="CompositeBloq":
            return bloq
        if name=="Adjoint":
            return Planner.decomposition(bloq.subbloq).adjoint()
        if name=="SingleWindowModMul" and int(bloq.mod)>=2**63:
            # Use the original circuit-building method with its integer table
            # evaluated in Python arbitrary precision instead of numpy int64.
            from qualtran import BloqBuilder
            from qualtran.bloqs.data_loading.qroam_clean import QROAMClean
            w=int(bloq.window_size); size=2**w
            inv=pow(int(bloq.mod),2**(w-1)-1,size)
            table=np.array([((-j*inv)%size)*int(bloq.mod) for j in range(size)],dtype=object)
            qrom=QROAMClean([table],selection_bitsizes=(w,),target_bitsizes=(w+int(bloq.bitsize),))
            class View:
                def __getattr__(self,key):
                    return qrom if key=="qrom" else getattr(bloq,key)
            bb,soqs=BloqBuilder.from_signature(bloq.signature)
            return bb.finalize(**type(bloq).build_composite_bloq(View(),bb,**soqs))
        if name=="QROAMClean" and all(int(s)==1 for s in bloq.block_sizes):
            from qualtran import BloqBuilder
            from qualtran.bloqs.data_loading.qrom import QROM
            bb,soqs=BloqBuilder.from_signature(bloq.signature)
            for reg in bloq.target_registers:
                soqs[reg.name]=bb.allocate(dtype=reg.dtype)
            qrom=QROM(data_or_shape=bloq.data,target_bitsizes=bloq.target_bitsizes,
                      selection_bitsizes=bloq.selection_bitsizes,
                      target_shapes=bloq.target_shapes,num_controls=bloq.num_controls)
            return bb.finalize(**bb.add_d(qrom,**soqs))
        if name=="QROAMCleanAdjointWrapper" and all(int(s)==1 for s in bloq.qroam_clean.block_sizes):
            from qualtran import BloqBuilder
            from qualtran.bloqs.data_loading.qroam_clean import QROAMCleanAdjoint
            q=bloq.qroam_clean
            adj=QROAMCleanAdjoint(data_or_shape=q.data,target_bitsizes=q.target_bitsizes,
                                selection_bitsizes=q.selection_bitsizes,
                                target_shapes=q.target_shapes,num_controls=q.num_controls,
                                log_block_sizes=bloq.log_block_sizes)
            bb,soqs=BloqBuilder.from_signature(bloq.signature)
            return bb.finalize(**bb.add_d(adj,**soqs))
        return bloq.decompose_bloq()


P256 = 2**256 - 2**32 - 977
ORDER = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
G = (0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
     0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8)


def add(a, b, mod=P256, curve_a=0):
    if a is None: return b
    if b is None: return a
    x, y = a; u, v = b
    if x == u and (y + v) % mod == 0: return None
    slope = ((3*x*x + curve_a) * pow(2*y, -1, mod) if a == b else (v-y) * pow((u-x) % mod, -1, mod)) % mod
    xr = (slope*slope-x-u) % mod
    return xr, (slope*(x-xr)-y) % mod


def mul(k, point=G, mod=P256, curve_a=0):
    result = None
    while k:
        if k & 1: result = add(result, point, mod, curve_a)
        point = add(point, point, mod, curve_a)
        k >>= 1
    return result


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


def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for data in iter(lambda:f.read(1<<20), b""): h.update(data)
    return h.hexdigest()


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
    import _kickmix_native as native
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
