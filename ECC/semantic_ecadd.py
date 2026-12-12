#!/usr/bin/env python3
"""Register-wide GKZ approximation of the Qualtran ECAdd circuit.

Ordinary Toffolis stay exact. The external field registers really have n=256.
An explicit carry-preserving Montgomery multiplier supplies internal spare bits.
"""
from __future__ import annotations
import argparse
from collections import Counter
from functools import cached_property,lru_cache
import hashlib
import json
import math
from pathlib import Path
import random
import time
import types

from common import HERE,digest
from common.curve import P256,G,ORDER,add,mul
from common.planner import Planner
import attrs
import numpy as np
from qualtran import Bloq,BloqBuilder,CtrlSpec,QBit,QMontgomeryUInt,QUInt,Register,Side,Signature
from qualtran.bloqs.arithmetic import AddK,LessThanConstant
from qualtran.bloqs.basic_gates import XGate
from qualtran.bloqs.cryptography.ecc import ECAdd
from qualtran.bloqs.mcmt import MultiAnd
from qualtran.bloqs.mcmt.ctrl_spec_and import CtrlSpecAnd
from qualtran.bloqs.mod_arithmetic.mod_multiplication import SingleWindowModMul


@attrs.frozen
class MontgomeryWithCarry(Bloq):
    """The Qualtran window recurrence with a retained carry until final reduction."""
    bitsize:int
    window_size:int
    mod:int
    uncompute:bool=False

    @cached_property
    def signature(self):
        side=Side.LEFT if self.uncompute else Side.RIGHT
        n=self.bitsize
        return Signature([Register("x",QMontgomeryUInt(n)),Register("y",QMontgomeryUInt(n)),
            Register("target",QMontgomeryUInt(n),side=side),
            Register("qrom_indices",QMontgomeryUInt(n),side=side),Register("reduced",QBit(),side=side)])

    def adjoint(self):return attrs.evolve(self,uncompute=not self.uncompute)

    def build_composite_bloq(self,bb,**soqs):
        if self.uncompute:
            return bb.add_d(self.adjoint().decompose_bloq().adjoint(),**soqs)
        n,w,p=self.bitsize,self.window_size,self.mod
        if n%w:raise ValueError("Coordinate size must be divisible by multiplication window")
        working=((n+1+w-1)//w)*w
        extra=working-n
        xa=bb.split(soqs["x"])[::-1]
        ya=np.concatenate([bb.split(bb.allocate(extra)),bb.split(soqs["y"])])
        y=bb.join(ya,QMontgomeryUInt(working))
        ta=bb.split(bb.allocate(working+w))
        qi=bb.split(bb.allocate(n))
        window=SingleWindowModMul(w,working,p)
        for j in range(0,n,w):
            xa[j:j+w],y,ta,index=bb.add(window,x=xa[j:j+w],y=y,target=ta,
                qrom_index=bb.join(qi[j:j+w],QMontgomeryUInt(w)))
            qi[j:j+w]=bb.split(index)
        bb.free(bb.join(ta[:w]))
        target=bb.join(ta[w:],QUInt(working))
        reduced=bb.add(XGate(),q=bb.allocate())
        target,reduced=bb.add(LessThanConstant(working,p),x=target,target=reduced)
        reduced,target=bb.add(AddK(QUInt(working),-p).controlled(),ctrl=reduced,x=target)
        target_bits=bb.split(target)
        bb.free(bb.join(target_bits[:extra]))
        ya=bb.split(y);bb.free(bb.join(ya[:extra]))
        return dict(x=bb.join(xa[::-1],QMontgomeryUInt(n)),
            y=bb.join(ya[extra:],QMontgomeryUInt(n)),
            target=bb.join(target_bits[extra:],QMontgomeryUInt(n)),
            qrom_indices=bb.join(qi,QMontgomeryUInt(n)),reduced=reduced)


class SemanticPlanner(Planner):
    def __init__(self,threshold=256):
        super().__init__();self.threshold=threshold

    def compile(self,bloq):
        if bloq in self.cache:return self.cache[bloq]
        name=type(bloq).__name__
        is_del=name=="Adjoint" and isinstance(bloq.subbloq,MultiAnd)
        multi=bloq.subbloq if is_del else bloq
        special=None;child=None;data=[]
        if isinstance(multi,MultiAnd) and int(multi.n_ctrls)>=self.threshold:
            special="multiflag_del" if is_del else "multiflag_init"
            data=list(map(int,multi.concrete_cvs))
        elif name in ("Controlled","ControlledViaAnd") and int(bloq.ctrl_spec.num_qubits)>=self.threshold:
            data=list(map(int,CtrlSpecAnd(bloq.ctrl_spec)._flat_cvs))
            if type(bloq.subbloq).__name__=="XGate":special="mcx"
            else:
                special="controlled_block"
                child=bloq.subbloq.controlled()
        if special is None:return super().compile(bloq)
        index=len(self.programs);self.cache[bloq]=index;self.programs.append(None)
        nin=sum(int(r.total_bits()) for r in bloq.signature.lefts())
        nout=sum(int(r.total_bits()) for r in bloq.signature.rights())
        p=dict(name=str(bloq),kind=special,nin=nin,nout=nout,slots=nin,
            data=data,ops=[],outputs=[])
        if child is not None:p["ops"]=[[self.compile(child),[],[]]]
        self.programs[index]=p
        return index

    def decomposition(self,bloq):
        name=type(bloq).__name__
        if name=="Adjoint":return self.decomposition(bloq.subbloq).adjoint()
        if name in ("_ECAddStepTwo","_ECAddStepThree","_ECAddStepFour","_ECAddStepFive"):
            # Export-only constructor substitution. Installed modules and source
            # files are unchanged; the original Step method builds all other gates.
            method=type(bloq).build_composite_bloq
            globals_=dict(method.__globals__,DirtyOutOfPlaceMontgomeryModMul=MontgomeryWithCarry)
            exported=types.FunctionType(method.__code__,globals_,method.__name__,method.__defaults__)
            exported.__kwdefaults__=method.__kwdefaults__
            bb,soqs=BloqBuilder.from_signature(bloq.signature)
            return bb.finalize(**exported(bloq,bb,**soqs))
        return Planner.decomposition(bloq)


def count_predicates(programs,root,threshold):
    @lru_cache(None)
    def visit(index):
        p=programs[index];kind=p["kind"];counts=Counter()
        if kind in ("mcx","controlled_block","multiflag_init","equals_const"):
            width=len(p["data"])
            if kind=="equals_const":width=p["nin"]-1
            if width>=threshold:counts[(kind,width)]+=1
        elif kind=="equals":
            width=(p["nin"]-1)//2
            if width>=threshold:counts[(kind,width)]+=1
        if kind in ("composite","controlled_block"):
            for child,_,_ in p["ops"]:counts.update(visit(child))
        return counts
    counts=visit(root)
    return dict(total=sum(counts.values()),by_kind_and_controls={f"{kind}:{m}":v for (kind,m),v in sorted(counts.items())})


def choose_k(sites,windows,epsilon):
    k=max(1,math.floor(math.log2(4*sites*windows/epsilon))+1)
    while 4*sites*windows*2.0**(-k)>=epsilon:k+=1
    return k


def failure_upper(failures,shots,delta):
    """One-sided Clopper-Pearson bound, including nonzero observed failures."""
    if failures==0:return -math.expm1(math.log(delta)/shots)
    if failures==shots:return 1.0
    log_delta=math.log(delta)
    def log_cdf(p):
        term=shots*math.log1p(-p);total=term
        for j in range(failures):
            term+=math.log(shots-j)-math.log(j+1)+math.log(p)-math.log1p(-p)
            hi=max(total,term);total=hi+math.log1p(math.exp(min(total,term)-hi))
        return total
    lo,hi=failures/shots,1-1e-15
    for _ in range(80):
        middle=(lo+hi)/2
        if log_cdf(middle)>log_delta:lo=middle
        else:hi=middle
    return hi


def case_values(first,second,n,p):
    a,b=first or (0,0);x,y=second or (0,0)
    # The tangent at infinity is unused and undefined. Nonzero is an explicit
    # sentinel avoiding the known lam=lam_r=0 flag-cleanup defect.
    lam=3*a*a*pow(2*b,-1,p)%p if first is not None and b else 1
    r=2**n%p
    return {k:v*r%p for k,v in dict(a=a,b=b,x=x,y=y,lam_r=lam).items()}


def generate_cases(n,p,shots,seed,window_bits=16):
    rng=random.Random(seed);cases=[]
    # The cyclic subgroup has prime order ORDER and cofactor one. Coordinate
    # rejection is uniform on its nonidentity points; include the identity with
    # probability 1/ORDER to obtain the exact uniform subgroup distribution.
    table=window_points(window_bits,p)
    for _ in range(shots):
        s=rng.randrange(2**window_bits)
        first=table[s]
        second=None
        if rng.randrange(ORDER):
            while True:
                x=rng.randrange(p);rhs=(x*x*x+7)%p
                y=pow(rhs,(p+1)//4,p)
                if y*y%p==rhs:
                    second=(x,y if rng.getrandbits(1) else -y%p)
                    break
        cases.append(dict(first=first,second=second,label="uniform_window",selection=s))
    cases[:5]=[dict(first=None,second=G,label="left_infinity",selection=0),
        dict(first=G,second=G,label="doubling",selection=1),
        dict(first=G,second=(G[0],-G[1]%p),label="inverse",selection=1),
        dict(first=G,second=None,label="right_infinity",selection=1),
        dict(first=None,second=None,label="both_infinity",selection=0)]
    return cases


@lru_cache(None)
def window_points(window_bits,p):
    points=[None]
    for _ in range(1,2**window_bits):points.append(add(points[-1],G,p))
    return points


def simulate(circuit_path,meta,cases,n,p,seed):
    import kickmix as km
    c=km.Circuit.from_file(str(circuit_path))
    sim=km.Simulator(batch_size=len(cases),seed=seed)
    ins={key:[km.q(q) for q in qs[::-1]] for key,qs in meta["inputs"].items()}
    outs={key:[km.q(q) for q in qs[::-1]] for key,qs in meta["outputs"].items()}
    for shot,case in enumerate(cases):
        for key,val in case_values(case["first"],case["second"],n,p).items():sim.write_within_shot(ins[key],shot,val)
    start=time.monotonic();sim.do(c);seconds=time.monotonic()-start
    phase=np.asarray(sim.read_phase_flipped_across_shots())
    external={q for qs in meta["outputs"].values() for q in qs}
    scratch=[km.q(q) for q in range(c.num_qubits) if q not in external]
    dirty=np.any(sim.read_across_shots(scratch),axis=0) if scratch else np.zeros(len(cases),bool)
    counts=Counter();groups={};examples=[]
    r=2**n%p
    for shot,case in enumerate(cases):
        expected=case_values(case["first"],case["second"],n,p)
        result=add(case["first"],case["second"],p) or (0,0)
        expected.update(x=result[0]*r%p,y=result[1]*r%p)
        actual={key:int(sim.read_within_shot(qs,shot,out=int)) for key,qs in outs.items()}
        bit_bad=actual!=expected;bad=bit_bad or bool(phase[shot]) or bool(dirty[shot])
        flags=dict(fail=bad,bit_fail=bit_bad,phase_fail=bool(phase[shot]),scratch_fail=bool(dirty[shot]))
        for key,value in flags.items():counts[key]+=int(value)
        g=groups.setdefault(case["label"],Counter());g["shots"]+=1
        for key,value in flags.items():g[key]+=int(value)
        if bad and len(examples)<8:examples.append(dict(shot=shot,case=case,actual=actual,expected=expected,phase_fail=bool(phase[shot])))
    return dict(shots=len(cases),counts=dict(counts),groups={k:dict(v) for k,v in groups.items()},examples=examples,
        simulation_seconds=seconds,instructions=len(c),qubits=c.num_qubits,operations={str(k):v for k,v in c.operation_statistics().items()})


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epsilon",type=float,default=1e-3)
    parser.add_argument("--windows",type=int,default=16)
    parser.add_argument("--shots",type=int,default=10240)
    parser.add_argument("--baseline-shots",type=int)
    parser.add_argument("--secondary-shots",type=int)
    parser.add_argument("--seeds",nargs="+",type=int,default=[1,2,3])
    parser.add_argument("--plan-only",action="store_true")
    parser.add_argument("--reuse-plan",action="store_true")
    parser.add_argument("--resume",action="store_true")
    parser.add_argument("--output-dir",default="semantic_results")
    args=parser.parse_args();out=HERE/args.output_dir;out.mkdir(parents=True,exist_ok=True)
    n,p=256,P256;planner=SemanticPlanner(n);bloq=ECAdd(n,p,4)
    start=time.monotonic()
    if args.reuse_plan:
        saved=json.loads((out/"plan.json").read_text());planner.programs=saved["programs"];root=saved["root"]
    else:
        root=planner.compile(bloq)
        (out/"plan.json").write_text(json.dumps(dict(programs=planner.programs,root=root)))
    counts=count_predicates(planner.programs,root,n);k=choose_k(counts["total"],args.windows,args.epsilon)
    summary=dict(parameters=vars(args),coordinate_bits=n,multiplication_working_bits=260,
        planning_seconds=time.monotonic()-start,predicates=counts,k=k,
        predicates_all_windows=counts["total"]*args.windows,
        predicates_by_step={planner.programs[child]["name"]:count_predicates(planner.programs,child,n)
            for child,_,_ in planner.programs[root]["ops"]},
        scope="ECAdd core only; outer 16-bit point lookup and unlookup excluded; internal multiplication QROMs executed",
        reference_adaptations=["carry-preserving internal Montgomery work registers; external coordinates stay 256 bits",
            "Montgomery final reduction subtracts p instead of the upstream +p",
            "arbitrary-precision QROM constants and explicit HMR phase unlookup",
            "undefined tangent for infinity uses nonzero sentinel 1"],
        error_bound_reference="additional GKZ approximation error relative to the adapted exact circuit",
        independent_hashes_required_per_site_and_per_window=True,
        fixed_sample_circuit_diamond_bound_certified=False,
        ensemble_diamond_bound_per_addition=4*counts["total"]*2.0**(-k),
        ensemble_diamond_bound_all_windows=4*counts["total"]*args.windows*2.0**(-k),runs=[])
    (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print("Plan",counts,"k=",k,"bound=",summary["ensemble_diamond_bound_all_windows"],flush=True)
    if args.plan_only:return
    import _semantic_native as native
    ins={r.name:int(r.total_bits()) for r in bloq.signature.lefts()};outs={r.name:int(r.total_bits()) for r in bloq.signature.rights()}
    for kk,seed in [(0,0)]+[(k,s) for s in args.seeds]:
        stem="exact" if kk==0 else f"k{kk}_seed{seed}"
        if args.resume and (out/(stem+".json")).exists():
            summary["runs"].append(json.loads((out/(stem+".json")).read_text()))
            continue
        path=out/(stem+".kmb");start=time.monotonic()
        meta=native.expand(planner.programs,root,kk,seed,n,str(path),ins,outs)
        if kk and meta["replaced_sites"]!=counts["total"]:raise RuntimeError("Static/dynamic approximation count mismatch")
        print(stem,"built",meta["instructions"],"instructions T=",meta["t_count"],flush=True)
        sha=digest(path)
        challenge_seed=int(hashlib.sha256(bytes.fromhex(sha)+b"ECC semantic verification 2026-10-26 v1").hexdigest(),16)
        shots=args.shots
        if kk==0 and args.baseline_shots is not None:shots=args.baseline_shots
        elif seed!=args.seeds[0] and args.secondary_shots is not None:shots=args.secondary_shots
        print(stem,"sampling",shots,"inputs",flush=True)
        cases=generate_cases(n,p,shots,challenge_seed)
        print(stem,"simulating",flush=True)
        result=simulate(path,meta,cases,n,p,challenge_seed)
        result.update(k=kk,seed=seed,manifest=meta,circuit_sha256=sha,input_seed=challenge_seed,
            generation_and_verification_seconds=time.monotonic()-start)
        random_group=result["groups"]["uniform_window"]
        result["random_shots"]=random_group["shots"]
        result["empirical_random_failure_rate"]=random_group["fail"]/random_group["shots"]
        result["failure_upper_95_percent"]=failure_upper(random_group["fail"],random_group["shots"],.05)
        result["failure_upper_delta_2_neg_128"]=failure_upper(random_group["fail"],random_group["shots"],2.0**-128)
        result["conditional_trace_distance_upper_delta_2_neg_128"]=min(1,2*math.sqrt(result["failure_upper_delta_2_neg_128"]))
        (out/(stem+".json")).write_text(json.dumps(result,indent=2)+"\n")
        summary["runs"].append(result)
        (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
        print(stem,result["counts"],flush=True)


if __name__=="__main__":main()
