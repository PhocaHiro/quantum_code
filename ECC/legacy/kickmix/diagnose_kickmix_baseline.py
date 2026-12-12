#!/usr/bin/env python3
"""Locate exact-lowering discrepancies against native ECAdd Step callbacks."""
import json
from pathlib import Path
import tempfile
import numpy as np
from legacy.kickmix.kickmix_ecadd import HERE,P256,G,make_cases,mul
from legacy.kickmix import _kickmix_native as native
import kickmix as km
from qualtran import QMontgomeryUInt
from legacy.qualtran.verify_ecadd import step_bloq


def main():
    saved=json.loads((HERE/"kickmix_results/plan.json").read_text())
    n,w=260,4;dtype=QMontgomeryUInt(n,P256)
    cases=make_cases(P256,G,4,1024,49152)
    chosen=[4,24,34]
    states=[]
    for j in chosen:
        case=cases[j];first=mul(case["selection"]);second=case["point"]
        a,b=first or (0,0);x,y=second or (0,0)
        lam=(3*a*a*pow(2*b,-1,P256))%P256 if b else 0
        states.append({k:dtype.uint_to_montgomery(v) for k,v in dict(a=a,b=b,x=x,y=y,lam_r=lam).items()})
    report=[]
    with tempfile.TemporaryDirectory() as tmp:
        for step in range(1,7):
            bloq=step_bloq(step,P256,n,w,False)
            root=next(j for j,p in enumerate(saved["programs"]) if p["name"]==f"_ECAddStep{['One','Two','Three','Four','Five','Six'][step-1]}")
            path=Path(tmp)/"step.kmb"
            meta=native.expand(saved["programs"],root,0,0,2,str(path),
                {r.name:int(r.total_bits()) for r in bloq.signature.lefts()},
                {r.name:int(r.total_bits()) for r in bloq.signature.rights()})
            c=km.Circuit.from_file(str(path));sim=km.Simulator(batch_size=len(chosen),seed=0)
            expected=[]
            for j,state in enumerate(states):
                vals={r.name:state[r.name] for r in bloq.signature.lefts()}
                expected.append(bloq.on_classical_vals(**vals))
                for key,val in vals.items():
                    sim.write_within_shot([km.q(q) for q in meta["inputs"][key][::-1]],j,int(val))
            sim.do(c);phases=sim.read_phase_flipped_across_shots()
            details=[]
            for j,state in enumerate(states):
                actual={key:int(sim.read_within_shot([km.q(q) for q in qs[::-1]],j,out=int)) for key,qs in meta["outputs"].items()}
                diffs={key:dict(expected=int(expected[j][key]),actual=v) for key,v in actual.items() if v!=expected[j][key]}
                details.append(dict(case_index=chosen[j],differences=diffs,phase_flipped=bool(phases[j])))
                for r in bloq.signature.lefts():state.pop(r.name)
                state.update(actual)
            report.append(dict(step=step,cases=details))
            print(step,[(d["case_index"],list(d["differences"]),d["phase_flipped"]) for d in details],flush=True)
    (HERE/"kickmix_results/baseline_step_diagnosis.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__": main()
