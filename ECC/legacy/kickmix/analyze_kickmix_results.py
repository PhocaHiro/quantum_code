#!/usr/bin/env python3
"""Recheck saved circuits with grouped output, phase, and scratch diagnostics."""
import json
from legacy.kickmix.kickmix_ecadd import HERE,run_sim,make_cases,P256,G

def main():
    out=HERE/"kickmix_results"
    summary=json.loads((out/"summary.json").read_text())
    p=summary["parameters"]
    cases=make_cases(P256,G,p["add_window"],p["shots"],49152)
    baseline=None
    for r in summary["runs"]:
        stem="exact" if r["k"]==0 else f'k{r["k"]}_seed{r["seed"]}'
        fresh=run_sim(out/(stem+".kmb"),r["manifest"],cases,p["n"],P256,G,r["seed"]+2**32)
        actual=fresh.pop("bit_results")
        if baseline is None:baseline=actual
        fresh["bit_differences_from_exact"]=sum(a!=b for a,b in zip(actual,baseline))
        r.update(fresh)
        r["ensemble_diamond_bound_to_exact_lowering"]=min(1,4*r["manifest"]["replaced_sites"]*2.0**(-r["k"])) if r["k"] else 0
        (out/(stem+".json")).write_text(json.dumps(r,indent=2)+"\n")
        print(stem,r["counts"],r["groups"],flush=True)
    summary["verification"]="Official kickmix Simulator; basis outputs, HMR/R scalar phase, and final scratch. Fixed compiled hash circuit per seed. No state-vector claim."
    (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")

if __name__=="__main__":main()
