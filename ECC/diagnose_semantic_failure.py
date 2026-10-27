#!/usr/bin/env python3
"""Compare any observed failing input against the exact reference circuit."""
import json
from semantic_ecadd import HERE,P256,simulate


def main():
    directory=HERE/"semantic_results"
    approx=json.loads((directory/"k27_seed1.json").read_text())
    if not approx["examples"]:
        print("No observed failures to diagnose")
        return
    baseline=json.loads((directory/"exact.json").read_text())
    case=dict(approx["examples"][0]["case"],label="repeated_observed_failure")
    results={}
    for label,saved in (("exact",baseline),("k27_seed1",approx)):
        results[label]=simulate(directory/(label+".kmb"),saved["manifest"],[case]*32,256,P256,20261027)
    (directory/"observed_failure_diagnosis.json").write_text(json.dumps(results,indent=2)+"\n")
    print({k:v["counts"] for k,v in results.items()})


if __name__=="__main__":main()
