#!/usr/bin/env python3
"""Record a valid secp256k1 input exposing the remaining upstream Step1 defect."""
import json
from semantic_ecadd import HERE,P256,G,simulate


def main():
    p=P256
    root=next(z for b in range(2,32) if (z:=pow(b,(p-1)//3,p))!=1)
    other=(G[0]*root%p,-G[1]%p)
    assert other[0]!=G[0] and (other[1]**2-other[0]**3-7)%p==0
    cases=[dict(first=G,second=other,label="opposite_y_different_x",selection=1) for _ in range(32)]
    directory=HERE/"semantic_results"
    baseline=json.loads((directory/"exact.json").read_text())
    result=simulate(directory/"exact.kmb",baseline["manifest"],cases,256,p,20261026)
    result["cube_root_of_unity"]=root
    result["meaning"]="Existing Step1 sets ctrl=NOT(f2 OR f3 OR f4), omitting the f1 AND f2 conjunction for opposite points. This diagnostic is separate from GKZ approximation and from the uniform fuzz sample."
    (directory/"reference_counterexample.json").write_text(json.dumps(result,indent=2)+"\n")
    print(result["counts"])


if __name__=="__main__":main()
