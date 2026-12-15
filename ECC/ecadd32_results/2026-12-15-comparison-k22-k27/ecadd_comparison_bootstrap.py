"""Freeze the comparison and stage the original binaries and the k=23 circuit."""
from argparse import Namespace
from pathlib import Path
import os
import shutil
import sys

from common import digest
from ecadd32 import prepare, registered_files, lock
from ecadd32_circuit import read_json, write_json

GRID = tuple(range(22,28))
N = 102400

def bootstrap(root, previous, binaries):
    root.mkdir(parents=True, exist_ok=True)
    with lock(root/'.prepare.lock'):
        original, sha = registered_files(previous,'confirm')
        plan = dict(k_values=list(GRID), n=N, whole23_anchor_k=22,
                    historical_registration_sha256=sha, historical_summary_sha256=digest(previous/'ECADD32_GKZ_RESULTS.json'),
                    comparison_family_alpha=.05, comparisons=12,
                    comparison='Two contrasts per k: 32 times each local estimator minus 32-stage rate. Project simultaneous marginal intervals, without between-method independence.',
                    correctness_family_alpha=2.0**-128, correctness_upper_bounds=18,
                    correctness='Six k values times whole circuit, random-core local estimator, and shared-input mean local estimator.',
                    shared_inputs='One set per k, shared by all 32 cores. Reuse the same-k whole G scalar in each row. Whole k23 reuses the complete k22 G/Q cohort.',
                    fixed_n=True, ranges=original['ranges'])
        path = root/'comparison-plan.json'
        if path.exists() and read_json(path)!=plan:
            raise ValueError('Existing comparison plan differs')
        if not path.exists():
            write_json(path,plan)
        target = root/'whole-k23'
        target.mkdir(exist_ok=True)
        (target/'circuits').mkdir(exist_ok=True)
        names = ('preparation.json','environment.json','lookups.json','circuit-k00.json')
        for name in names:
            old,new = previous/name,target/name
            if not new.exists():
                shutil.copyfile(old,new)
            if digest(old)!=digest(new):
                raise ValueError(f'Unexpected shared metadata: {new}')
        lookup = read_json(target/'lookups.json')
        records = [stage[key] for stage in lookup for key in ('table','lookup')]
        records += [read_json(target/'circuit-k00.json')['stages'][0]['core']]
        records += [stage['core'] for row in original['circuits']
                    for stage in read_json(previous/row['path'])['stages']]
        for rec in records:
            old,new = binaries/rec['path'],target/rec['path']
            if not new.exists():
                os.link(old,new)
            if new.stat().st_size!=rec['bytes']:
                raise ValueError(f'Unexpected binary size for {new}')
    prepare(Namespace(out=target,k=[23],q=None,fixed_inverse=False,circuit_seed=1,workers=None,memory_gib=None))

if __name__=='__main__':
    bootstrap(*(Path(arg).resolve() for arg in sys.argv[1:4]))
