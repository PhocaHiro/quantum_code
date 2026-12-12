#!/usr/bin/env python3
"""Run explicit-k, fixed-circuit kickmix experiments on independent test sets.

Pilot data may guide a later confirmation stage; never combine their confidence
bounds. All k/seed pairs of a stage are registered before any of its runs.
Existing reference experiments are read only. Run from ECC/.
"""
from __future__ import annotations

import argparse
from datetime import datetime
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform
import time
from zoneinfo import ZoneInfo

from semantic_ecadd import HERE, P256, count_predicates, digest, generate_cases, simulate
from qualtran.bloqs.cryptography.ecc import ECAdd


def save(path, value):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2) + "\n")
    temporary.replace(path)


def challenge_seed(circuit_sha, stage, k, seed):
    salt = f"ECC explicit-k sweep v1 / {stage} / k={k} / circuit_seed={seed}"
    return int.from_bytes(hashlib.sha256(bytes.fromhex(circuit_sha) + salt.encode()).digest(), "big")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", required=True, choices=("pilot", "confirm", "refine"))
    parser.add_argument("--k", type=int, nargs="+", required=True)
    parser.add_argument("--seeds", type=int, nargs="+", default=[1])
    parser.add_argument("--random-shots", type=int, default=8192)
    parser.add_argument("--output-dir", type=Path, default=HERE / "k_sweep_results")
    parser.add_argument("--plan", type=Path, default=HERE / "semantic_results/plan.json")
    args = parser.parse_args()
    if args.random_shots < 1 or any(k < 0 or k >= 256 for k in args.k):
        parser.error("Need positive random shots and 0 <= k < 256 (0 means exact)")
    if len(set(args.k)) != len(args.k) or len(set(args.seeds)) != len(args.seeds):
        parser.error("Duplicate k or seed")
    out = args.output_dir.resolve()
    stage_dir = out / args.stage
    stage_dir.mkdir(parents=True, exist_ok=True)
    saved = json.loads(args.plan.read_text())
    programs, root = saved["programs"], saved["root"]
    counts = count_predicates(programs, root, 256)
    reference = json.loads((HERE / "semantic_results/exact.json").read_text())
    pairs = [(k, s) for k in args.k for s in ([0] if k == 0 else args.seeds)]
    configuration = dict(
        schema=1, stage=args.stage, pairs=pairs, random_shots_per_pair=args.random_shots,
        forced_edge_shots_per_pair=5, plan_sha256=digest(args.plan), predicates=counts,
        source_sha256={name: digest(HERE / name) for name in
                       ("semantic_ecadd.py", "native/semantic_native.cpp", "sweep_semantic_k.py")},
        reference_circuit_sha256=reference["circuit_sha256"],
        input_distribution="[s]G, s uniform in 0..65535; second point uniform subgroup including identity",
        checks=["all output registers", "phase +1", "all final scratch zero"],
        scope="one ECAdd core, outer point QROM excluded; no full phase-estimation simulation",
        statistical_unit="one fixed compiled circuit and independent input/measurement trajectories",
        holdout="stage-specific salt; pilot/confirm/refine samples are not pooled",
    )
    config_path = stage_dir / "configuration.json"
    # Resume only identical work. This prevents replacing a stage after viewing
    # results and silently giving selected circuits the original confidence level.
    if config_path.exists():
        previous = json.loads(config_path.read_text())
        comparable = {key: previous[key] for key in configuration}
        if comparable != json.loads(json.dumps(configuration)):
            raise ValueError("Stage already registered with different configuration; use another output directory")
    else:
        configuration["registered_jst"] = datetime.now(ZoneInfo("Asia/Tokyo")).isoformat()
        configuration["environment"] = dict(python=platform.python_version(), packages={
            name: importlib.metadata.version(name) for name in ("qualtran", "kickmix", "numpy", "scipy")})
        save(config_path, configuration)

    import _semantic_native as native
    signature = ECAdd(256, P256, 4).signature
    for k, seed in pairs:
        stem = "exact" if k == 0 else f"k{k}_seed{seed}"
        result_path = stage_dir / (stem + ".json")
        if result_path.exists():
            print(args.stage, stem, "already completed", flush=True)
            continue
        start = time.monotonic()
        manifest_path = out / (stem + ".manifest.json")
        circuit_path = out / (stem + ".kmb")
        if k == 0:
            circuit_path = HERE / "semantic_results/exact.kmb"
            meta = reference["manifest"]
            sha = digest(circuit_path)
            if sha != reference["circuit_sha256"]:
                raise ValueError("Exact circuit SHA mismatch")
        elif manifest_path.exists() and circuit_path.exists():
            manifest = json.loads(manifest_path.read_text())
            meta, sha = manifest["manifest"], digest(circuit_path)
            if sha != manifest["circuit_sha256"] or manifest["plan_sha256"] != configuration["plan_sha256"]:
                raise ValueError("Saved circuit/plan SHA mismatch")
        else:
            meta = native.expand(programs, root, k, seed, 256, str(circuit_path),
                                 {r.name: int(r.total_bits()) for r in signature.lefts()},
                                 {r.name: int(r.total_bits()) for r in signature.rights()})
            if meta["replaced_sites"] != counts["total"]:
                raise ValueError("Static/dynamic predicate count mismatch")
            sha = digest(circuit_path)
            save(manifest_path, dict(manifest=meta, circuit_sha256=sha, k=k, seed=seed,
                                     plan_sha256=configuration["plan_sha256"]))
        input_seed = challenge_seed(sha, args.stage, k, seed)
        print(args.stage, stem, "T=", meta["t_count"], "sampling", args.random_shots, flush=True)
        cases = generate_cases(256, P256, args.random_shots + 5, input_seed)
        print(args.stage, stem, "simulating", flush=True)
        result = simulate(circuit_path, meta, cases, 256, P256, input_seed)
        result.update(k=k, seed=seed, stage=args.stage, circuit_sha256=sha, manifest=meta,
                      input_seed=input_seed, total_seconds=time.monotonic()-start,
                      configuration_sha256=digest(config_path))
        save(result_path, result)
        print(args.stage, stem, result["groups"]["uniform_window"],
              "seconds=", round(result["total_seconds"], 2), flush=True)


if __name__ == "__main__":
    main()
