#!/usr/bin/env python3
"""Replay sweep failures against both the exact and approximate ECAdd cores.

Diagnostic repetitions never contribute to confidence intervals.
"""
import argparse
import json
from pathlib import Path

from semantic_ecadd import HERE, P256, digest, simulate
from sweep_semantic_k import save


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", nargs="+", type=Path, default=[
        HERE/"k_sweep_results/seed1/confirm/k20_seed1.json",
        HERE/"k_sweep_results/seed1/confirm/k21_seed1.json"])
    args = parser.parse_args()
    exact_path = HERE/"semantic_results/exact.kmb"
    exact = json.loads((HERE/"semantic_results/exact.json").read_text())
    if digest(exact_path) != exact["circuit_sha256"]:
        raise ValueError("Exact circuit SHA mismatch")
    results = {}
    for path in args.runs:
        saved = json.loads(path.read_text())
        cases = [dict(example["case"], label="diagnostic_repetition")
                 for example in saved["examples"] for _ in range(8)]
        if not cases:
            continue
        stem = f'k{saved["k"]}_seed{saved["seed"]}'
        circuit_path = path.parent.parent/(stem+".kmb")
        if digest(circuit_path) != saved["circuit_sha256"]:
            raise ValueError("Approximate circuit SHA mismatch")
        compared = {}
        for label, circuit, meta in (("exact", exact_path, exact["manifest"]),
                                     ("approximate", circuit_path, saved["manifest"])):
            compared[label] = simulate(circuit, meta, cases, 256, P256, 2026110201)
        results[stem] = dict(source_result=str(path), repetitions_per_example=8,
                            included_in_statistical_sample=False, results=compared)
        print(stem, {key: value["counts"] for key, value in compared.items()}, flush=True)
    save(HERE/"k_sweep_results/failure_diagnosis.json", results)


if __name__ == "__main__":
    main()
