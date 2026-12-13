#!/usr/bin/env python3
"""Fresh whole-ECAdd fuzz verification with a preregistered circuit family.

Run from ECC/. This uses the previous one-addition input distribution, not the
fixed-initial-point 32-addition proposal. Circuit gates are not changed.
"""
from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform
import secrets
import time
from zoneinfo import ZoneInfo

from semantic_ecadd import HERE, P256, SemanticPlanner, count_predicates, digest, generate_cases, simulate
from analysis.analyze_semantic_k_sweep import upper
from sweep_semantic_k import save

GRID = (0, 22, 24, 25, 26, 27)
SOURCES = ("paper_ecadd.py", "semantic_ecadd.py", "native/semantic_native.cpp",
           "common/curve.py", "common/planner.py",
           "analysis/analyze_semantic_k_sweep.py", "sweep_semantic_k.py")


def stem(k):
    return "exact" if k == 0 else f"k{k}_seed1"


def seed_for(configuration, circuit_sha, shard, domain):
    data = (bytes.fromhex(configuration["sampling_nonce"]) + bytes.fromhex(circuit_sha)
            + f"paper-ecadd-v1/{shard}/{domain}".encode())
    return int.from_bytes(hashlib.sha256(data).digest(), "big")


def load_configuration(out, *, require_current_sources=False):
    path = out / "configuration.json"
    c = json.loads(path.read_text())
    archive_path = out / "execution_sources.json"
    archived = json.loads(archive_path.read_text())["sources"] if archive_path.exists() else {}
    for relative, sha in c["source_sha256"].items():
        current = HERE / relative
        unchanged = current.is_file() and digest(current) == sha
        if require_current_sources and not unchanged:
            raise ValueError(f"Cannot execute additional shots with changed source: {relative}; register a new experiment")
        if relative in archived:
            record = archived[relative]
            if record["sha256"] != sha or hashlib.sha256(record["utf8_source"].encode()).hexdigest() != sha:
                raise ValueError(f"Execution source archive mismatch: {relative}")
        elif not unchanged:
            raise ValueError(f"Missing recorded execution source: {relative}")
    return c, digest(path)


def prepare(out, shots, batch_size):
    if shots <= 0 or batch_size <= 0:
        raise ValueError("Positive sample and batch sizes required")
    out.mkdir(parents=True, exist_ok=True)
    if (out / "configuration.json").exists():
        c, _ = load_configuration(out)
        if c["random_shots"] != shots or c["batch_size"] != batch_size:
            raise ValueError("Registered conditions differ; use a new directory")
        print("Existing registration preserved", flush=True)
        return
    plan_path = HERE / "semantic_results/plan.json"
    from qualtran.bloqs.cryptography.ecc import ECAdd
    if not plan_path.exists():
        planner = SemanticPlanner(256)
        root = planner.compile(ECAdd(256, P256, 4))
        plan_path.parent.mkdir(parents=True, exist_ok=True)
        plan_path.write_text(json.dumps(dict(programs=planner.programs, root=root)))
    plan = json.loads(plan_path.read_text())
    counts = count_predicates(plan["programs"], plan["root"], 256)
    import _semantic_native as native
    signature = ECAdd(256, P256, 4).signature
    circuits = []
    for k in GRID:
        name = stem(k)
        if k in (0, 27):
            previous = json.loads((HERE / "semantic_results" / (name + ".json")).read_text())
            meta = previous["manifest"]
            path = HERE / "semantic_results" / (name + ".kmb")
            expected_sha = previous["circuit_sha256"]
        elif k in (22, 24):
            previous = json.loads((HERE / "k_sweep_results" / (name + ".manifest.json")).read_text())
            if previous["plan_sha256"] != digest(plan_path):
                raise ValueError("Historical circuit plan differs")
            meta = previous["manifest"]
            path = HERE / "k_sweep_results" / (name + ".kmb")
            expected_sha = previous["circuit_sha256"]
        else:
            path = out / (name + ".kmb")
            meta = None
            expected_sha = None
        if not path.exists():
            print("Building", name, flush=True)
            meta = native.expand(plan["programs"], plan["root"], k, 0 if k == 0 else 1, 256, str(path),
                                 {r.name: int(r.total_bits()) for r in signature.lefts()},
                                 {r.name: int(r.total_bits()) for r in signature.rights()})
        elif meta is None:
            raise ValueError("Unregistered generated circuit exists; use a fresh output directory")
        sha = digest(path)
        if expected_sha is not None and sha != expected_sha:
            raise ValueError(f"Circuit SHA mismatch: {path}")
        if k and meta["replaced_sites"] != counts["total"]:
            raise ValueError("Predicate count mismatch")
        manifest_path = out / (name + ".manifest.json")
        save(manifest_path, dict(k=k, circuit_seed=0 if k == 0 else 1,
                                 circuit_path=str(path.relative_to(HERE)),
                                 circuit_sha256=sha, manifest=meta))
        circuits.append(dict(k=k, name=name, circuit_sha256=sha,
                             manifest_sha256=digest(manifest_path)))
        print("Frozen", name, sha, flush=True)
    source_sha = {p: digest(HERE / p) for p in SOURCES}
    save(out / "execution_sources.json", dict(schema=1,
        purpose="Immutable executed source provenance; not active code",
        sources={p: dict(sha256=sha, utf8_source=(HERE / p).read_bytes().decode("utf-8"))
                 for p, sha in source_sha.items()}))
    # Issue fresh sampling randomness only after all candidate circuits are fixed.
    configuration = dict(
        schema=1, experiment="paper_ecadd_whole_core_v1",
        registered_jst=datetime.now(ZoneInfo("Asia/Tokyo")).isoformat(),
        circuits=circuits, random_shots=shots, batch_size=batch_size,
        forced_edge_shots=5, family_size=len(circuits), family_delta=2.0**-128,
        per_circuit_delta=2.0**-128 / len(circuits), target_failure_rate=.001,
        sampling_nonce=secrets.token_hex(32),
        input_distribution="s uniform 0..65535, first=[s]G; second uniform subgroup including O",
        checks=["all output and preserved registers", "phase +1", "all final scratch zero"],
        scope="One complete ECAdd core gate stream; outer point lookup/unlookup excluded",
        circuit_policy="Same adapted arithmetic as historical experiments; known Step1 defect retained and disclosed",
        approximation="Only >=256-control predicates; ordinary Toffolis exact; inverse zero tests retained",
        selection="Lowest CCX count among registered approximate circuits passing the family upper bound and five edge tests",
        statistics="Independent whole-circuit trajectories; Bonferroni across six fixed circuits; no pooling with historical data",
        input_and_measurement_rng="Separate SHA256-derived seeds for each fixed circuit and disjoint shard",
        stopping_rule="Fixed N per circuit; no optional extension or replacement after outcomes",
        source_sha256=source_sha,
        native_binary_sha256=digest(Path(native.__file__)), plan_sha256=digest(plan_path),
        predicates=counts, environment=dict(python=platform.python_version(), platform=platform.platform(),
            packages={p: importlib.metadata.version(p) for p in ("qualtran", "kickmix", "numpy", "scipy")}),
    )
    save(out / "configuration.json", configuration)
    print("Registered", len(circuits), "circuits; N=", shots, "delta=", configuration["family_delta"], flush=True)


def aggregate_shards(configuration, shards):
    groups = {}
    counts = Counter()
    seconds = 0.0
    operations = None
    for shard in shards:
        for key, value in shard["result"]["counts"].items():
            counts[key] += value
        for label, data in shard["result"]["groups"].items():
            groups.setdefault(label, Counter()).update(data)
        seconds += shard["result"]["simulation_seconds"]
        current = shard["result"]["operations"]
        if operations is not None and current != operations:
            raise ValueError("Gate statistics changed across shards")
        operations = current
    random_group = groups.get("uniform_window", {})
    n, f = random_group.get("shots", 0), random_group.get("fail", 0)
    complete = n == configuration["random_shots"]
    edge_fail = counts["fail"] - f
    edge_shots = sum(g["shots"] for label, g in groups.items() if label != "uniform_window")
    family_upper = upper(f, n, configuration["per_circuit_delta"]) if n else None
    return dict(random_shots=n, failures=f, failure_rate=f/n if n else None,
                upper_delta_2_neg_128=upper(f, n, configuration["family_delta"]) if n else None,
                upper_family=family_upper, complete=complete,
                passes=complete and edge_shots == configuration["forced_edge_shots"] and edge_fail == 0
                    and family_upper <= configuration["target_failure_rate"],
                edge_shots=edge_shots, edge_failures=edge_fail, counts=dict(counts),
                groups={k: dict(v) for k, v in groups.items()}, operations=operations,
                simulation_seconds=seconds)


def run(out, k):
    c, config_sha = load_configuration(out)
    item = next(item for item in c["circuits"] if item["k"] == k)
    name = item["name"]
    manifest_path = out / (name + ".manifest.json")
    if digest(manifest_path) != item["manifest_sha256"]:
        raise ValueError("Manifest changed")
    m = json.loads(manifest_path.read_text())
    path = HERE / m["circuit_path"]
    if digest(path) != item["circuit_sha256"]:
        raise ValueError("Circuit changed")
    directory = out / name / "shards"
    directory.mkdir(parents=True, exist_ok=True)
    shards = []
    for index, offset in enumerate(range(0, c["random_shots"], c["batch_size"])):
        n = min(c["batch_size"], c["random_shots"] - offset)
        result_path = directory / f"{index:04}.json"
        if result_path.exists():
            shard = json.loads(result_path.read_text())
            if (shard["configuration_sha256"], shard["shard_index"], shard["random_offset"], shard["random_shots"]) != (config_sha, index, offset, n):
                raise ValueError("Shard registration mismatch")
        else:
            load_configuration(out, require_current_sources=True)
            input_seed = seed_for(c, item["circuit_sha256"], index, "inputs")
            measurement_seed = seed_for(c, item["circuit_sha256"], index, "measurements")
            started = time.monotonic()
            cases = generate_cases(256, P256, n + 5, input_seed)
            if index:
                cases = cases[5:]
            sample_sha = hashlib.sha256(json.dumps(cases, sort_keys=True).encode()).hexdigest()
            print(name, "shard", index, "simulating", n, "random inputs", flush=True)
            result = simulate(path, m["manifest"], cases, 256, P256, measurement_seed)
            shard = dict(configuration_sha256=config_sha, k=k, shard_index=index,
                         random_offset=offset, random_shots=n, input_seed=input_seed,
                         measurement_seed=measurement_seed, sampled_cases_sha256=sample_sha,
                         result=result, total_seconds=time.monotonic()-started)
            save(result_path, shard)
        shards.append(shard)
        partial = aggregate_shards(c, shards)
        save(out / (name + ".json"), dict(k=k, circuit_sha256=item["circuit_sha256"],
             configuration_sha256=config_sha, manifest=m["manifest"], **partial))
        print(name, "completed", partial["random_shots"], "failures", partial["failures"],
              "simulation_s", round(partial["simulation_seconds"], 2), flush=True)


def summarize(out):
    c, sha = load_configuration(out)
    runs = []
    for item in c["circuits"]:
        path = out / (item["name"] + ".json")
        if not path.exists():
            continue
        result = json.loads(path.read_text())
        if result["configuration_sha256"] != sha:
            raise ValueError("Result registration mismatch")
        runs.append(result)
    reference = next((r for r in runs if r["k"] == 0), None)
    if reference is None:
        raise ValueError("Exact reference result is required before cost reporting")
    ccx0, t0 = reference["operations"]["CCX"], reference["manifest"]["t_count"]
    for r in runs:
        r["ccx_count"] = r["operations"]["CCX"]
        r["t_count"] = r["manifest"]["t_count"]
        r["ccx_reduction_percent"] = 100*(1-r["ccx_count"]/ccx0)
        r["t_reduction_percent"] = 100*(1-r["t_count"]/t0)
    passing = [r for r in runs if r["k"] and r["passes"]]
    complete = len(runs) == len(c["circuits"]) and all(r["complete"] for r in runs)
    selected = min(passing, key=lambda r: (r["ccx_count"], r["t_count"], r["k"])) if complete and passing else None
    summary = dict(configuration_sha256=sha, complete=complete,
                   selected_k=selected["k"] if selected else None, runs=runs)
    save(out / "summary.json", summary)
    print(json.dumps(dict(complete=complete, selected_k=summary["selected_k"],
        runs=[{key: r[key] for key in ("k", "random_shots", "failures", "upper_family", "passes",
              "ccx_count", "ccx_reduction_percent", "t_count", "t_reduction_percent")} for r in runs]), indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "run", "summarize"))
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--shots", type=int, default=102400)
    parser.add_argument("--batch-size", type=int, default=10240)
    parser.add_argument("--k", type=int, choices=GRID)
    args = parser.parse_args()
    out = args.output_dir.resolve()
    if args.action == "prepare":
        prepare(out, args.shots, args.batch_size)
    elif args.action == "run":
        if args.k is None:
            parser.error("run requires --k")
        run(out, args.k)
    else:
        summarize(out)


if __name__ == "__main__":
    main()
