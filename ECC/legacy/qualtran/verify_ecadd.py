#!/usr/bin/env python3
"""Reproduce ECAdd counterexamples using the installed, unmodified Qualtran.

Run from ECC: ../.venv/bin/python -m legacy.qualtran.verify_ecadd
All checks: add --exhaustive --matrix --deep.

Arithmetic primitives remain Qualtran Bloqs in the main audit. Every ECAdd Step
is actually decomposed; no ECAdd/Step classical shortcut is used in that path.
"""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import asdict, dataclass
from functools import lru_cache
import hashlib
import importlib.metadata
import inspect
import json
from pathlib import Path
import platform
import traceback

import numpy as np

from qualtran import DecomposeNotImplementedError, DecomposeTypeError, QMontgomeryUInt
from qualtran._infra.composite_bloq import _binst_to_cxns
from qualtran._infra.quantum_graph import DanglingT
from qualtran.bloqs.cryptography.ecc import ec_add
from qualtran.bloqs.cryptography.ecc.ec_add import ECAdd
from qualtran.simulation.classical_sim import ClassicalSimState, PhasedClassicalSimState, _get_in_vals


Point = tuple[int, int] | None
STEP_CLASSES = (
    ec_add._ECAddStepOne,
    ec_add._ECAddStepTwo,
    ec_add._ECAddStepThree,
    ec_add._ECAddStepFour,
    ec_add._ECAddStepFive,
    ec_add._ECAddStepSix,
)


@dataclass(frozen=True)
class Curve:
    name: str
    p: int
    c1: int
    c2: int

    def __post_init__(self):
        assert self.p > 3
        assert (4 * self.c1**3 + 27 * self.c2**2) % self.p != 0
        # Qualtran reserves (0,0) for infinity. Avoid curves with that affine point.
        assert self.c2 % self.p != 0

    def points(self) -> list[Point]:
        return [None] + [
            (x, y)
            for x in range(self.p)
            for y in range(self.p)
            if (y * y - x**3 - self.c1 * x - self.c2) % self.p == 0
        ]

    def add(self, first: Point, second: Point) -> Point:
        """Independent affine group law; never uses Qualtran's ECPoint."""
        if first is None:
            return second
        if second is None:
            return first
        a, b = first
        x, y = second
        if a == x and (b + y) % self.p == 0:
            return None
        if first == second:
            slope = (3 * a * a + self.c1) * pow(2 * b, -1, self.p) % self.p
        else:
            slope = (y - b) * pow((x - a) % self.p, -1, self.p) % self.p
        xr = (slope * slope - a - x) % self.p
        return xr, (slope * (a - xr) - b) % self.p

    def tangent(self, point: Point) -> int:
        if point is None or point[1] == 0:
            return 0  # Not used for these exceptional additions.
        a, b = point
        return (3 * a * a + self.c1) * pow(2 * b, -1, self.p) % self.p


E7 = Curve("E7: y^2=x^3+3 (mod 7)", 7, 0, 3)
E5 = Curve("E5: y^2=x^3+2x+1 (mod 5)", 5, 2, 1)
E17 = Curve("E17: y^2=x^3+7 (mod 17)", 17, 0, 7)


def plain(value):
    if isinstance(value, dict):
        return {str(k): plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [plain(v) for v in value]
    if isinstance(value, np.ndarray):
        return plain(value.tolist())
    if isinstance(value, np.integer):
        return int(value)
    return value


def encode(curve: Curve, first: Point, second: Point, n: int):
    dtype = QMontgomeryUInt(n, curve.p)
    a, b = first if first is not None else (0, 0)
    x, y = second if second is not None else (0, 0)
    return {
        k: dtype.uint_to_montgomery(v)
        for k, v in dict(a=a, b=b, x=x, y=y, lam_r=curve.tangent(first)).items()
    }


def decode(curve: Curve, n: int, values):
    dtype = QMontgomeryUInt(n, curve.p)
    result = dict(values)
    for key in ("a", "b", "x", "y", "lam", "lam_r"):
        if key in result:
            result[key] = dtype.montgomery_to_uint(int(result[key]))
    return plain(result)


def expected_regs(curve: Curve, first: Point, second: Point, n: int):
    expected = encode(curve, first, second, n)
    result = curve.add(first, second)
    xr, yr = result if result is not None else (0, 0)
    dtype = QMontgomeryUInt(n, curve.p)
    expected.update(x=dtype.uint_to_montgomery(xr), y=dtype.uint_to_montgomery(yr))
    return expected


@lru_cache(maxsize=None)
def circuit(p: int, n: int, window: int, mode: str):
    assert 2 * p - 1 < 2**n, "Montgomery multiplier requires a spare bit"
    bloq = ECAdd(n=n, mod=p, window_size=window)
    if mode == "atomic":
        return bloq
    cb = bloq.decompose_bloq()
    if mode == "six_step_callbacks":
        return cb
    assert mode == "step_decompositions"
    # Exactly one flatten: replace all six Steps by their build_composite_bloq
    # circuits. Low-level arithmetic is still provided by unmodified Qualtran.
    cb = cb.flatten_once()
    assert not any(isinstance(bi.bloq, STEP_CLASSES) for bi in cb.bloq_instances)
    return cb


def checked_call(bloq, values, debug=False):
    if not debug or not hasattr(bloq, "bloq_instances"):
        return bloq.on_classical_vals(**values), None
    sim = ClassicalSimState.from_cbloq(bloq, values)
    try:
        while True:
            sim.step()
    except StopIteration:
        return sim.finalize(), None
    except Exception as exc:
        bi = sim.last_binst
        inputs = {
            reg.name: _get_in_vals(bi, reg, sim.soq_assign)
            for reg in bi.bloq.signature.lefts()
        }
        return None, {
            "type": type(exc).__name__,
            "message": str(exc),
            "bloq": str(bi.bloq),
            "bloq_class": type(bi.bloq).__name__,
            "inputs_raw": plain(inputs),
            "bloq_instance_id": bi.i,
        }


def run_mode(curve, first, second, n, window, mode, debug=False):
    values = encode(curve, first, second, n)
    try:
        bloq = circuit(curve.p, n, window, mode)
        output, error = checked_call(bloq, values, debug=debug)
        if error is not None:
            return {"status": "error", "error": error}
        wanted = expected_regs(curve, first, second, n)
        return {
            "status": "pass" if output == wanted else "wrong_output",
            "output_raw": plain(output),
            "output": decode(curve, n, output),
        }
    except Exception as exc:
        return {
            "status": "error",
            "error": {"type": type(exc).__name__, "message": str(exc)},
            "traceback": traceback.format_exc(limit=4),
        }


@lru_cache(maxsize=None)
def step_bloq(step, p, n, window, decomposed):
    kwargs = dict(n=n, mod=p)
    if step in (2, 3, 4, 5):
        kwargs["window_size"] = window
    bloq = STEP_CLASSES[step - 1](**kwargs)
    return bloq.decompose_bloq() if decomposed else bloq


def step_trace(curve, first, second, n, window):
    state = encode(curve, first, second, n)
    trace = []
    for step in range(1, 7):
        bloq = step_bloq(step, curve.p, n, window, True)
        inputs = {reg.name: state[reg.name] for reg in bloq.signature.lefts()}
        expected_callback = step_bloq(step, curve.p, n, window, False).on_classical_vals(**inputs)
        actual, error = checked_call(bloq, inputs, debug=True)
        entry = {
            "step": step,
            "input": decode(curve, n, inputs),
            "callback_output": decode(curve, n, expected_callback),
        }
        if error:
            if step == 6 and error["bloq_class"] == "Free":
                # The last five Free nodes of Step 6 consume f1,f2,f3,f4,ctrl.
                final_frees = sorted(
                    (bi for bi in bloq.bloq_instances if type(bi.bloq).__name__ == "Free"),
                    key=lambda bi: bi.i,
                )[-5:]
                roles = dict(zip((bi.i for bi in final_frees), ("f1", "f2", "f3", "f4", "ctrl")))
                error["register_role"] = roles.get(error["bloq_instance_id"])
            entry["error"] = error
            trace.append(entry)
            break
        entry["output"] = decode(curve, n, actual)
        entry["matches_callback"] = actual == expected_callback
        trace.append(entry)
        for reg in bloq.signature.lefts():
            state.pop(reg.name)
        state.update(actual)
    return trace


def named_case(name, curve, first, second, n=4, window=1):
    assert first in curve.points() and second in curve.points()
    result = {
        "name": name,
        "curve": asdict(curve),
        "group_order": len(curve.points()),
        "P": first,
        "Q": second,
        "expected": curve.add(first, second),
        "lambda_r": curve.tangent(first),
        "n": n,
        "window_size": window,
        "input_montgomery": encode(curve, first, second, n),
        "modes": {},
    }
    for mode in ("atomic", "six_step_callbacks", "step_decompositions"):
        result["modes"][mode] = run_mode(curve, first, second, n, window, mode, debug=True)
    result["step_trace"] = step_trace(curve, first, second, n, window)
    print(name, {k: v["status"] for k, v in result["modes"].items()}, flush=True)
    return result


def exhaustive(curve, n, window):
    """Check every ordered pair including infinity on a fixed small curve."""
    counts = {mode: Counter() for mode in ("atomic", "six_step_callbacks", "step_decompositions")}
    failures = []
    for first in curve.points():
        for second in curve.points():
            details = {}
            for mode in counts:
                outcome = run_mode(curve, first, second, n, window, mode)
                counts[mode][outcome["status"]] += 1
                if outcome["status"] != "pass":
                    details[mode] = outcome
            if details:
                failures.append({"P": first, "Q": second, "expected": curve.add(first, second), "failures": details})
    categories = Counter()
    for failure in failures:
        first, second = failure["P"], failure["Q"]
        if first is None:
            categories["left_infinity_lambda_r_zero"] += 1
        elif second is not None and first[0] != second[0] and (first[1] + second[1]) % curve.p == 0:
            categories["ctrl_ignores_x_equality"] += 1
        elif first == second and curve.tangent(first) == 0:
            categories["zero_tangent_doubling"] += 1
        else:
            categories["other"] += 1
    result = {
        "curve": asdict(curve), "group_order": len(curve.points()),
        "n": n, "window_size": window,
        "pair_count": len(curve.points()) ** 2,
        "counts": {mode: dict(c) for mode, c in counts.items()},
        "failure_categories": dict(categories),
        "failures": failures,
    }
    print("exhaustive", curve.name, result["counts"], flush=True)
    return result


def environment():
    dist = importlib.metadata.distribution("qualtran")
    source = Path(inspect.getfile(ec_add))
    source_bytes = source.read_bytes()
    blob_sha = hashlib.sha1(b"blob " + str(len(source_bytes)).encode() + b"\0" + source_bytes).hexdigest()
    snapshot_path = Path(__file__).with_name("upstream_identity.json")
    upstream = json.loads(snapshot_path.read_text()) if snapshot_path.exists() else None
    return {
        "python": platform.python_version(),
        "qualtran_version": dist.version,
        "direct_url": json.loads(dist.read_text("direct_url.json") or "null"),
        "ec_add_source": str(source),
        "ec_add_sha256": hashlib.sha256(source_bytes).hexdigest(),
        "ec_add_git_blob_sha": blob_sha,
        "upstream_snapshot": upstream,
        "source_matches_upstream_snapshot": upstream is not None and blob_sha == upstream["source_git_blob_sha"],
        "date_jst": "2026-10-24",
        "method": "Exact basis-state classical simulation of actual Step decompositions; arithmetic subbloqs retain their own classical implementations. No monkeypatches.",
        "deep_method": "When --deep is supplied, DeepSim also recursively expands arithmetic bloqs, keeping primitive gates, bookkeeping and logical And as leaves. Undecomposable subbloqs retain their native classical action. Exact leaf and expanded counts are recorded per case; this is not a full state-vector/unitary proof.",
    }


@lru_cache(maxsize=None)
def cached_decomposition(bloq):
    return bloq.decompose_bloq()


class DeepSim(PhasedClassicalSimState):
    """Evaluate small nested DAGs instead of making one enormous flattened DAG.

    Force arithmetic/ECAdd decompositions even when a classical shortcut exists.
    Keep primitive gates, bookkeeping and logical And as simulation leaves.
    This changes evaluation depth only; it never changes a Bloq or suppresses Free.
    """

    def __init__(self, *args, audit=None, trail=(), **kwargs):
        super().__init__(*args, **kwargs)
        self.audit = audit if audit is not None else {
            "leaf_counts": Counter(), "expanded_counts": Counter(), "failure": None,
        }
        self.trail = trail

    def step(self):
        bi = next(self._binst_iter)
        self.last_binst = bi
        if isinstance(bi, DanglingT):
            return self
        incoming, _ = _binst_to_cxns(bi, binst_graph=self._binst_graph)
        for cxn in incoming:
            self.soq_assign[cxn.right] = self.soq_assign[cxn.left]
        inputs = {reg.name: _get_in_vals(bi, reg, self.soq_assign) for reg in bi.bloq.signature.lefts()}
        bloq = bi.bloq
        module = type(bloq).__module__
        leaf = (
            module.startswith("qualtran.bloqs.basic_gates")
            or module.startswith("qualtran.bloqs.bookkeeping")
            or type(bloq).__name__ == "And"
        )
        cb = None
        if not leaf:
            try:
                cb = cached_decomposition(bloq)
            except (DecomposeNotImplementedError, DecomposeTypeError):
                pass
        try:
            output = None
            if cb is None:
                output = bloq.on_classical_vals(**inputs)
                if output is NotImplemented:
                    # Some bookkeeping/basic wrappers (Always, OnEach) have no
                    # direct action and must be evaluated through their contents.
                    cb = cached_decomposition(bloq)
            if cb is not None:
                self.audit["expanded_counts"][type(bloq).__name__] += 1
                sub = DeepSim(
                    cb.signature, cb._binst_graph, inputs,
                    random_handler=self._random_handler, audit=self.audit,
                    trail=self.trail + (str(bloq),),
                )
                output = sub.simulate()
                self._update(bi, output, sub.phase)
            else:
                self.audit["leaf_counts"][type(bloq).__name__] += 1
                self._update(bi, output, bloq.basis_state_phase(**inputs))
        except Exception as exc:
            if self.audit["failure"] is None:
                self.audit["failure"] = {
                    "type": type(exc).__name__, "message": str(exc),
                    "bloq": str(bloq), "inputs_raw": plain(inputs),
                    "path": list(self.trail),
                }
            raise
        return self


def deep_case(name, curve, first, second, n=4, window=1):
    print("Expanding arithmetic", name, flush=True)
    cb = ECAdd(n, curve.p, window).decompose_bloq()
    sim = DeepSim.from_cbloq(cb, encode(curve, first, second, n), rng=np.random.default_rng(0))
    result = {"name": name, "n": n, "window_size": window}
    try:
        output = sim.simulate()
        result.update(
            status="pass" if output == expected_regs(curve, first, second, n) else "wrong_output",
            output=decode(curve, n, output),
            phase_real=float(np.real(sim.phase)), phase_imag=float(np.imag(sim.phase)),
        )
    except Exception as exc:
        result.update(status="error", error=sim.audit["failure"] or {"type": type(exc).__name__, "message": str(exc)})
    result["leaf_counts"] = dict(sim.audit["leaf_counts"])
    result["expanded_counts"] = dict(sim.audit["expanded_counts"])
    print("deep", name, result["status"], result.get("error", ""), flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exhaustive", action="store_true")
    parser.add_argument("--matrix", action="store_true", help="Vary bitsize and multiplication window for A-D")
    parser.add_argument("--deep", action="store_true", help="Also expand arithmetic subbloqs")
    parser.add_argument("--output", default=str(Path(__file__).with_name("ecadd_results.json")))
    args = parser.parse_args()
    results = {"environment": environment(), "cases": [], "exhaustive": [], "parameter_matrix": [], "deep_cases": []}
    cases = [
        ("A_ctrl_y_opposites_different_x", E7, (1, 2), (2, 5)),
        ("B_equal_slopes_Q_is_minus_2P", E7, (1, 2), (6, 4)),
        ("C_zero_tangent_inverse_pair", E5, (1, 2), (1, 3)),
        ("D_zero_tangent_doubling", E5, (1, 2), (1, 2)),
        ("control_regular", E7, (1, 2), (3, 3)),
        ("control_doubling", E7, (1, 2), (1, 2)),
        ("control_inverse", E7, (1, 2), (1, 5)),
        ("control_right_infinity", E7, (1, 2), None),
        ("control_left_infinity", E7, None, (1, 2)),
        ("control_both_infinity", E7, None, None),
    ]
    for case in cases:
        results["cases"].append(named_case(*case))
        Path(args.output).write_text(json.dumps(plain(results), indent=2, ensure_ascii=False) + "\n")
    if args.exhaustive:
        for curve, n in ((E7, 4), (E5, 4), (E17, 6)):
            results["exhaustive"].append(exhaustive(curve, n, 1))
            Path(args.output).write_text(json.dumps(plain(results), indent=2, ensure_ascii=False) + "\n")
    if args.matrix:
        for n, window in ((4, 2), (4, 4), (8, 1), (8, 2), (8, 4), (8, 8)):
            for case in cases[:4]:
                results["parameter_matrix"].append(named_case(*case, n=n, window=window))
            Path(args.output).write_text(json.dumps(plain(results), indent=2, ensure_ascii=False) + "\n")
    if args.deep:
        for case in cases[:4] + cases[4:6]:
            results["deep_cases"].append(deep_case(*case))
            Path(args.output).write_text(json.dumps(plain(results), indent=2, ensure_ascii=False) + "\n")
    print("Saved", Path(args.output).resolve(), flush=True)


if __name__ == "__main__":
    main()
