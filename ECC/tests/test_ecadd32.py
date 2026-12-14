"""Regressions for segmented execution, paired hashes, and the exact inverse."""
from pathlib import Path
import tempfile
import unittest

from ecadd32_bloqs import FixedKaliski, TrajectoryPlanner
from ecadd32_circuit import final_point, reference_tables
from semantic_ecadd import case_values, failure_upper
from common.curve import G, P256, add, mul
from tests.simulation import execute
from tests.test_semantic_ecadd import clean, compiled
import _semantic_native as native
import kickmix as km
from qualtran import BloqBuilder, QMontgomeryUInt, Register, Signature
from qualtran.bloqs.arithmetic import Xor
from qualtran.bloqs.cryptography.ecc import ECAdd


class TrajectoryTest(unittest.TestCase):
    def test_actual_lookup_and_split_execution(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'lookup.kmb'
            native.expand_lookup(bytes((9, 47, 128, 255)), [8, 9], list(range(8)), 12, str(path))
            lookup = km.Circuit.from_file(str(path))
        # Flip a live lookup bit before XOR unlookup. That bit must survive;
        # the HMR in the fragment also exercises a continuous measurement RNG.
        inject = km.Circuit('X q0\nHMR q0 b7')
        tail = km.Circuit('X q1')
        for stream in ((lookup, inject, lookup, tail), (lookup+inject+lookup+tail,)):
            sim = km.Simulator(batch_size=64, seed=2718)
            sim.write_across_shots(km.q(8), 0xaaaaaaaaaaaaaaaa)
            sim.write_across_shots(km.q(9), 0xcccccccccccccccc)
            sim.do(stream[0])
            if len(stream) > 1:
                points = [sim.read_within_shot([km.q(i) for i in reversed(range(8))], j, out=int) for j in range(4)]
                self.assertEqual(points, [9, 47, 128, 255])
            for part in stream[1:]:
                sim.do(part)
            result = (sim.read_across_shots([km.q(i) for i in range(14)], out=int),
                      list(sim.read_phase_flipped_across_shots()))
            if len(stream)>1:
                split = result
                self.assertTrue(any(result[1]))
                self.assertEqual(result[0][1], (1<<64)-1)
            else:
                self.assertEqual(result, split)

    def test_new_arithmetic_and_hash_pairing(self):
        n, p = 8, 229
        bloq = ECAdd(n, p, 2)
        planner = TrajectoryPlanner(n)
        root = planner.compile(bloq)
        sizes = {r.name: r.bitsize for r in bloq.signature}
        points = [(x, y) for x in range(p) for y in range(1, p) if (y*y-x*x*x-7) % p == 0]
        first, second = next((a, b) for a in points for b in points if a[0]!=b[0] and (a[1]+b[1]) % p == 0)
        cases = [(first, second), (first, first), (first, None), (None, first), (None, None),
                 (first, (first[0], -first[1] % p))]
        double = add(first, first, p)
        cases.append((first, (double[0], -double[1] % p)))
        values = [case_values(a, b, n, p) for a, b in cases]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'core.kmb'
            exact = native.expand(planner.programs, root, 0, 0, n, str(path), sizes, sizes)
            circuit = km.Circuit.from_file(str(path))
            actual, phase, sim = execute(circuit, exact, values)
            expected = [tuple(v*2**n % p for v in add(a, b, p) or (0, 0)) for a, b in cases]
            self.assertEqual([(row['x'], row['y']) for row in actual], expected)
            clean(self, circuit, exact, sim, phase)
            near = native.expand(planner.programs, root, 6, 5, n, str(path), sizes, sizes)
        self.assertGreater(near['replaced_sites'], near['unique_hashes'])

    def test_fixed_kaliski_value_and_adjoint(self):
        for p in (3, 5, 7, 13, 31, 251, P256):
            with self.subTest(mod=p):
                n = p.bit_length()
                inverse = FixedKaliski(n, p)
                dtype = QMontgomeryUInt(n, p)
                bb, s = BloqBuilder.from_signature(Signature([Register(q, dtype) for q in ('x', 'result')]))
                value, junk = bb.add(inverse, x=s['x'])
                value, result = bb.add(Xor(dtype), x=value, y=s['result'])
                x = bb.add(inverse.adjoint(), x=value, junk=junk)
                circuit, meta = compiled(bb.finalize(x=x, result=result), threshold=256)
                inputs = list(range(p)) if p < 256 else [0, 1, 2, p-1, p-2, 2**128+7]
                actual, phase, sim = execute(circuit, meta, [dict(x=x, result=0) for x in inputs])
                want = [dict(x=x, result=pow(x, -1, p)*pow(2, 2*n, p)%p if x else 0) for x in inputs]
                self.assertEqual(actual, want)
                clean(self, circuit, meta, sim, phase)

    def test_reference_and_confirm_cutoff(self):
        q = mul(17, G)
        tables = reference_tables(q)
        for a, b in ((0, 0), (17, 1), (2**256-1, 2**256-2), (2**17+1, 2**63+15)):
            self.assertEqual(final_point(a, b, tables), add(mul(a), mul(b, q)))
        self.assertLessEqual(failure_upper(3, 102400, 2.0**-128), .001)
        self.assertGreater(failure_upper(4, 102400, 2.0**-128), .001)
