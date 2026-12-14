"""Export-only circuit adaptations for the 32-window experiment."""
from functools import cached_property
from types import FunctionType

import attrs
import numpy as np
from qualtran import Bloq, BloqBuilder, QAny, QBit, QMontgomeryUInt, Register, Side, Signature
from qualtran.bloqs.arithmetic import Equals, XorK
from qualtran.bloqs.basic_gates import CNOT, XGate
from qualtran.bloqs.cryptography.ecc.ec_add import _ECAddStepOne, _ECAddStepSix
from qualtran.bloqs.mcmt import MultiControlX
from qualtran.bloqs.mod_arithmetic import CModNeg, ModNeg
from qualtran.bloqs.mod_arithmetic.mod_division import (
    _KaliskiIterationStep2, _KaliskiIterationStep3, _KaliskiIterationStep4,
    _KaliskiIterationStep5, _KaliskiIterationStep6,
)

from semantic_ecadd import MontgomeryWithCarry, SemanticPlanner


def toggle(bb, controls, target, cvs=None):
    return bb.add(MultiControlX(cvs=cvs or [0] * len(controls)), controls=controls, target=target)


def point_zero(bb, dtype, x, y, flag):
    bits, flag = toggle(bb, np.concatenate([bb.split(x), bb.split(y)]), flag)
    xs, ys = np.split(bits, 2)
    return bb.join(xs, dtype), bb.join(ys, dtype), flag


@attrs.frozen
class PointZero(Bloq):
    """Infinity predicate with the identifier of its Step 6 cleanup."""
    n: int
    scope: int

    @cached_property
    def signature(self):
        return Signature.build_from_dtypes(a=QMontgomeryUInt(self.n), b=QMontgomeryUInt(self.n), f=QBit())

    def build_composite_bloq(self, bb, a, b, f):
        a, b, f = point_zero(bb, QMontgomeryUInt(self.n), a, b, f)
        return dict(a=a, b=b, f=f)


def corrected_step_one(bloq):
    bb, s = BloqBuilder.from_signature(bloq.signature)
    a, b, x, y = (s[key] for key in ('a', 'b', 'x', 'y'))
    dtype = QMontgomeryUInt(bloq.n)
    equal = Equals(dtype)
    neg = ModNeg(dtype, mod=bloq.mod)
    a, x, f1 = bb.add(equal, x=a, y=x, target=bb.allocate())
    a, b, f3 = bb.add(PointZero(bloq.n, 3), a=a, b=b, f=bb.allocate())
    x, y, f4 = bb.add(PointZero(bloq.n, 5), a=x, b=y, f=bb.allocate())

    # On finite inputs f2 means the actual inverse point. For either infinity
    # keep the old y test, which Step 6 uses to clean the zero-coordinate cases.
    enable = bb.add(XGate(), q=bb.allocate())
    (f1, f3, f4), enable = toggle(bb, [f1, f3, f4], enable)
    y = bb.add(neg, x=y)
    enable, b, y, f2 = bb.add(equal.controlled(), ctrl=enable, x=b, y=y, target=bb.allocate())
    y = bb.add(neg, x=y)
    (f1, f3, f4), enable = toggle(bb, [f1, f3, f4], enable)
    bb.free(bb.add(XGate(), q=enable))
    (f2, f3, f4), ctrl = toggle(bb, [f2, f3, f4], bb.allocate())
    return bb.finalize(f1=f1, f2=f2, f3=f3, f4=f4, ctrl=ctrl, a=a, b=b, x=x, y=y)


@attrs.frozen
class FixedKaliski(Bloq):
    """Exact inverse using 2n updates and one input-zero test."""
    bitsize: int
    mod: int
    uncompute: bool = False

    @cached_property
    def signature(self):
        return Signature([Register('x', QMontgomeryUInt(self.bitsize, self.mod)),
                          Register('junk', QAny(2 * self.bitsize + 1),
                                   side=Side.LEFT if self.uncompute else Side.RIGHT)])

    def adjoint(self):
        return attrs.evolve(self, uncompute=not self.uncompute)

    def build_composite_bloq(self, bb, **soqs):
        if self.uncompute:
            return bb.add_d(self.adjoint().decompose_bloq().adjoint(), **soqs)
        n, p = self.bitsize, self.mod
        dtype = QMontgomeryUInt(n)
        x, = soqs.values()
        bits, zero = toggle(bb, bb.split(x), bb.allocate())
        # Run the nonzero recurrence on 1 for the zero branch. This numerical
        # 1 is the raw register value, before Montgomery interpretation.
        zero, bits[-1] = bb.add(CNOT(), ctrl=zero, target=bits[-1])
        state = dict(u=bb.add(XorK(dtype, p), x=bb.allocate(dtype=dtype)), v=bb.join(bits, dtype),
                     r=bb.allocate(dtype=dtype), s=bb.add(XorK(dtype, 1), x=bb.allocate(dtype=dtype)),
                     f=bb.add(XGate(), q=bb.allocate()), a=bb.allocate(), b=bb.allocate())
        steps = (_KaliskiIterationStep2(n), _KaliskiIterationStep3(n), _KaliskiIterationStep4(n),
                 _KaliskiIterationStep5(n), _KaliskiIterationStep6(n, p))
        # Cache a single iteration as a bloq so the native planner stays hierarchical.
        iteration = fixed_iteration(steps)
        history = []
        for _ in range(2 * n):
            state = bb.add_d(iteration, **state, m=bb.allocate())
            history.append(state.pop('m'))
        bb.free(bb.add(XorK(dtype, 1), x=state['u']))
        bb.free(bb.add(XorK(dtype, p), x=state['s']))
        for key in ('v', 'a', 'b'):
            bb.free(state[key])
        bb.free(bb.add(XGate(), q=state['f']))
        x = inverse_negate(bb, dtype, p, state['r'])
        bits = bb.split(x)
        correction = pow(2, 2 * n, p)
        for i in range(n):
            if correction >> i & 1:
                zero, bits[-1-i] = bb.add(CNOT(), ctrl=zero, target=bits[-1-i])
        return dict(x=bb.join(bits, dtype), junk=bb.join(np.array([*history, zero]), QAny(2 * n + 1)))


def inverse_negate(bb, dtype, mod, reg):
    if mod + 1 < 2**dtype.bitsize:
        return bb.add(ModNeg(dtype, mod=mod), x=reg)
    # For a Mersenne modulus p, p-x is the bitwise complement. Preserve 0
    # without passing the out-of-width constant p+1 to Qualtran's AddK.
    bits = bb.split(reg)
    zero = bb.add(XGate(), q=bb.allocate())
    bits, nonzero = toggle(bb, bits, zero)
    for i, bit in enumerate(bits):
        nonzero, bits[i] = bb.add(CNOT(), ctrl=nonzero, target=bit)
    bits, nonzero = toggle(bb, bits, nonzero)
    bb.free(bb.add(XGate(), q=nonzero))
    return bb.join(bits, dtype)


def fixed_iteration(steps):
    registers = {r.name: r for step in steps for r in step.signature}
    bb, state = BloqBuilder.from_signature(Signature(list(registers.values())))
    for step in steps:
        state.update(bb.add_d(step, **{r.name: state[r.name] for r in step.signature.lefts()}))
    return bb.finalize(**state)


class TrajectoryPlanner(SemanticPlanner):
    def __init__(self, threshold=256, *, fixed_inverse=False):
        super().__init__(threshold)
        self.fixed_inverse = fixed_inverse

    def decomposition(self, bloq):
        if isinstance(bloq, _ECAddStepOne):
            return corrected_step_one(bloq)
        if self.fixed_inverse and type(bloq).__name__ in ('_ECAddStepTwo', '_ECAddStepFive'):
            method = type(bloq).build_composite_bloq
            adapted = FunctionType(method.__code__, dict(method.__globals__,
                DirtyOutOfPlaceMontgomeryModMul=MontgomeryWithCarry, KaliskiModInverse=FixedKaliski))
            bb, soqs = BloqBuilder.from_signature(bloq.signature)
            return bb.finalize(**adapted(bloq, bb, **soqs))
        return super().decomposition(bloq)

    def compile(self, bloq):
        index = super().compile(bloq)
        program = self.programs[index]
        if program.get('scopes_added'):
            return index
        name = type(bloq).__name__
        if name == 'KaliskiModInverse' and not self.fixed_inverse:
            program['hash_scope'] = -1 if bloq.uncompute else 1
        if name == '_ECAddStepTwo':
            self.match_calls(program, 'equals', 2)
        subbloq = bloq.subbloq if name == 'Adjoint' else bloq
        if isinstance(subbloq, (ModNeg, CModNeg)) and subbloq.dtype.bitsize >= self.threshold:
            self.match_calls(program, 'mcx', 4)
        if isinstance(bloq, PointZero):
            program['hash_scope'] = bloq.scope
        if isinstance(bloq, _ECAddStepSix):
            calls = [call for call in program['ops'] if self.programs[call[0]]['kind'] == 'mcx'
                     and len(self.programs[call[0]]['data']) == 2 * bloq.n]
            equals = [call for call in program['ops'] if self.programs[call[0]]['kind'] == 'equals'
                      and self.programs[call[0]]['nin'] == 4 * bloq.n + 1]
            if len(calls) != 1 or len(equals) != 1:
                raise ValueError('Unexpected point-infinity gate layout')
            self.scope_call(calls[0], -3)
            self.scope_call(equals[0], -5)
        program['scopes_added'] = True
        return index

    def scope_call(self, call, scope):
        program = dict(self.programs[call[0]], hash_scope=scope)
        call[0] = len(self.programs)
        self.programs.append(program)

    def match_calls(self, program, kind, scope):
        calls = [call for call in program['ops'] if self.programs[call[0]]['kind'] == kind]
        if len(calls) != 2:
            raise ValueError(f'Unexpected number of {kind} gates in {program["name"]}')
        self.scope_call(calls[0], scope)
        self.scope_call(calls[1], -scope)
