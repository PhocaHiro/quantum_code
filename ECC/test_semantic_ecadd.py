"""Checks for the semantic wide-predicate exporter and 256-bit carry handling."""
from pathlib import Path
import random
import tempfile
import unittest

from semantic_ecadd import MontgomeryWithCarry,SemanticPlanner,choose_k,failure_upper,P256
from test_kickmix_ecadd import execute
import _semantic_native as native
import kickmix as km
import numpy as np
from qualtran import BloqBuilder,CtrlSpec,QBit,QUInt,Register,Signature
from qualtran.bloqs.arithmetic import Xor
from qualtran.bloqs.basic_gates import CNOT,Toffoli
from qualtran.bloqs.mcmt import MultiAnd


def compiled(bloq,k=0,seed=0,threshold=3):
    planner=SemanticPlanner(threshold);root=planner.compile(bloq)
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/"gate.kmb"
        meta=native.expand(planner.programs,root,k,seed,threshold,str(path),
            {r.name:int(r.total_bits()) for r in bloq.signature.lefts()},
            {r.name:int(r.total_bits()) for r in bloq.signature.rights()})
        return km.Circuit.from_file(str(path)),meta


def clean(test,c,meta,sim,phases):
    test.assertFalse(phases.any())
    external={q for qs in meta["outputs"].values() for q in qs}
    scratch=[km.q(q) for q in range(c.num_qubits) if q not in external]
    if scratch:test.assertFalse(sim.read_across_shots(scratch).any())


class SemanticTest(unittest.TestCase):
    def test_failure_confidence_bound(self):
        self.assertAlmostEqual(failure_upper(1,2,.05),.95**.5)
        self.assertAlmostEqual(failure_upper(0,102400,2.0**-128),0.0008660587301657926)
        self.assertGreater(failure_upper(1,102400,2.0**-128),failure_upper(0,102400,2.0**-128))

    def test_preselected_k(self):
        self.assertEqual(choose_k(18,16,1e-3),21)
        for sites in (18,2070,10000):
            k=choose_k(sites,16,1e-3)
            self.assertLess(4*sites*16*2.0**-k,1e-3)
            self.assertGreaterEqual(4*sites*16*2.0**-(k-1),1e-3)

    def test_ordinary_toffoli_is_exact(self):
        c,meta=compiled(Toffoli(),k=1)
        vals=[dict(ctrl=x,target=t) for x in range(4) for t in (0,1)]
        out,phases,sim=execute(c,meta,vals)
        self.assertEqual(out,[v|dict(target=v["target"]^(v["ctrl"]==3)) for v in vals])
        self.assertEqual(meta["replaced_sites"],0)
        clean(self,c,meta,sim,phases)

    def test_multiand_pair_uses_one_hash_and_preserves_phase(self):
        for cvs in ((0,)*4,(1,)*4,(1,0,1,0)):
            bb,s=BloqBuilder.from_signature(Signature([Register("ctrl",QBit(),shape=(4,)),Register("t",QBit())]))
            ctrl,junk,flag=bb.add(MultiAnd(cvs),ctrl=s["ctrl"])
            flag,t=bb.add(CNOT(),ctrl=flag,target=s["t"])
            ctrl=bb.add(MultiAnd(cvs).adjoint(),ctrl=ctrl,junk=junk,target=flag)
            bloq=bb.finalize(ctrl=ctrl,t=t)
            for k in (0,2,64):
                c,meta=compiled(bloq,k=k,seed=33)
                vals=[dict(ctrl=x,t=t) for x in range(16) for t in (0,1)]
                out,phases,sim=execute(c,meta,vals)
                clean(self,c,meta,sim,phases)
                match=sum(v<<(3-j) for j,v in enumerate(cvs))
                if k in (0,64):self.assertEqual(out,[v|dict(t=v["t"]^(v["ctrl"]==match)) for v in vals])
                self.assertEqual(out[match*2]["t"],1)
                self.assertEqual(meta["replaced_sites"],int(k!=0))

    def test_controlled_block(self):
        for k in (0,2,64):
            bloq=Xor(QUInt(3)).controlled(CtrlSpec(qdtypes=QUInt(4),cvs=5))
            c,meta=compiled(bloq,k=k,seed=99)
            vals=[dict(ctrl=a,x=x,y=y) for a in range(16) for x in range(8) for y in range(8)]
            out,phases,sim=execute(c,meta,vals)
            clean(self,c,meta,sim,phases)
            if k in (0,64):self.assertEqual(out,[v|dict(y=v["y"]^(v["x"] if v["ctrl"]==5 else 0)) for v in vals])
            self.assertEqual(meta["replaced_sites"],int(k!=0))

    def check_multiplier(self,n,w,p,vals,roundtrip=False):
        mm=MontgomeryWithCarry(n,w,p)
        if roundtrip:
            bb,s=BloqBuilder.from_signature(Signature([Register("x",QUInt(n)),Register("y",QUInt(n)),Register("z",QUInt(n))]))
            d=bb.add_d(mm,x=s["x"],y=s["y"])
            d["target"],z=bb.add(Xor(QUInt(n)),x=d["target"],y=s["z"])
            d=bb.add_d(mm.adjoint(),**d)
            bloq=bb.finalize(**d,z=z)
            vals=[v|dict(z=0) for v in vals]
        else:bloq=mm
        c,meta=compiled(bloq,threshold=n)
        out,phases,sim=execute(c,meta,vals)
        inverse=pow(2**n,-1,p)
        for v,actual in zip(vals,out):
            expected=v["x"]*v["y"]*inverse%p
            self.assertEqual(actual["z" if roundtrip else "target"],expected)
            self.assertEqual((actual["x"],actual["y"]),(v["x"],v["y"]))
        clean(self,c,meta,sim,phases)

    def test_full_width_montgomery_exhaustive_small(self):
        self.check_multiplier(8,2,251,[dict(x=x,y=y) for x in range(251) for y in range(251)])

    def test_full_width_montgomery_roundtrip_and_secp256k1(self):
        rng=random.Random(42)
        for n,w,p in ((8,2,251),(256,4,P256)):
            vals=[dict(x=x,y=y) for x in (0,1,p-1,p-2) for y in (0,1,p-1,p-2)]
            vals += [dict(x=rng.randrange(p),y=rng.randrange(p)) for _ in range(128)]
            self.check_multiplier(n,w,p,vals,roundtrip=True)


if __name__=="__main__":unittest.main()
