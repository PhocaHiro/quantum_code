"""Small exhaustive checks of the compiler, hashes, phase correction and byte order."""
import itertools
from pathlib import Path
import tempfile
import unittest

from kickmix_ecadd import Planner,correct_montgomery_reduction
import _kickmix_native as native
import kickmix as km
from qualtran import BloqBuilder, QBit, Register, Signature
from qualtran.bloqs.mcmt import And, MultiControlX
from qualtran.bloqs.arithmetic import Equals
from qualtran import QUInt
from qualtran.bloqs.data_loading.qroam_clean import QROAMClean
from qualtran.bloqs.mod_arithmetic.mod_multiplication import SingleWindowModMul,DirtyOutOfPlaceMontgomeryModMul
from qualtran.bloqs.basic_gates import XGate
import numpy as np


def compiled(bloq, k=0, seed=0):
    planner=Planner();root=planner.compile(bloq)
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/"gate.kmb"
        manifest=native.expand(planner.programs,root,k,seed,2,str(path),
            {r.name:int(r.total_bits()) for r in bloq.signature.lefts()},
            {r.name:int(r.total_bits()) for r in bloq.signature.rights()})
        return km.Circuit.from_file(str(path)),manifest


def execute(circuit,manifest,values):
    sim=km.Simulator(batch_size=len(values),seed=1234)
    for j,vals in enumerate(values):
        for reg,value in vals.items():
            sim.write_within_shot([km.q(q) for q in manifest["inputs"][reg][::-1]],j,value)
    sim.do(circuit)
    results=[{reg:int(sim.read_within_shot([km.q(q) for q in qs[::-1]],j,out=int))
             for reg,qs in manifest["outputs"].items()} for j in range(len(values))]
    return results,sim.read_phase_flipped_across_shots(),sim


class CompilerTest(unittest.TestCase):
    def test_or_via_de_morgan(self):
        sig=Signature([Register("controls",QBit(),shape=(3,)),Register("target",QBit())])
        bb,s=BloqBuilder.from_signature(sig)
        target=bb.add(XGate(),q=s["target"])
        controls,target=bb.add(MultiControlX(cvs=(0,)*3),controls=s["controls"],target=target)
        c,meta=compiled(bb.finalize(controls=controls,target=target),k=64)
        vals=[dict(controls=x,target=t) for x in range(8) for t in (0,1)]
        out,phases,_=execute(c,meta,vals)
        self.assertEqual(out,[v|dict(target=v["target"]^(v["controls"]!=0)) for v in vals])
        self.assertFalse(phases.any())

    def test_montgomery_reduction_sign_correction(self):
        n,w,mod=8,2,127
        bloq=DirtyOutOfPlaceMontgomeryModMul(n,w,mod)
        planner=Planner();root=planner.compile(bloq);planner.compile(bloq.adjoint())
        correct_montgomery_reduction(planner,n,mod)
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"corrected.kmb"
            meta=native.expand(planner.programs,root,0,0,2,str(path),
                {r.name:int(r.total_bits()) for r in bloq.signature.lefts()},
                {r.name:int(r.total_bits()) for r in bloq.signature.rights()})
            c=km.Circuit.from_file(str(path))
        vals=[dict(x=x,y=y) for x in range(100,127) for y in range(100,127)]
        out,phases,_=execute(c,meta,vals)
        self.assertTrue(any(v["reduced"] for v in out))
        for v,actual in zip(vals,out):
            self.assertEqual(actual["target"],v["x"]*v["y"]*pow(2**n,-1,mod)%mod)
        self.assertFalse(phases.any())

    def test_large_qrom_phase_uncompute(self):
        qrom=QROAMClean([np.array([0,2**65+13,2**66-7,17],dtype=object)],
                         selection_bitsizes=(2,),target_bitsizes=(67,),log_block_sizes=(0,))
        bb,s=BloqBuilder.from_signature(Signature([Register("selection",QUInt(2))]))
        sel,t=bb.add(qrom,selection=s["selection"])
        sel=bb.add(qrom.adjoint(),selection=sel,target0_=t)
        c,meta=compiled(bb.finalize(selection=sel))
        vals=[dict(selection=j%4) for j in range(128)]
        out,phases,_=execute(c,meta,vals)
        self.assertEqual(out,vals)
        self.assertFalse(phases.any())

    def test_large_montgomery_window_table(self):
        n,w,mod=68,4,2**64-59
        bloq=SingleWindowModMul(window_size=w,bitsize=n,mod=mod)
        c,meta=compiled(bloq)
        vals=[dict(x=x,y=mod//3,target=0,qrom_index=0) for x in range(16)]
        out,phases,_=execute(c,meta,vals)
        inv=pow(mod,2**(w-1)-1,2**w)
        expected=[]
        for v in vals:
            bits=[(v["x"]>>(w-1-i))&1 for i in range(w)]
            t=sum(bit*v["y"]*2**i for i,bit in enumerate(bits))
            idx=t%(2**w)
            expected.append(v|dict(target=(t+((-idx*inv)%(2**w))*mod)>>w,qrom_index=idx))
        self.assertEqual(out,expected)
        self.assertFalse(phases.any())

    def test_exact_mcx_polarities_and_work_cleanup(self):
        for m in (2,3,5):
            for cvs in ((1,)*m,(0,)*m,tuple(j%2 for j in range(m))):
                c,meta=compiled(MultiControlX(cvs=cvs))
                values=[dict(controls=x,target=t) for x in range(2**m) for t in (0,1)]
                out,phases,sim=execute(c,meta,values)
                pattern=sum(v<<(m-1-j) for j,v in enumerate(cvs))
                self.assertEqual(out,[v|dict(target=v["target"]^(v["controls"]==pattern)) for v in values])
                self.assertFalse(phases.any())
                external={q for qs in meta["outputs"].values() for q in qs}
                for q in set(range(c.num_qubits))-external:
                    self.assertFalse(sim.read_across_shots(km.q(q)).any())

    def test_and_measurement_uncompute_all_polarities(self):
        for cv in itertools.product((0,1),repeat=2):
            bb,s=BloqBuilder.from_signature(Signature([Register("ctrl",QBit(),shape=(2,))]))
            ctrl,target=bb.add(And(*cv),ctrl=s["ctrl"])
            ctrl=bb.add(And(*cv,uncompute=True),ctrl=ctrl,target=target)
            bloq=bb.finalize(ctrl=ctrl)
            c,meta=compiled(bloq)
            vals=[dict(ctrl=j) for j in range(4)]
            out,phases,_=execute(c,meta,vals)
            self.assertEqual(out,vals)
            self.assertFalse(phases.any())

    def test_equals_endianness(self):
        c,meta=compiled(Equals(QUInt(3)))
        vals=[dict(x=x,y=y,target=t) for x in range(8) for y in range(8) for t in (0,1)]
        out,phases,_=execute(c,meta,vals)
        self.assertEqual(out,[v|dict(target=v["target"]^(v["x"]==v["y"])) for v in vals])
        self.assertFalse(phases.any())

    def test_random_hash_distribution_and_one_sided_error(self):
        failures=0
        for seed in range(256):
            c,meta=compiled(MultiControlX(cvs=(1,)*4),k=2,seed=seed)
            vals=[dict(controls=0,target=0),dict(controls=15,target=0)]
            out,phases,sim=execute(c,meta,vals)
            failures+=out[0]["target"]
            self.assertEqual(out[1]["target"],1)
            self.assertFalse(phases.any())
            sim.do(c)
            for shot in range(2):
                target=[km.q(q) for q in meta["outputs"]["target"]]
                self.assertEqual(int(sim.read_within_shot(target,shot,out=int)),0)
        self.assertGreater(failures,40)
        self.assertLess(failures,90)

    def test_full_rank_hash_simplifies_without_changing_gate(self):
        c,meta=compiled(MultiControlX(cvs=(1,)*5),k=64,seed=0)
        vals=[dict(controls=x,target=0) for x in range(32)]
        out,phases,_=execute(c,meta,vals)
        self.assertEqual([r["target"] for r in out],[int(j==31) for j in range(32)])
        self.assertFalse(phases.any())
        self.assertEqual(meta["replaced_sites"],1)


if __name__=="__main__": unittest.main()
