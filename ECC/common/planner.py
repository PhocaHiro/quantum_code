"""Qualtran decomposition shared by the current and previous exporters."""
from collections import Counter

import numpy as np
from qualtran import LeftDangle


class Planner:
    """Cache each distinct Bloq once; never call arithmetic classical shortcuts."""

    def __init__(self):
        self.programs = []
        self.cache = {}
        self.names = Counter()

    def compile(self, bloq):
        if bloq in self.cache:
            return self.cache[bloq]
        index = len(self.programs)
        self.cache[bloq] = index
        self.programs.append(None)
        self.names[type(bloq).__name__] += 1
        lefts, rights = list(bloq.signature.lefts()), list(bloq.signature.rights())
        nin = sum(int(r.total_bits()) for r in lefts)
        nout = sum(int(r.total_bits()) for r in rights)
        p = dict(name=str(bloq), nin=nin, nout=nout, kind="", data=[], ops=[], outputs=[], slots=nin)
        name = type(bloq).__name__
        if name in ("Split", "Join", "Cast", "Partition", "Split2", "Join2", "Identity"):
            p["kind"] = "identity"
        elif name in ("Allocate", "ZeroState", "OneState", "IntState"):
            if getattr(bloq, "dirty", False):
                raise NotImplementedError("Dirty allocation needs an explicit borrowed input")
            p["kind"] = "alloc"
            value = int(getattr(bloq, "val", 1 if name == "OneState" else 0))
            p["data"] = [int(x) for x in f"{value:0{nout}b}"]
        elif name in ("Free", "ZeroEffect", "OneEffect", "IntEffect"):
            if getattr(bloq, "dirty", False):
                raise NotImplementedError("Dirty Free requires explicit borrowed-wire validation")
            p["kind"] = "free"
            value = int(getattr(bloq, "val", 1 if name == "OneEffect" else 0))
            p["data"] = [int(x) for x in f"{value:0{nin}b}"]
        elif name in ("XGate", "CNOT", "Toffoli", "ZGate", "CZ", "Swap", "TwoBitSwap", "TwoBitCSwap", "CSwap", "MultiTargetCNOT"):
            p["kind"] = {"XGate":"x", "CNOT":"cx", "Toffoli":"mcx", "ZGate":"z", "CZ":"cz", "Swap":"swap", "TwoBitSwap":"swap", "TwoBitCSwap":"cswap", "CSwap":"cswap", "MultiTargetCNOT":"fanout"}[name]
            if name == "Toffoli":
                p["data"] = [1, 1]
        elif name == "And":
            p["kind"] = "and_del" if bloq.uncompute else "and_init"
            p["data"] = [int(bloq.cv1), int(bloq.cv2)]
        elif name == "MultiControlX":
            p["kind"] = "mcx"
            p["data"] = list(map(int, bloq.concrete_cvs))
        elif name in ("Equals", "EqualsAConstant"):
            p["kind"] = "equals" if name == "Equals" else "equals_const"
            if name == "EqualsAConstant":
                p["data"] = list(map(int, bloq.dtype.to_bits(bloq.val)))
        elif name == "QROAMCleanAdjoint":
            # Upstream only supplies a cost model here, not an executable circuit.
            # Supply explicit X measurements + a phase lookup; never erase data silently.
            p["kind"] = "qrom_del"
            nsel = sum(int(r.total_bits()) for r in bloq.selection_registers)
            nctrl = sum(int(r.total_bits()) for r in bloq.control_registers)
            if len(bloq.selection_registers) != 1 or nctrl:
                raise NotImplementedError("Only uncontrolled one-dimensional QROAM is used here")
            rows = []
            for row in range(bloq.data_shape[0]):
                bits = []
                for data, reg in zip(bloq.data, bloq.target_registers):
                    for val in np.asarray(data[row]).flat:
                        bits.extend(map(int, reg.dtype.to_bits(int(val))))
                rows.append(bits)
            p["data"] = [nsel, len(rows), *[v for row in rows for v in row]]
        else:
            p["kind"] = "composite"
            try:
                cb = self.decomposition(bloq)
            except Exception as exc:
                raise RuntimeError(f"Cannot compile {type(bloq).__name__}: {bloq!r}") from exc
            assigned = {}
            slot = 0
            for reg in lefts:
                for idx in reg.all_idxs():
                    from qualtran import Soquet
                    assigned[Soquet(LeftDangle, reg, idx)] = list(range(slot, slot + int(reg.bitsize)))
                    slot += int(reg.bitsize)
            for bi, incoming, _ in cb.iter_bloqnections():
                sources = {c.right: assigned[c.left] for c in incoming}
                args = []
                for reg in bi.bloq.signature.lefts():
                    for idx in reg.all_idxs():
                        from qualtran import Soquet
                        args.extend(sources[Soquet(bi, reg, idx)])
                child = self.compile(bi.bloq)
                outs = []
                for reg in bi.bloq.signature.rights():
                    for idx in reg.all_idxs():
                        from qualtran import Soquet
                        assigned[Soquet(bi, reg, idx)] = list(range(slot, slot + int(reg.bitsize)))
                        outs.extend(assigned[Soquet(bi, reg, idx)])
                        slot += int(reg.bitsize)
                p["ops"].append([child, args, outs])
            from qualtran import RightDangle, Soquet
            from qualtran._infra.composite_bloq import _binst_to_cxns
            if nout:
                incoming, _ = _binst_to_cxns(RightDangle, binst_graph=cb._binst_graph)
                final = {c.right: assigned[c.left] for c in incoming}
                p["outputs"] = [s for reg in rights for idx in reg.all_idxs() for s in final[Soquet(RightDangle, reg, idx)]]
            p["slots"] = slot
        self.programs[index] = p
        return index

    @staticmethod
    def decomposition(bloq):
        # Upstream QROAM batching uses numpy int64, which overflows on 256-bit
        # constants. With block size 1 it is exactly the ordinary QROM, with
        # freshly allocated targets. Avoid that batching conversion only.
        name=type(bloq).__name__
        if name=="CompositeBloq":
            return bloq
        if name=="Adjoint":
            return Planner.decomposition(bloq.subbloq).adjoint()
        if name=="SingleWindowModMul" and int(bloq.mod)>=2**63:
            # Use the original circuit-building method with its integer table
            # evaluated in Python arbitrary precision instead of numpy int64.
            from qualtran import BloqBuilder
            from qualtran.bloqs.data_loading.qroam_clean import QROAMClean
            w=int(bloq.window_size); size=2**w
            inv=pow(int(bloq.mod),2**(w-1)-1,size)
            table=np.array([((-j*inv)%size)*int(bloq.mod) for j in range(size)],dtype=object)
            qrom=QROAMClean([table],selection_bitsizes=(w,),target_bitsizes=(w+int(bloq.bitsize),))
            class View:
                def __getattr__(self,key):
                    return qrom if key=="qrom" else getattr(bloq,key)
            bb,soqs=BloqBuilder.from_signature(bloq.signature)
            return bb.finalize(**type(bloq).build_composite_bloq(View(),bb,**soqs))
        if name=="QROAMClean" and all(int(s)==1 for s in bloq.block_sizes):
            from qualtran import BloqBuilder
            from qualtran.bloqs.data_loading.qrom import QROM
            bb,soqs=BloqBuilder.from_signature(bloq.signature)
            for reg in bloq.target_registers:
                soqs[reg.name]=bb.allocate(dtype=reg.dtype)
            qrom=QROM(data_or_shape=bloq.data,target_bitsizes=bloq.target_bitsizes,
                      selection_bitsizes=bloq.selection_bitsizes,
                      target_shapes=bloq.target_shapes,num_controls=bloq.num_controls)
            return bb.finalize(**bb.add_d(qrom,**soqs))
        if name=="QROAMCleanAdjointWrapper" and all(int(s)==1 for s in bloq.qroam_clean.block_sizes):
            from qualtran import BloqBuilder
            from qualtran.bloqs.data_loading.qroam_clean import QROAMCleanAdjoint
            q=bloq.qroam_clean
            adj=QROAMCleanAdjoint(data_or_shape=q.data,target_bitsizes=q.target_bitsizes,
                                selection_bitsizes=q.selection_bitsizes,
                                target_shapes=q.target_shapes,num_controls=q.num_controls,
                                log_block_sizes=bloq.log_block_sizes)
            bb,soqs=BloqBuilder.from_signature(bloq.signature)
            return bb.finalize(**bb.add_d(adj,**soqs))
        return bloq.decompose_bloq()
