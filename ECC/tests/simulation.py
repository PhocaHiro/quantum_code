"""Circuit execution helper shared by current and legacy tests."""
import kickmix as km


def execute(circuit,manifest,values):
    sim=km.Simulator(batch_size=len(values),seed=1234)
    for j,vals in enumerate(values):
        for reg,value in vals.items():
            sim.write_within_shot([km.q(q) for q in manifest["inputs"][reg][::-1]],j,value)
    sim.do(circuit)
    results=[{reg:int(sim.read_within_shot([km.q(q) for q in qs[::-1]],j,out=int))
             for reg,qs in manifest["outputs"].items()} for j in range(len(values))]
    return results,sim.read_phase_flipped_across_shots(),sim
