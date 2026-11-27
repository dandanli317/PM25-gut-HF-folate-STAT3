#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
add_staged_min.py — harden the rerun script against the NaN crash.

The platform benchmark showed that creating a Context and immediately running
dynamics on a freshly placed ligand produces "Particle coordinate is NaN": a
single bad contact generates an enormous force and the system explodes before the
minimiser can relax it.

The fix is a staged relaxation, which is standard practice for seating a ligand:
  stage 1  ligand heavy atoms restrained (k high); relax the protein and the
           ligand's own hydrogens
  stage 2  restraints weakened
  stage 3  restraints removed; full minimisation
Each stage is validated before the next begins.
"""
from pathlib import Path

p = Path("audit/scripts/md_rerun_fixed_v2.py")
t = p.read_text(encoding="utf-8")

old = """    sim.context.setPositions([Vec3(*map(float, p)) for p in pos])
    print("  initial PE = "
          f"{sim.context.getState(getEnergy=True).getPotentialEnergy()}")
    sim.minimizeEnergy(maxIterations=5000)
    st = sim.context.getState(getPositions=True, getEnergy=True)
    print(f"  after minimisation PE = {st.getPotentialEnergy()}")
    if not validate("minimised", st.getPositions(), pairs, name2idx):
        return 1
    clash_check(st.getPositions(), lig_idx, prot_idx)
"""

new = """    sim.context.setPositions([Vec3(*map(float, p)) for p in pos])
    print("  initial PE = "
          f"{sim.context.getState(getEnergy=True).getPotentialEnergy()}")

    # --- staged relaxation ------------------------------------------------
    # A freshly placed ligand can sit in a bad contact; running dynamics straight
    # away drives the force to infinity and the coordinates become NaN.  So the
    # ligand's heavy atoms are held while everything else relaxes, then released
    # in stages.  This is the standard way to seat a ligand safely.
    heavy = [i for i in lig_idx if element[i] != "H"]
    xyz0 = _xyz(sim.context.getState(getPositions=True).getPositions())
    for stage, k in enumerate((5.0e5, 5.0e4, 0.0), start=1):
        if k > 0:
            r = openmm.CustomExternalForce(
                "0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
            r.addGlobalParameter("k", k)
            for pn in ("x0", "y0", "z0"):
                r.addPerParticleParameter(pn)
            for i in heavy:
                r.addParticle(i, [float(v) for v in xyz0[i]])
            system.addForce(r)
            sim.context.reinitialize(preserveState=True)
        sim.minimizeEnergy(maxIterations=5000)
        st = sim.context.getState(getPositions=True, getEnergy=True)
        pos_s = _xyz(st.getPositions())
        d = np.array([np.linalg.norm(pos_s[name2idx[a]] - pos_s[name2idx[b]])
                      for a, b in pairs])
        finite = bool(np.all(np.isfinite(pos_s)))
        print(f"    stage {stage} (k={k:8.0f}): PE = {st.getPotentialEnergy()}, "
              f"ligand bonds max {d.max():.4f} nm, finite = {finite}")
        if not finite:
            print("  *** coordinates became NaN; aborting ***")
            return 1
        if k > 0:
            system.removeForce(system.getNumForces() - 1)
            sim.context.reinitialize(preserveState=True)

    st = sim.context.getState(getPositions=True, getEnergy=True)
    print(f"  after staged minimisation PE = {st.getPotentialEnergy()}")
    if not validate("minimised", st.getPositions(), pairs, name2idx):
        return 1
    clash_check(st.getPositions(), lig_idx, prot_idx)
    # final guard: no atom may be absurdly far from the protein
    pos_s = _xyz(st.getPositions())
    span = float(np.linalg.norm(pos_s.max(0) - pos_s.min(0)))
    print(f"    system span after minimisation: {span:.3f} nm")
    if span > 60.0:
        print("  *** system span is unphysical; aborting ***")
        return 1
"""

assert old in t, "minimisation block not found"
t = t.replace(old, new)

# element map is needed by the staged block
t = t.replace(
    '    name2idx = {a.name: a.index for a in atoms if a.index in set(lig_idx)}\n'
    '    print(f"  topology:',
    '    name2idx = {a.name: a.index for a in atoms if a.index in set(lig_idx)}\n'
    '    element = {a.index: a.element.symbol for a in atoms}\n'
    '    print(f"  topology:')

t = t.replace('return {"prot": prot, "system": system, "pos": pos, "lig_idx": lig_idx,',
              'return {"prot": prot, "system": system, "pos": pos, "lig_idx": lig_idx,\n'
              '            "element": element,')

p.write_text(t, encoding="utf-8")
print("added staged minimisation and NaN guards")
