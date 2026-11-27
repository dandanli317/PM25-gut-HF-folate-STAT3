#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
place_ligand_docked.py — find a physically sensible starting pose.

Problem with the previous approach
----------------------------------
The first rerun placed the folate at "protein centroid + 3.3 nm along z" -- an
arbitrary offset with no relation to the binding site.  Over 45 ps it merely
drifted (centroid drift 11.5 A, zero H-bond-capable contacts), so the run could
not address whether folate binds the STAT3 SH2 domain.

The CSV "initial" pose cannot be trusted either: it is wrapped, and a
minimum-image search on corrupted coordinates returns meaningless answers (a
0.48 A contact for the final frame), because a lattice translation is always
available to fit any pair of atoms together.

This approach
-------------
Discard both damaged sources and search for the pose directly, using the actual
force field that will run the simulation:
  * idealise the folate from the authors' own GAFF2 residue template (bond
    lengths, angles, ring planarity) -- the same parameters used in production;
  * scan rigid-body translations and rotations of that molecule over the protein
    surface;
  * score each pose with the system's own NonbondedForce (protein-ligand
    interaction energy only);
  * keep the most favourable pose that has no atomic overlap.

The result is a physically reasonable bound-like start, obtained from the same
force field as the dynamics.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import openmm
import openmmforcefields
from openmm import LangevinMiddleIntegrator, Platform, Vec3, unit
from openmm.app import CutoffNonPeriodic, ForceField, HBonds, PDBFile

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ff_patch import audit_and_patch, parse_template  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "audit" / "md_run_fixed"
OUT = ROOT / "audit" / "results"
ORIG = ROOT / "audit" / "md_orig"
FOLATE_XML = RUN / "folate_gaff2_corrected.xml"
GAFF2_XML = (Path(openmmforcefields.__file__).parent /
             "ffxml/amber/gaff/ffxml/gaff-2.11.xml")
PROT_PDB = ORIG / "md_results" / "STAT3_folate_md_final.pdb"

# ---------------------------------------------------------------------------
prot = PDBFile(str(PROT_PDB))
atoms = list(prot.topology.atoms())
lig_idx = [a.index for a in atoms if a.residue.name == "FOL"]
prot_idx = [a.index for a in atoms if a.residue.name != "FOL"]
name2idx = {a.name: a.index for a in atoms if a.index in set(lig_idx)}
X = np.array([[p.x, p.y, p.z] for p in prot.positions])
P = X[prot_idx]
Pc = P.mean(0)

types, charges, bonds = parse_template(FOLATE_XML)
lig_bonds = [(name2idx[a], name2idx[b]) for a, b in bonds
             if a in name2idx and b in name2idx]

# ---------------------------------------------------------------------------
# 1. idealise the folate using its own bonded parameters
# ---------------------------------------------------------------------------
print("=" * 92)
print("1. idealise the folate from its own GAFF2 bonded parameters")
print("=" * 92)
ff = ForceField("amber14-all.xml", "implicit/obc2.xml", str(GAFF2_XML),
                str(FOLATE_XML))
system = ff.createSystem(prot.topology, nonbondedMethod=CutoffNonPeriodic,
                         nonbondedCutoff=1.2 * unit.nanometer,
                         constraints=HBonds, rigidWater=True)
audit_and_patch(system, prot.topology,
                [a for a in atoms if a.residue.name == "FOL"], types, bonds,
                verbose=False)

hb = next(f for f in system.getForces() if isinstance(f, openmm.HarmonicBondForce))
target = {}
for i in range(hb.getNumBonds()):
    p1, p2, r0, k = hb.getBondParameters(i)
    target[frozenset((p1, p2))] = (r0._value, k._value)
print(f"  ligand bonds with parameters: "
      f"{sum(1 for b in lig_bonds if frozenset(b) in target)}/{len(lig_bonds)}")

# start from the CSV conformer, then relax it OUTSIDE the protein so the bonded
# terms pull it to equilibrium geometry
L0 = np.zeros((len(lig_idx), 3))
import csv as _csv
rows = list(_csv.DictReader((ROOT / "workspace_split" / "md_5ns_results"
                             / "ligand_displacement.csv").open(encoding="utf-8")))
csv_xyz = np.array([[float(r[f"Initial_{a}_nm"]) for a in "XYZ"] for r in rows])
for k, i in enumerate(lig_idx):
    L0[k] = csv_xyz[k]
L0 = L0 - L0.mean(0) + Pc + np.array([0.0, 0.0, 6.0])   # move it well away

pos = X.copy()
for k, i in enumerate(lig_idx):
    pos[i] = L0[k]

sim = __import__("openmm.app", fromlist=["Simulation"]).Simulation(
    prot.topology, system,
    LangevinMiddleIntegrator(310 * unit.kelvin, 1 / unit.picosecond,
                             1 * unit.femtosecond),
    Platform.getPlatformByName("CPU"))
sim.context.setPositions([Vec3(*map(float, p)) for p in pos])
sim.minimizeEnergy(maxIterations=20000)
st = sim.context.getState(getPositions=True)
pos = np.array([[q.x, q.y, q.z] for q in st.getPositions()])
lig_ideal = pos[lig_idx] - pos[lig_idx].mean(0)

d = np.array([np.linalg.norm(pos[a] - pos[b]) for a, b in lig_bonds]) * 10
print(f"  idealised folate: {len(lig_idx)} atoms, extent "
      f"{np.linalg.norm(lig_ideal.max(0)-lig_ideal.min(0))*10:.2f} A")
print(f"  bond lengths: min {d.min():.3f} median {np.median(d):.3f} "
      f"max {d.max():.3f} A")

# ---------------------------------------------------------------------------
# 2. rigid-body scan using the system's own NonbondedForce
# ---------------------------------------------------------------------------
print("\n" + "=" * 92)
print("2. rigid-body scan over the protein surface")
print("=" * 92)
nb = next(f for f in system.getForces() if isinstance(f, openmm.NonbondedForce))
lig_set = set(lig_idx)
q = np.array([nb.getParticleParameters(i)[0]._value for i in range(system.getNumParticles())])
sig = np.array([nb.getParticleParameters(i)[1]._value for i in range(system.getNumParticles())])
eps = np.array([nb.getParticleParameters(i)[2]._value for i in range(system.getNumParticles())])
q_lig, sig_lig, eps_lig = q[lig_idx], sig[lig_idx], eps[lig_idx]
q_pr, sig_pr, eps_pr = q[prot_idx], sig[prot_idx], eps[prot_idx]

KJ = 138.935456          # kJ nm / (mol e^2)
def energy(com, rot):
    """protein-ligand interaction energy, kJ/mol (Coulomb + LJ, 1.2 nm cutoff)"""
    Lc = (rot @ lig_ideal.T).T + com
    d = np.linalg.norm(Lc[:, None, :] - P[None, :, :], axis=2)
    mask = d < 1.2
    if not mask.any():
        return 0.0, float(d.min())
    r = d[mask]
    if r.min() < 0.20:                       # steric clash guard
        return 1e6, float(d.min())
    qi = q_lig[:, None] * q_pr[None, :]
    e_coul = KJ * (qi[mask] / r).sum()
    si = 0.5 * (sig_lig[:, None] + sig_pr[None, :])
    ei = np.sqrt(np.abs(eps_lig[:, None] * eps_pr[None, :]))
    sr6 = (si[mask] / r) ** 6
    e_lj = (ei[mask] * (sr6 ** 2 - 2 * sr6)).sum()
    return e_coul + e_lj, float(d.min())

rng = np.random.default_rng(20261014)
best = None
n_eval = 0
# scan a shell around the protein
for _ in range(6000):
    # random direction, radius in the contact range
    v = rng.normal(size=3)
    v /= np.linalg.norm(v)
    rad = rng.uniform(1.4, 2.9)          # nm from protein centroid
    com = Pc + v * rad
    # random rotation
    A = rng.normal(size=(3, 3))
    Q, _R = np.linalg.qr(A)
    if np.linalg.det(Q) < 0:
        Q[:, 0] *= -1
    e, dmin = energy(com, Q)
    n_eval += 1
    if e >= 1e6:
        continue
    if best is None or e < best[0]:
        best = (e, com.copy(), Q.copy(), dmin)

print(f"  poses evaluated: {n_eval}")
if best is None:
    print("  no clash-free pose found")
    raise SystemExit(1)
e, com, Q, dmin = best
print(f"  best interaction energy : {e:,.1f} kJ/mol")
print(f"  minimum atom distance   : {dmin*10:.2f} A")
print(f"  ligand centroid         : {com.round(3)} nm")

# local refinement (simple random-restart hill climb)
for _ in range(3000):
    step = rng.normal(scale=0.12, size=3)
    v = rng.normal(size=3)
    v /= np.linalg.norm(v)
    A = np.eye(3) + 0.12 * np.array([[0, -v[2], v[1]],
                                     [v[2], 0, -v[0]],
                                     [-v[1], v[0], 0]])
    Qn, _ = np.linalg.qr(A @ Q)
    if np.linalg.det(Qn) < 0:
        Qn[:, 0] *= -1
    e2, d2 = energy(com + step, Qn)
    if e2 < e:
        e, com, Q, dmin = e2, com + step, Qn, d2
print(f"  after refinement        : {e:,.1f} kJ/mol, min distance "
      f"{dmin*10:.2f} A")

Lc = (Q @ lig_ideal.T).T + com
contacts = int((np.linalg.norm(Lc[:, None, :] - P[None, :, :],
                               axis=2).min(0) < 0.45).sum())
print(f"  protein atoms within 4.5 A: {contacts}")

# ---------------------------------------------------------------------------
# 3. write the docked start
# ---------------------------------------------------------------------------
print("\n" + "=" * 92)
print("3. write the docked starting structure")
print("=" * 92)
pos2 = pos.copy()
for k, i in enumerate(lig_idx):
    pos2[i] = Lc[k]
d = np.array([np.linalg.norm(pos2[a] - pos2[b]) for a, b in lig_bonds]) * 10
print(f"  ligand bond integrity: min {d.min():.3f} median {np.median(d):.3f} "
      f"max {d.max():.3f} A  ({int((d>2).sum())} bonds > 2 A)")

dest = RUN / "start_docked.pdb"
with dest.open("w") as fh:
    PDBFile.writeFile(prot.topology,
                      [Vec3(*(np.asarray(p, float) * 10.0)) for p in pos2], fh)
print(f"  wrote {dest.relative_to(ROOT)}")

(OUT / "ligand_docking_pose.json").write_text(json.dumps({
    "method": "rigid-body scan scored with the system's own NonbondedForce",
    "ligand_source": "idealised from the authors' GAFF2 template (system minimisation)",
    "poses_evaluated": n_eval,
    "best_interaction_energy_kJ_mol": float(e),
    "min_atom_distance_A": float(dmin * 10),
    "ligand_centroid_nm": com.tolist(),
    "protein_atoms_within_4.5A": contacts,
    "ligand_bond_max_A": float(d.max()),
    "output": str(dest.relative_to(ROOT)),
}, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"  wrote {OUT / 'ligand_docking_pose.json'}")
