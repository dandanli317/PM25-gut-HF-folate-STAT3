#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_28_charge_sensitivity.py -- how much do dE_Coul and dG_GB move when the
ligand charge model changes?

The ligand in the shipped topology carries RDKit Gasteiger charges on the
NEUTRAL molecule (net charge 0.000; C19H19N7O6).  Folate at pH 7.4 is a dianion,
so two things could be wrong at once:

  (a) the protonation state  (neutral vs doubly deprotonated), and
  (b) the charge scheme      (Gasteiger vs a better population/QM-derived set).

This script separates them.  It recomputes, on the *same trajectories*, the two
quantities that a charge model actually controls:

  dE_Coul   exact, cutoff-free protein-ligand Coulomb pair sum
  dG_GB     GB-OBC2 polar solvation of the same complex (OpenMM GBSAOBC2Force)

for a grid of ligand charge sets:

  gasteiger_neutral   shipped baseline (bit-identical to RDKit, see
                      md50_09_charge_model.py)
  mmff94_neutral      MMFF94 partial charges on the same neutral molecule
  gasteiger_dianion   two carboxylates deprotonated, Gasteiger, symmetrised
  mmff94_dianion      same protonation, MMFF94

AM1-BCC and RESP are the schemes the manuscript actually wants.  Neither can be
computed here: AM1-BCC needs AmberTools (antechamber + sqm), RESP needs a QM ESP
and a restrained fit, and this machine has neither (no antechamber, no sqm, no
pyscf/psi4, no openff-toolkit).  The grid above therefore bounds the effect two
ways -- across protonation states and across two empirical schemes -- and the
spread it reports is what an AM1-BCC recalculation would have to be compared
against.

The trajectories were generated *with the neutral ligand*, so the dianion rows
are a post hoc charge substitution at fixed geometry, not a simulation of the
dianion.  They say what the current conformations would score under the correct
protonation; they do not replace running it.

output  audit/results/md50_charge_sensitivity.json / .md
usage   python -X utf8 audit/scripts/md50_28_charge_sensitivity.py \
            --stage %TEMP%/md50stage2S --run STAT3_GROMACS/run_2S/run_2S --tag 2S
"""
from __future__ import annotations

import argparse
import json
import os
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
       "HID", "HIE", "HIP"}
WATER = {"SOL", "HOH", "WAT", "TIP3"}
IONS = {"NA", "CL", "K", "MG", "ZN"}
KCAL = 4.184
COULOMB = 138.9354576            # kJ nm / (mol e^2), GROMACS convention
RADIUS = {7: 1.55, 8: 1.5, 9: 1.5, 14: 2.1, 15: 1.85, 16: 1.8, 17: 1.7,
          1: 1.2, 6: 1.7}
SCREEN = {1: 0.85, 6: 0.72, 7: 0.79, 8: 0.85, 9: 0.88, 15: 0.86, 16: 0.96}
SCREEN_DEFAULT = 0.80

ap = argparse.ArgumentParser()
ap.add_argument("--stage", required=True)
ap.add_argument("--run", required=True)
ap.add_argument("--tag", default="2S")
ap.add_argument("--window", type=float, nargs=2, default=[20.0, 50.0])
ap.add_argument("--stride-ps", type=float, default=100.0)
ap.add_argument("--salt-molar", type=float, default=0.15)
ap.add_argument("--temp", type=float, default=310.0)
args = ap.parse_args()

import mdtraj as md  # noqa: E402
import openmm  # noqa: E402
from openmm import unit, Platform, System  # noqa: E402
from openmm.app.internal.customgbforces import GBSAOBC2Force  # noqa: E402

STAGE = Path(args.stage)
RUN = Path(args.run)
gro, xtc = STAGE / "md.gro", STAGE / "md.xtc"


# --------------------------------------------------------------------------
# topology parsing (same conventions as md50_11 / md50_24)
# --------------------------------------------------------------------------
def parse_atoms(path: Path, stop_after_first=False):
    atoms, sect = [], None
    for ln in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        s = ln.split(";")[0].strip()
        if not s:
            continue
        if s.startswith("["):
            sect = s.strip("[] \t").lower()
            if stop_after_first and atoms and sect != "atoms":
                break
            continue
        f = s.split()
        if sect == "atoms" and len(f) >= 8:
            atoms.append({"type": f[1], "name": f[4], "charge": float(f[6]),
                          "mass": float(f[7])})
    return atoms


def read_itp_bonds(path: Path):
    el, adj = {}, defaultdict(set)
    sect = None
    for ln in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        s = ln.split(";")[0].strip()
        if not s:
            continue
        if s.startswith("["):
            sect = s.strip("[] \t").lower()
            continue
        f = s.split()
        if sect == "atoms" and len(f) >= 8:
            i, mass = int(f[0]), float(f[7])
            el[i] = ("O" if mass > 15.5 else "N" if mass > 13.5 else
                     "C" if mass > 11.5 else "H")
        elif sect == "bonds" and len(f) >= 2:
            a, b = int(f[0]), int(f[1])
            adj[a].add(b)
            adj[b].add(a)
    return el, adj


protein = parse_atoms(RUN / "complex.top", stop_after_first=True)
ligand = parse_atoms(RUN / "folic.itp")
n_prot = len(protein)
N = n_prot + len(ligand)
q_prot = np.array([a["charge"] for a in protein])
q_base = np.array([a["charge"] for a in ligand])
print(f"  {N} atoms (protein {n_prot}, ligand {len(ligand)}); "
      f"ligand net charge {q_base.sum():+.6f}")

# --------------------------------------------------------------------------
# alternative charge sets
# --------------------------------------------------------------------------
itp_el, itp_adj = read_itp_bonds(RUN / "folic.itp")


def carboxyl_groups():
    """(C, O_a, O_b, H) for every carboxylic acid in the ligand, 1-based"""
    groups = []
    for i in range(1, len(ligand) + 1):
        if itp_el.get(i) != "C":
            continue
        oxy = [j for j in itp_adj[i] if itp_el.get(j) == "O"]
        if len(oxy) != 2:
            continue
        for o in oxy:
            hs = [j for j in itp_adj[o] if itp_el.get(j) == "H"]
            if hs:
                groups.append((i, oxy[0], oxy[1], hs[0]))
                break
    return groups


GROUPS = carboxyl_groups()
print(f"  carboxylic acid groups found: {GROUPS}")


def deprotonate(q, groups=GROUPS):
    """turn each COOH into COO-: the acidic H carries 0, the two oxygens share
    the carboxylate and are made equivalent"""
    out = q.copy()
    for c, oa, ob, h in groups:
        qh = out[h - 1]
        out[h - 1] = 0.0
        mean_o = 0.5 * (out[oa - 1] + out[ob - 1])
        # the group starts at q_C + q_Oa + q_Ob + q_H = 0 and must end at -1.
        # Removing the proton already drops q_H, so the two oxygens have to lose
        # the remaining (1 - q_H) between them.
        shift = 0.5 * (qh - 1.0)
        out[oa - 1] = mean_o + shift
        out[ob - 1] = mean_o + shift
    return out


def rdkit_charges(kind, dianion=False):
    """Gasteiger or MMFF94 on the shipped SMILES, mapped onto the itp atom order
    by graph isomorphism."""
    import networkx as nx
    from rdkit import Chem
    from rdkit.Chem import AllChem

    meta = json.loads((RES / "md50_metrics.json").read_text(encoding="utf-8"))
    smi = meta["ligand"]["smiles"]
    mol = Chem.MolFromSmiles(smi)
    mol = Chem.AddHs(mol)
    if dianion:
        # remove the two acidic protons from the RDKit molecule as well
        rw = Chem.RWMol(mol)
        kill = []
        for atom in mol.GetAtoms():
            if atom.GetSymbol() == "O":
                hs = [n.GetIdx() for n in atom.GetNeighbors()
                      if n.GetSymbol() == "H"]
                carb = [n.GetIdx() for n in atom.GetNeighbors()
                        if n.GetSymbol() == "C"
                        and sum(1 for x in n.GetNeighbors()
                                if x.GetSymbol() == "O") == 2]
                if hs and carb:
                    kill.append(hs[0])
        for idx in sorted(kill, reverse=True):
            rw.RemoveAtom(idx)
        mol = rw.GetMol()
        Chem.SanitizeMol(mol)
    AllChem.ComputeGasteigerCharges(mol)
    if kind == "gasteiger":
        q = np.array([float(a.GetDoubleProp("_GasteigerCharge"))
                      for a in mol.GetAtoms()])
    else:
        props = AllChem.MMFFGetMoleculeProperties(mol)
        q = np.array([props.GetMMFFPartialCharge(i) for i in range(mol.GetNumAtoms())])

    # ---- graph isomorphism onto the itp ordering
    def g_from_itp():
        g = nx.Graph()
        for i in range(1, len(ligand) + 1):
            g.add_node(i, el=itp_el.get(i, "?"))
        for i, js in itp_adj.items():
            for j in js:
                if i < j:
                    g.add_edge(i, j)
        return g

    def g_from_mol():
        g = nx.Graph()
        for a in mol.GetAtoms():
            g.add_node(a.GetIdx(), el=a.GetSymbol())
        for b in mol.GetBonds():
            g.add_edge(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        return g

    gi, gm = g_from_itp(), g_from_mol()
    matcher = nx.algorithms.isomorphism.GraphMatcher(gi, gm, node_match=lambda x, y: x["el"] == y["el"])
    if not matcher.is_isomorphic():
        raise SystemExit(f"FATAL: the {kind} molecule is not isomorphic to the itp graph")
    mapping = matcher.mapping            # itp 1-based -> rdkit 0-based
    out = np.array([q[mapping[i + 1]] for i in range(len(ligand))])
    return out


MODELS = {}
MODELS["gasteiger_neutral"] = (q_base.copy(), "neutral")
MODELS["mmff94_neutral"] = (rdkit_charges("mmff94", dianion=False), "neutral")
MODELS["gasteiger_dianion"] = (deprotonate(q_base), "dianion")
MODELS["mmff94_dianion"] = (deprotonate(rdkit_charges("mmff94", dianion=False)), "dianion")

print()
for k, (v, prot) in MODELS.items():
    print("  %-20s %-8s net %+8.3f e   min %+.3f  max %+.3f"
          % (k, prot, v.sum(), v.min(), v.max()))

# --------------------------------------------------------------------------
# trajectory
# --------------------------------------------------------------------------
stride = max(1, int(round(args.stride_ps / 10.0)))
chunks = []
for c in md.iterload(str(xtc), top=str(gro), chunk=250, stride=stride):
    chunks.append(c)
traj = md.join(chunks) if len(chunks) > 1 else chunks[0]
del chunks
traj.image_molecules(
    inplace=True,
    anchor_molecules=[[r for r in traj.topology.residues if r.name in AA3]],
    make_whole=True)
lig_res = [r for r in traj.topology.residues
           if r.name not in AA3 and r.name not in WATER and r.name not in IONS][0]
keep = np.array([a.index for r in traj.topology.residues
                 if r.name in AA3 or r.name == lig_res.name for a in r.atoms])
traj = traj.atom_slice(keep)
time_ns = np.asarray(traj.time, float) / 1000.0
sel = np.where((time_ns >= args.window[0]) & (time_ns <= args.window[1]))[0]
print(f"\n  {traj.n_frames} frames read, {len(sel)} analysed "
      f"({time_ns[sel[0]]:.1f}-{time_ns[sel[-1]]:.1f} ns)")

# masses -> atomic number, radii, screening
mass = np.array([a["mass"] for a in protein + ligand])
z = np.select([mass > 15.5, mass > 13.5, mass > 11.5, mass > 3.0, mass > 1.5],
              [8, 7, 6, 3, 2], default=1)
bonded_to = np.zeros(N, dtype=int)
xyz0 = traj.xyz[0] * 10.0
heavy = np.where(z > 1)[0]
hyd = np.where(z == 1)[0]
if len(hyd):
    d0 = np.linalg.norm(xyz0[hyd][:, None, :] - xyz0[heavy][None, :, :], axis=2)
    bonded_to[hyd] = z[heavy[np.argmin(d0, axis=1)]]
radii = np.zeros(N)
for i in range(N):
    if z[i] == 1:
        radii[i] = 1.3 if bonded_to[i] == 7 else 1.2
    else:
        radii[i] = RADIUS.get(int(z[i]), 1.5)
screen = np.array([SCREEN.get(int(zz), SCREEN_DEFAULT) for zz in z])


def kappa_per_nm(molar, temperature):
    if molar <= 0:
        return 0.0
    NA, e, eps0 = 6.02214076e23, 1.602176634e-19, 8.8541878128e-12
    kB, eps_r = 1.380649e-23, 78.5
    I = molar * 1000.0
    k2 = 2.0 * NA * e * e * I / (eps_r * eps0 * kB * temperature)
    return float(np.sqrt(k2) * 1e-9)


KAPPA = kappa_per_nm(args.salt_molar, args.temp)


def gb_context(qs):
    force = GBSAOBC2Force(solventDielectric=78.5, soluteDielectric=1.0, kappa=KAPPA)
    sysm = System()
    for i in range(N):
        force.addParticle([float(qs[i]), float(radii[i] / 10.0), float(screen[i])])
        sysm.addParticle(1.0)
    force.finalize()
    sysm.addForce(force)
    return openmm.Context(sysm, openmm.VerletIntegrator(0.001),
                          Platform.getPlatformByName("CPU"))


i_p = np.arange(n_prot)
i_l = np.arange(n_prot, N)
# LJ parameters are not needed here: dE_vdW does not depend on charge


def coulomb_pair_sum(xyz_nm, qs):
    """exact, cutoff-free Coulomb sum between protein and ligand (kJ/mol)"""
    d = np.linalg.norm(xyz_nm[i_p][:, None, :] - xyz_nm[i_l][None, :, :], axis=2)
    inv = COULOMB / d                       # 1/(4 pi eps0 e^2) in kJ nm/mol
    return float((qs[i_p][:, None] * qs[i_l][None, :] * inv).sum())


# dE_vdW is charge-independent: take it once from the shipped artefact
vdw = json.loads((RES / "md50_mm_interaction.json").read_text(encoding="utf-8"))
E_VDW = vdw["e_vdw_kJ"]["mean"]
gb_ref = RES if args.tag == "2S" else ROOT / "audit" / "results_2R"
dG_np_doc = json.loads((gb_ref / f"md50_mmpbsa_gb_{args.tag}.json")
                       .read_text(encoding="utf-8"))
print(f"  dE_vdW = {E_VDW:.1f} kJ/mol (charge-independent, from md50_11); "
      f"dG_np = {dG_np_doc['dG_np_kJ']['mean']:.1f} kJ/mol (charge-independent)")


def sub_context(idx, qs):
    force = GBSAOBC2Force(solventDielectric=78.5, soluteDielectric=1.0, kappa=KAPPA)
    sysm = System()
    for i in idx:
        force.addParticle([float(qs[i]), float(radii[i] / 10.0), float(screen[i])])
        sysm.addParticle(1.0)
    force.finalize()
    sysm.addForce(force)
    return openmm.Context(sysm, openmm.VerletIntegrator(0.001),
                          Platform.getPlatformByName("CPU"))


res = {}
for name, (qlig, prot) in MODELS.items():
    qs = np.concatenate([q_prot, qlig])
    ctx_c = sub_context(np.arange(N), qs)
    ctx_p = sub_context(i_p, qs)
    ctx_l = sub_context(i_l, qs)

    ecoul, dggb = [], []
    for f in sel:
        x = traj.xyz[f]
        ecoul.append(coulomb_pair_sum(x, qs))
        ctx_c.setPositions(x * unit.nanometer)
        e_c = ctx_c.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
            unit.kilojoule_per_mole)
        ctx_p.setPositions(x[i_p] * unit.nanometer)
        e_p = ctx_p.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
            unit.kilojoule_per_mole)
        ctx_l.setPositions(x[i_l] * unit.nanometer)
        e_l = ctx_l.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
            unit.kilojoule_per_mole)
        dggb.append(e_c - e_p - e_l)
    ecoul, dggb = np.array(ecoul), np.array(dggb)
    emm = E_VDW + ecoul
    res[name] = {
        "protonation": prot,
        "ligand_net_charge": float(qlig.sum()),
        "dE_Coul_kJ": {"mean": float(ecoul.mean()), "sd": float(ecoul.std(ddof=1)),
                       "sem": float(ecoul.std(ddof=1) / np.sqrt(len(ecoul)))},
        "dG_GB_kJ": {"mean": float(dggb.mean()), "sd": float(dggb.std(ddof=1)),
                     "sem": float(dggb.std(ddof=1) / np.sqrt(len(dggb)))},
        "dE_MM_kJ": float(emm.mean()),
        "dG_bind_kJ": float(emm.mean() + dggb.mean()
                            + dG_np_doc["dG_np_kJ"]["mean"]),
    }
    print(f"  {name:20s} dE_Coul {ecoul.mean():9.1f} (SEM {res[name]['dE_Coul_kJ']['sem']:5.1f})"
          f"   dG_GB {dggb.mean():8.1f} (SEM {res[name]['dG_GB_kJ']['sem']:5.1f})")

base = res["gasteiger_neutral"]
for name, r in res.items():
    r["delta_vs_baseline"] = {
        "dE_Coul_kJ": round(r["dE_Coul_kJ"]["mean"] - base["dE_Coul_kJ"]["mean"], 1),
        "dG_GB_kJ": round(r["dG_GB_kJ"]["mean"] - base["dG_GB_kJ"]["mean"], 1),
        "dE_MM_kJ": round(r["dE_MM_kJ"] - base["dE_MM_kJ"], 1),
        "dG_bind_kJ": round(r["dG_bind_kJ"] - base["dG_bind_kJ"], 1),
    }

out = {
    "note": ("charge sensitivity at fixed geometry. The trajectories were "
             "generated with the neutral Gasteiger ligand, so the dianion rows "
             "are a post hoc charge substitution, not a simulation of the "
             "dianion. AM1-BCC and RESP cannot be computed here (no AmberTools, "
             "no QM package); the grid bounds the effect across protonation "
             "state and across two empirical schemes."),
    "tag": args.tag,
    "window_ns": args.window,
    "n_frames": int(len(sel)),
    "salt_molar": args.salt_molar,
    "models": res,
    "spread_kJ": {
        "dE_Coul": round(max(r["dE_Coul_kJ"]["mean"] for r in res.values())
                         - min(r["dE_Coul_kJ"]["mean"] for r in res.values()), 1),
        "dG_GB": round(max(r["dG_GB_kJ"]["mean"] for r in res.values())
                       - min(r["dG_GB_kJ"]["mean"] for r in res.values()), 1),
    },
}
p = RES / f"md50_charge_sensitivity_{args.tag}.json"
p.write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")

print()
print("  %-20s %-8s %10s %10s %10s %10s" %
      ("model", "prot", "dE_Coul", "dG_GB", "dE_MM", "dG_bind"))
for name, r in res.items():
    print("  %-20s %-8s %10.1f %10.1f %10.1f %10.1f"
          % (name, r["protonation"], r["dE_Coul_kJ"]["mean"],
             r["dG_GB_kJ"]["mean"], r["dE_MM_kJ"], r["dG_bind_kJ"]))
print()
print("  spread across the grid: dE_Coul %.1f kJ/mol, dG_GB %.1f kJ/mol"
      % (out["spread_kJ"]["dE_Coul"], out["spread_kJ"]["dG_GB"]))
print(f"  wrote {p}")
