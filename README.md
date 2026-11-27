# Analysis and figure code for the PM2.5–gut-metabolite–heart-failure study

Every script that generates a figure or a reported number in

> **A PM2.5–gut-metabolite–heart-failure gene panel, and a separately screened docking edge
> stress-tested by enantiomer-paired molecular dynamics**

is in this repository: 167 Python files plus the derived per-frame series they read. Nothing in
the paper was produced by code or data that is not here or in the linked trajectory archive.

## What is where

    code/             167 Python scripts; code/README.md maps every figure and table to
                      the script that produces it
    derived_series/   per-frame arrays extracted from both trajectories
        2S/           natural (2S) folate enantiomer, InChIKey OVBPIULPVIDEAO-LBPRGKRZSA-N
        2R/           non-natural (2R) enantiomer, InChIKey OVBPIULPVIDEAO-GFCCVEGCSA-N

## The trajectories live elsewhere

The two 50 ns trajectories total about 0.7 GB, including two `md.xtc` files of about 327 MB
each. That is above what a code repository should carry, so they are deposited separately:

> **Trajectories:** [TO FILL: Zenodo DOI]

Both records together make the work reproducible. The derived series in this repository is
enough to regenerate every figure and every number without GROMACS; the trajectory archive adds
the raw coordinates for re-analysis with a different tool or a different window.

## Regenerating the figures

The figure scripts read `derived_series/`, not the trajectories. With Python 3.14 and
matplotlib, numpy, scipy, mdtraj, RDKit and Pillow installed, run them from `code/` and they
rebuild the figures and tables. Start from `code/README.md`, which maps each output to its
script.

## The trajectories, if you need the raw coordinates

Both runs used GROMACS 2026.3, Amber99SB-ILDN for the protein, TIP3P water, and GAFF-2.11 with
RDKit Gasteiger charges for the ligand. Each run directory in the trajectory archive holds the
production trajectory (`md.xtc`, 3,001 frames over 20 to 50 ns of a 50 ns run), the run input
(`md.tpr`, which carries the topology and parameters needed to read the trajectory), the final
structure (`md.gro`), the energy file (`md.edr`), the ligand topology (`folic.itp`) and the four
mdp parameter files.

The two runs differ only in the configuration of one stereocentre. The ligand topology is
byte-identical between them, because an `.itp` file contains atom types, charges and bonded
parameters but no coordinates and no stereochemistry. The two systems therefore differ in size
as well: 18,842 atoms and 5,669 waters for (2S), 18,866 and 5,677 for (2R), because eight
overlapping waters were removed when the (2S) start structure was built.

## Two things this code will not tell you

**The protonation state is not physiological.** Both trajectories simulate the neutral diacid,
not the dianion that dominates at pH 7.4. The paper states this and reports what a dianion
charge model would cost at fixed geometry; it does not simulate the dianion.

**There is one trajectory per configuration.** The reported uncertainties are within-trajectory
sampling errors, not replicate-level errors, and the enantiomer comparison is confounded with
starting geometry because the (2S) system was started from a mirror of the equilibrated (2R)
frame. Replicate runs are the design that would settle it.

## Licence

See `LICENSE`.

## Citing

If you use this code, please cite the paper and the archived record:

> [TO FILL: full citation and Zenodo concept DOI for this repository]
