#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
rdio.py — RDKit file I/O that survives non-ASCII paths.

RDKit's C++ layer cannot open paths containing characters outside the active
code page, which breaks on this workspace ("PM2.5与HF").  All mol/SDF reads and
writes therefore go through an ASCII staging directory.
"""
from __future__ import annotations

import os
import shutil
import tempfile
from contextlib import contextmanager
from pathlib import Path

from rdkit import Chem

STAGE = Path(tempfile.gettempdir()) / "dsh_md_stage"
STAGE.mkdir(parents=True, exist_ok=True)


@contextmanager
def ascii_path(path: Path):
    """Yield an ASCII-only path holding (and receiving) the same bytes."""
    path = Path(path)
    tmp = STAGE / f"{abs(hash(str(path))) % 10**10}_{path.name}"
    if path.exists():
        shutil.copy2(path, tmp)
    try:
        yield tmp
    finally:
        if tmp.exists() and path.parent.exists():
            shutil.copy2(tmp, path)


def mol_from_sdf(path: Path, remove_hs: bool = False):
    with ascii_path(path) as p:
        supp = Chem.SDMolSupplier(str(p), removeHs=remove_hs)
        mols = [m for m in supp if m is not None]
    if not mols:
        raise ValueError(f"no molecule could be read from {path}")
    return mols[0]


def mol_from_pdb(path: Path, remove_hs: bool = False):
    with ascii_path(path) as p:
        return Chem.MolFromPDBFile(str(p), removeHs=remove_hs, sanitize=True)


def write_sdf(mol, path: Path) -> None:
    block = Chem.MolToMolBlock(mol)
    Path(path).write_text(block + "$$$$\n", encoding="utf-8")


def write_pdb(mol, path: Path) -> None:
    Path(path).write_text(Chem.MolToPDBBlock(mol), encoding="utf-8")
