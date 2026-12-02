#!/usr/bin/env python
"""Writes start_ring.xyz: four 32-atom argon crystals, one per bead.

Beads 0 and 1 are fcc (2x2x2 cubic cells), beads 2 and 3 hcp (2x2x2
orthohexagonal cells). Each is given a random symmetric strain of a few
percent and a small rattle, so that every bead starts in a cell of its own and
has something to relax. The cells are put in the standard orientation (a along
x, b in the xy plane), which i-PI needs.
"""

import numpy as np
from ase.build import bulk
from ase.io import write


def fcc():
    return bulk("Ar", "fcc", a=5.3, cubic=True).repeat(2)


def hcp():
    return bulk("Ar", "hcp", a=3.75, c=6.12, orthorhombic=True).repeat(2)


rng = np.random.default_rng(7)
frames = []
for k, make in enumerate([fcc, fcc, hcp, hcp]):
    atoms = make()
    eps = 0.03 * rng.normal(size=(3, 3))
    eps = 0.5 * (eps + eps.T)
    atoms.set_cell(atoms.cell @ (np.eye(3) + eps), scale_atoms=True)
    atoms.rattle(0.05, seed=10 + k)
    atoms.set_cell(atoms.cell.cellpar(), scale_atoms=True)
    frames.append(atoms)

write("start_ring.xyz", frames, format="extxyz")
