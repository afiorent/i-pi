#!/usr/bin/env python
"""Checks the i-PI run against ASE, bead by bead.

Each bead of the i-PI ring relaxes on its own, so it must follow a plain ASE
relaxation of its starting frame: FrechetCellFilter + LBFGS, with the same
pressure, memory, maxstep, alpha and fmax. This runs those relaxations and
compares the enthalpy at every step and the final cell.

With --ipi-only it just prints the final state of each bead.

Needs `ase` (and i-PI's unit table); run it after ./run.sh, in this folder.
"""

import argparse
import re

import numpy as np
from ase.filters import FrechetCellFilter
from ase.io import read
from ase.optimize import LBFGS
from ase.units import Bohr, Hartree
from ase.calculators.lj import LennardJones

from run_ase import LJ

try:
    from ipi.utils.units import unit_to_internal
except ImportError:
    # not installed and env.sh not sourced: use the i-PI this example ships in
    import os
    import sys

    sys.path.insert(
        0, os.path.join(os.path.dirname(os.path.abspath(__file__)), *[".."] * 4)
    )
    from ipi.utils.units import unit_to_internal

# must match input.xml
PRESSURE = 1.0  # GPa
# i-PI's conversion of pressures to atomic units differs from CODATA (and so
# from ASE) by 3e-5, which shows up in the path of a soft crystal. Both sides
# are compared at the pressure i-PI actually applies, in eV/A^3.
P_EVA3 = unit_to_internal("pressure", "gigapascal", PRESSURE) * Hartree / Bohr**3
MEMORY = 100
FMAX = 1e-3  # eV/A
PREFIX = "vc"
STRUCTURE = "structures/start_ring.xyz"


def ipi_results():
    """Enthalpy per step (eV) and final cell parameters of every bead."""
    data = np.loadtxt(PREFIX + ".out", ndmin=2)
    nbeads = (data.shape[1] - 1) // 2
    U = data[:, 1 : 1 + nbeads]
    V = data[:, 1 + nbeads :] * Bohr**3
    H = U + P_EVA3 * V
    cells = []
    for b in range(nbeads):
        # ase.io.read does not parse i-PI's xyz comment line, so read the
        # cell of the last frame from it directly
        with open("%s.pos_%d.xyz" % (PREFIX, b)) as f:
            header = [line for line in f if "CELL(abcABC)" in line][-1]
        abc = re.search(r"CELL\(abcABC\):\s*(.*?)\s+Step", header).group(1)
        cells.append(np.array(abc.split(), float))
    return H, V, cells


def ase_relaxation(frame):
    """Enthalpy per step and final cell parameters of one frame in ASE."""
    atoms = read(STRUCTURE, index=frame)
    atoms.calc = LennardJones(**LJ)
    filt = FrechetCellFilter(atoms, scalar_pressure=P_EVA3)
    opt = LBFGS(filt, memory=MEMORY, maxstep=0.2, alpha=70.0, logfile=None)
    H = []
    opt.attach(
        lambda: H.append(atoms.get_potential_energy() + P_EVA3 * atoms.get_volume())
    )
    opt.run(fmax=FMAX, steps=1000)
    return np.array(H), atoms.cell.cellpar(), opt.nsteps


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument(
        "--ipi-only", action="store_true", help="only print the i-PI results"
    )
    args = parser.parse_args()

    H, V, cells = ipi_results()
    natoms = len(read(STRUCTURE, index=0))
    print("bead  H (eV/atom)  V (A^3/atom)  a, b, c (A), alpha, beta, gamma (deg)")
    for b in range(H.shape[1]):
        print(
            "%4d  %11.5f  %12.3f  %s"
            % (b, H[-1, b] / natoms, V[-1, b] / natoms, np.round(cells[b], 3))
        )
    if args.ipi_only:
        return

    print("\nComparison with ASE (FrechetCellFilter + LBFGS):")
    worst = 0.0
    for b in range(H.shape[1]):
        H_ase, cell_ase, nsteps = ase_relaxation(b)
        # i-PI prints the starting point and then one line per step, and
        # repeats the converged point on the step that detects convergence
        n = min(len(H_ase), len(H))
        dH = np.abs(H_ase[:n] - H[:n, b]).max()
        dcell = np.abs(cell_ase - cells[b]).max()
        worst = max(worst, dH)
        print(
            "bead %d: ASE converged in %d steps; max |H_ipi - H_ase| over them %.1e eV;"
            " max cell parameter difference %.1e" % (b, nsteps, dH, dcell)
        )
    # what is left is the difference in the eV and angstrom conversions
    print("\n%s" % ("OK" if worst < 1e-5 else "MISMATCH"))


if __name__ == "__main__":
    main()
