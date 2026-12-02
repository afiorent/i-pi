# Variable-cell relaxation of argon, one cell per bead

Relaxes the atoms and the cell together under an external pressure, with
`<optimizer mode='vc_lbfgs'>`. Each bead of the ring relaxes independently, in
a cell of its own, so the beads can end up in different crystal structures.
The ring-polymer springs play no role: every bead minimizes its own enthalpy
H = U + P V, as in the other geometry optimizers.

The ring has four 32-atom argon crystals at 1 GPa. Beads 0 and 1 start as
strained fcc, beads 2 and 3 as strained hcp. Both phases are stable, and they
end in cells of different shape at nearly the same volume:

| bead | start | H (eV/atom) | V (Å³/atom) | a, b, c (Å)          |
|------|-------|-------------|-------------|----------------------|
| 0    | fcc   | 0.12173     | 30.81       | 9.954, 9.953, 9.952  |
| 1    | fcc   | 0.12173     | 30.81       | 9.954, 9.951, 9.955  |
| 2    | hcp   | 0.12164     | 30.79       | 7.036, 12.192, 11.486 |
| 3    | hcp   | 0.12164     | 30.79       | 7.033, 12.194, 11.489 |

The hcp cells are 2×2×2 orthohexagonal cells, so b/a = √3 and c/a ≈ 1.63.

The potential is Lennard-Jones (σ = 3.405 Å, ε = 0.0104 eV, energy taken
smoothly to zero between 8 and 10 Å). It is computed by ASE's `LennardJones`
calculator, driven over a socket by the client `run_ase.py`; any other ASE
calculator can be used the same way. Only ASE is needed.

## Running it

    ./run.sh                 # about half a minute
    python compare_ase.py    # reruns every bead in ASE and compares

## What the optimizer does

`vc_lbfgs` is a port of ASE's `LBFGS` (without line search) acting on a
`FrechetCellFilter`:

- the coordinates of a bead are its atomic positions with the cell
  deformation removed, plus `exp_cell_factor * log(F)`, where F is the
  deformation gradient of the cell from its starting value;
- the step is the L-BFGS two-loop recursion with a constant initial inverse
  Hessian `1/alpha_vc`, scaled so that no atom or cell row moves by more than
  `maxstep_vc`;
- a bead is converged, and frozen, once its largest generalized force (atom
  forces and cell forces, as 3-vectors) is below the force tolerance. The
  energy and position tolerances are not used.

The defaults are ASE's: `exp_cell_factor` is the number of atoms (in Å),
`maxstep_vc` 0.2 Å, `alpha_vc` 70 eV/Å². With `corrections_lbfgs` set to
ASE's memory of 100, as here, every bead follows its ASE run step by step.
`compare_ase.py` checks this: over 90-110 steps per bead, the enthalpies agree
to 2e-6 eV and the final cells to 5e-6.

`compare_ase.py` gives ASE the pressure in the units i-PI actually uses.
i-PI's conversion of pressures to atomic units (`"pascal"` in
`ipi/utils/units.py`) differs from CODATA, and so from ASE, by 3e-5. That is
enough to move the path of a soft crystal like argon by 1e-4 eV in the first
large steps, although the final structure only changes by 1e-5.

## Conjugate gradient instead: `vc_cg_rp`

`mode='vc_cg_rp'` relaxes the same coordinates with the per-bead conjugate
gradient of `cg_rp`: a Polak-Ribière direction and a batched line search for
each bead, the trial step adapted per bead from `ls_options/step` and capped by
`maxstep_vc`. It stops on the same criterion as `vc_lbfgs`. On this ring it
takes 67 steps instead of 111 and reaches the same minima: energies within
1e-5 eV/atom, volumes within 6e-5, interatomic distances within 6e-3 Å.
`compare_ase.py` only checks `vc_lbfgs`, since ASE has no CG.

The previous forces and directions of `vc_cg_rp` are checkpointed, but, as in
`cg_rp`, the adapted trial steps are not, so a restarted run does not repeat
the uninterrupted one exactly.

## Notes

- Each bead starts in the cell of its own frame of `structures/start_ring.xyz`
  (regenerate it with `structures/make_structures.py`). With one frame per bead
  in a `<file>` initializer, i-PI gives each bead its frame's cell when the
  motion relaxes per-bead cells.
- Per-bead cells appear in the per-bead trajectories (`vc.pos_*.xyz`) and in the
  `bead_volumes` property, and `volume`, `cell_h` and `cell_abcABC` take an
  optional `bead` argument. With more than one bead the system cell stays at
  the starting cell. With a single bead it is the relaxed cell.
- With ASE's memory of 100, the checkpoint carries a large L-BFGS history
  (2 × nbeads × 100 × 3(N+3) numbers), so writing it often costs time. This
  example writes one every 50 steps.
- `hydrostatic_strain` keeps only the isotropic part of the cell force, so the
  cell is scaled without changing shape.
- Not supported: `fixatoms`, and ring-polymer contraction of the forces.
