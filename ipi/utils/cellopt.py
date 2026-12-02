"""Generalized coordinates for variable-cell optimization.

A port of the cell parametrization of ASE's FrechetCellFilter
(ase/_4/optimize/cellutil.py) to i-PI's conventions, so that atoms and cell can
be relaxed together under an external pressure with any optimizer that works
on a plain coordinate vector.

The coordinates of one structure are an (N+3, 3) array. The first N rows are
the atomic positions with the cell deformation removed, q_ref = q F^-T, and the
last 3 rows are ecf * logm(F), where F is the deformation gradient that takes
the reference cell h0 to the current cell, h = F h0. The matching generalized
forces are minus the derivatives of the enthalpy U + P V with respect to these
coordinates.

i-PI stores the lattice vectors as the columns of an upper-triangular h, and
ASE as the rows of a general matrix. Everything here works in the "physical"
frame of the general matrix F h0, which is the frame ASE uses, and
to_upper_triangular() rotates a structure into i-PI's frame for the force
evaluation. The rotation is not fed back into F: the optimizer keeps the
generalized coordinates, and the bead positions and cell are derived from them.
"""

# This file is part of i-PI.
# i-PI Copyright (C) 2014-2025 i-PI developers
# See the "licenses" directory for full license information.

import numpy as np

__all__ = [
    "cart_to_frechet",
    "frechet_to_cart",
    "to_upper_triangular",
    "symmetric_virial",
    "frechet_forces",
]


def _scipy_linalg():
    # scipy is only needed by the variable-cell optimizer, so it is imported
    # lazily like in the other optional parts of i-PI
    try:
        from scipy.linalg import expm, expm_frechet, logm
    except ImportError as e:
        raise ImportError(
            "Variable-cell optimization needs scipy (expm, logm, expm_frechet)"
        ) from e
    return expm, expm_frechet, logm


def cart_to_frechet(q, h, h0, ecf):
    """Generalized coordinates of a structure.

    Args:
        q: (N, 3) atomic positions, in the frame of h.
        h: current cell, lattice vectors as columns.
        h0: reference cell, lattice vectors as columns.
        ecf: scale factor of the cell coordinates (a length).

    Returns:
        The (N+3, 3) generalized coordinates.
    """

    _, _, logm = _scipy_linalg()
    F = h @ np.linalg.inv(h0)
    x = np.zeros((len(q) + 3, 3))
    x[:-3] = np.linalg.solve(F, q.T).T
    x[-3:] = np.real(logm(F)) * ecf
    return x


def frechet_to_cart(x, h0, ecf):
    """Positions and cell of a structure from its generalized coordinates.

    Returns:
        (q, h, F): the (N, 3) positions and the cell in the physical frame,
        and the deformation gradient, h = F h0.
    """

    expm, _, _ = _scipy_linalg()
    F = expm(x[-3:] / ecf)
    return x[:-3] @ F.T, F @ h0, F


def to_upper_triangular(h, q):
    """Rotates a structure so that its cell is upper triangular.

    Args:
        h: cell, lattice vectors as columns, any orientation.
        q: (N, 3) positions in the frame of h.

    Returns:
        (h_ut, q_ut, R): the rotated cell and positions, and the rotation with
        h = R h_ut and q = q_ut R^T. Vectors in the rotated frame go back with
        v R^T, tensors with R t R^T.
    """

    Q, T = np.linalg.qr(h)
    # QR fixes the factors only up to the signs of T's diagonal; choose the
    # positive ones so h_ut has positive lattice vector components
    s = np.sign(np.diag(T))
    s[s == 0] = 1.0
    R = Q * s
    if np.linalg.det(R) < 0:
        raise ValueError("The cell is left-handed and cannot be made upper triangular")
    h_ut = np.triu(s[:, None] * T)
    return h_ut, q @ R, R


def symmetric_virial(vir):
    """The full virial from the upper triangle i-PI keeps of it.

    ForceBead zeroes the lower triangle of the virial returned by the client,
    which is symmetric for any rotationally invariant potential.
    """

    return np.triu(vir) + np.triu(vir, 1).T


def frechet_forces(f, vir, h, h0, pressure, ecf, hydrostatic=False, logF=None):
    """Generalized forces, minus the gradient of U + P V.

    Args:
        f: (N, 3) atomic forces, in the physical frame.
        vir: full (symmetric) virial, -dU/d(strain), in the physical frame.
        h: current cell in the physical frame, h = F h0.
        h0: reference cell.
        pressure: external hydrostatic pressure.
        ecf: scale factor of the cell coordinates.
        hydrostatic: if True, keep only the isotropic part of the cell force,
            so the cell changes shape only through the atomic coordinates.
        logF: log of the deformation gradient, if the caller has it (it is
            the cell block of the coordinates divided by ecf); computed with
            logm otherwise.

    Returns:
        The (N+3, 3) generalized forces.
    """

    _, expm_frechet, logm = _scipy_linalg()
    volume = abs(np.linalg.det(h))
    # ASE's "virial", which already includes the external pressure
    virial = vir - pressure * volume * np.eye(3)
    if hydrostatic:
        virial = np.eye(3) * np.trace(virial) / 3.0

    F = h @ np.linalg.inv(h0)
    if logF is None:
        logF = np.real(logm(F))
    # gradient with respect to F itself, as in UnitCellFilter
    ucf_grad = virial @ np.linalg.inv(F.T)
    # Chain rule through F = expm(logF). ASE contracts the Frechet derivative
    # with ucf_grad one direction E_mn at a time (nine expm_frechet calls);
    # since <Dexp(L)[E], G> = <E, Dexp(L^T)[G]>, all nine components come out
    # of a single call at L^T in the direction G.
    cell_force = expm_frechet(logF.T, ucf_grad, compute_expm=False)

    g = np.zeros((len(f) + 3, 3))
    g[:-3] = f @ F
    g[-3:] = cell_force / ecf
    return g
