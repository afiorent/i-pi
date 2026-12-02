"""Tests for the variable-cell generalized coordinates in ipi.utils.cellopt."""

import numpy as np
import pytest

pytest.importorskip("scipy")

from ipi.utils.cellopt import (
    cart_to_frechet,
    frechet_forces,
    frechet_to_cart,
    symmetric_virial,
    to_upper_triangular,
)

NATOMS = 5
ECF = 3.7


def make_structure(seed):
    """A reference cell, and generalized coordinates with a general
    (rotating, non-symmetric) deformation of it."""
    rng = np.random.default_rng(seed)
    h0 = np.triu(rng.normal(size=(3, 3))) + 6.0 * np.eye(3)
    x = np.zeros((NATOMS + 3, 3))
    x[:-3] = 4.0 * rng.normal(size=(NATOMS, 3))
    x[-3:] = 0.1 * rng.normal(size=(3, 3)) * ECF
    return h0, x


def pair_potential(q):
    """Harmonic springs between all atoms: energy, forces and virial.

    The energy depends on the cell only through the positions, so its virial
    is the plain sum of q (x) f over the atoms, which is symmetric for central
    forces.
    """
    u = 0.0
    f = np.zeros_like(q)
    for i in range(len(q)):
        for j in range(i + 1, len(q)):
            d = q[i] - q[j]
            r = np.linalg.norm(d)
            u += 0.5 * (r - 2.0) ** 2
            fij = -(r - 2.0) * d / r
            f[i] += fij
            f[j] -= fij
    vir = np.einsum("ia,ib->ab", q, f)
    return u, f, vir


def enthalpy(x, h0, pressure):
    q, h, _ = frechet_to_cart(x, h0, ECF)
    return pair_potential(q)[0] + pressure * np.linalg.det(h)


@pytest.mark.parametrize("seed", [0, 1, 2])
@pytest.mark.parametrize("pressure", [0.0, 0.05])
def test_forces_are_minus_enthalpy_gradient(seed, pressure):
    h0, x = make_structure(seed)
    q, h, _ = frechet_to_cart(x, h0, ECF)
    _, f, vir = pair_potential(q)
    g = frechet_forces(f, vir, h, h0, pressure, ECF)

    delta = 1e-5
    g_fd = np.zeros_like(x)
    for idx in np.ndindex(*x.shape):
        xp, xm = x.copy(), x.copy()
        xp[idx] += delta
        xm[idx] -= delta
        g_fd[idx] = -(enthalpy(xp, h0, pressure) - enthalpy(xm, h0, pressure)) / (
            2 * delta
        )
    assert np.allclose(g, g_fd, atol=1e-6 * np.abs(g_fd).max())


@pytest.mark.parametrize("seed", [0, 1])
def test_coordinates_roundtrip(seed):
    h0, x = make_structure(seed)
    q, h, F = frechet_to_cart(x, h0, ECF)
    assert np.allclose(h, F @ h0)
    assert np.allclose(cart_to_frechet(q, h, h0, ECF), x)


@pytest.mark.parametrize("seed", [0, 1])
def test_upper_triangular_rotation(seed):
    h0, x = make_structure(seed)
    q, h, _ = frechet_to_cart(x, h0, ECF)
    h_ut, q_ut, R = to_upper_triangular(h, q)
    assert np.allclose(np.tril(h_ut, -1), 0.0)
    assert np.all(np.diag(h_ut) > 0.0)
    assert np.allclose(R.T @ R, np.eye(3))
    assert np.allclose(R @ h_ut, h)
    assert np.allclose(q_ut @ R.T, q)
    # energy and volume do not change, forces and virial rotate with the frame
    u, f, vir = pair_potential(q)
    u_ut, f_ut, vir_ut = pair_potential(q_ut)
    assert u_ut == pytest.approx(u)
    assert np.linalg.det(h_ut) == pytest.approx(np.linalg.det(h))
    assert np.allclose(f_ut @ R.T, f)
    assert np.allclose(R @ vir_ut @ R.T, vir)


def test_symmetric_virial_from_upper_triangle():
    v = np.arange(9.0).reshape(3, 3)
    v = v + v.T
    assert np.allclose(symmetric_virial(np.triu(v)), v)


@pytest.mark.parametrize("seed", [0, 1])
def test_matches_ase_frechet_cell_filter(seed):
    cellutil = pytest.importorskip("ase._4.optimize.cellutil")
    from ase.stress import full_3x3_to_voigt_6_stress

    h0, x = make_structure(seed)
    q, h, _ = frechet_to_cart(x, h0, ECF)
    rng = np.random.default_rng(seed + 100)
    f = rng.normal(size=(NATOMS, 3))
    stress = rng.normal(size=(3, 3))
    stress = stress + stress.T
    volume = np.linalg.det(h)
    pressure = 0.03

    class AseCell:
        # what CellUtility needs of an ase Cell: rows as lattice vectors
        def __init__(self, rows):
            self.rows = rows
            self.volume = abs(np.linalg.det(rows))

        def __array__(self, *args, **kwargs):
            return self.rows

    util = cellutil.CellUtility(orig_cell=h0.T, mask=None, scalar_pressure=pressure)
    g_ase, _ = util.get_forces_frechet(
        f, full_3x3_to_voigt_6_stress(stress), AseCell(h.T), exp_cell_factor=ECF
    )
    # ASE's stress is +dU/dstrain / V, i-PI's virial is -dU/dstrain
    g_ipi = frechet_forces(f, -volume * stress, h, h0, pressure, ECF)
    assert np.allclose(g_ipi, g_ase)
