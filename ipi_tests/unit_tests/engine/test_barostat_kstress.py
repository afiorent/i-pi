"""The path-integral kinetic stress must have the force index first.

The flexible barostat strains the centroids as x_i -> eps_ij x_j, so the work
conjugate to eps_ij is sum f_i (q - qc)_j, the same index order as the force
virial. The transpose has the same trace but the opposite antisymmetric part,
and since the barostat keeps only the upper triangle, a transposed estimator
gives wrong shear forces whenever the ring polymers are delocalized.
"""

from types import SimpleNamespace

import numpy as np
import pytest

from ipi.engine.barostats import Barostat

NATOMS, NBEADS = 4, 3


@pytest.fixture
def rings():
    rng = np.random.default_rng(5)
    q = rng.normal(size=(NBEADS, 3 * NATOMS))
    f = rng.normal(size=(NBEADS, 3 * NATOMS))
    qc = q.mean(axis=0)
    pc = rng.normal(size=3 * NATOMS)
    m = rng.uniform(1, 3, size=NATOMS)
    beads = SimpleNamespace(q=q, qc=qc, pc=pc, m=m, natoms=NATOMS, nbeads=NBEADS)
    forces = SimpleNamespace(f=f, mts_forces=[SimpleNamespace(f=f)])
    baro = Barostat.__new__(Barostat)
    baro.beads, baro.forces, baro.bias, baro.nmtslevels = beads, forces, None, 1
    return baro, q, qc, f, pc, m


def expected(q, qc, f, pc, m):
    """-sum_b f_b,i (q_b - qc)_j, plus the centroid kinetic term on the diagonal."""
    d = (q - qc).reshape(NBEADS, NATOMS, 3)
    fb = f.reshape(NBEADS, NATOMS, 3)
    kst = -np.einsum("bki,bkj->ij", fb, d)
    p = pc.reshape(NATOMS, 3)
    kst += np.diag(np.einsum("ki,k->i", p**2, 1.0 / m)) * NBEADS
    return kst


def test_kstress_mts_is_force_first(rings):
    baro, q, qc, f, pc, m = rings
    kst = expected(q, qc, f, pc, m)
    # the random rings have a large antisymmetric part, so a transposed
    # estimator would fail this
    assert np.abs(kst - kst.T).max() > 1e-1
    assert np.allclose(baro.kstress_mts(0), kst)


def test_get_kstress_matches_upper_triangle(rings):
    baro, q, qc, f, pc, m = rings
    # get_kstress fills only the upper triangle, which is what the barostat uses
    assert np.allclose(baro.get_kstress(), np.triu(expected(q, qc, f, pc, m)))
