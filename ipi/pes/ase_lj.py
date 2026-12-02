"""Lennard-Jones potential from ASE's calculator, with forces and stress"""

from ._ase import ASEDriver

__DRIVER_NAME__ = "ase_lj"
__DRIVER_CLASS__ = "ASELJ_driver"


def _as_bool(value):
    # <ffdirect> parameters arrive as strings, so "False" must not be truthy
    if isinstance(value, str):
        return value.strip().lower() in ("true", "1", "yes")
    return bool(value)


class ASELJ_driver(ASEDriver):
    """
    Lennard-Jones potential computed by ASE's LennardJones calculator. Unlike
    the Fortran driver's LJ, it has a fixed cutoff and handles any periodic
    cell, with no minimum-image restriction, so its stress is consistent with
    its energy also when the cell changes (variable-cell optimization, NPT).

    Parameters are in ASE's units, angstrom and electronvolt. The template is
    any ASE-readable file that gives the chemical species, in the order of the
    atoms in i-PI.

    Command line:
        i-pi-py_driver -m ase_lj -u -o template.xyz,sigma=3.405,epsilon=0.0104,rc=10.0,smooth=True [...]

    Init parameters:
        :param template: string, ASE-readable file with the species
        :param sigma: float, LJ sigma in angstrom (default 1.0)
        :param epsilon: float, LJ well depth in eV (default 1.0)
        :param rc: float, cutoff in angstrom (default 3 sigma)
        :param ro: float, start of the smooth cutoff in angstrom (default 0.66 rc)
        :param smooth: bool, take the energy smoothly to zero between ro and rc,
            so that forces are continuous at the cutoff (default False, which
            only shifts the energy, as ASE does)
    """

    def __init__(
        self,
        template,
        sigma=1.0,
        epsilon=1.0,
        rc=None,
        ro=None,
        smooth=False,
        *args,
        **kwargs,
    ):
        self.lj_parameters = dict(
            sigma=float(sigma),
            epsilon=float(epsilon),
            rc=None if rc is None else float(rc),
            ro=None if ro is None else float(ro),
            smooth=_as_bool(smooth),
        )
        super().__init__(template, *args, **kwargs)

    def check_parameters(self):
        super().check_parameters()
        from ase.calculators.lj import LennardJones

        self.ase_calculator = LennardJones(**self.lj_parameters)
