"""
Contains classes for different geometry optimization algorithms.

TODO

Algorithms implemented by Michele Ceriotti and Benjamin Helfrecht, 2015
"""

# This file is part of i-PI.
# i-PI Copyright (C) 2014-2015 i-PI developers
# See the "licenses" directory for full license information.


import numpy as np
import time

from ipi.engine.motion import Motion
from ipi.utils.depend import dstrip
from ipi.utils.mintools import (
    min_brent,
    min_approx_batch,
    BFGS,
    BFGSTRM,
    L_BFGS,
    Damped_BFGS,
)
from ipi.utils.messages import verbosity, info
from ipi.utils.units import unit_to_internal
from ipi.utils.cellopt import (
    cart_to_frechet,
    frechet_to_cart,
    frechet_forces,
    symmetric_virial,
    to_upper_triangular,
)

__all__ = ["GeopMotion"]


class GeopMotion(Motion):
    """Geometry optimization class.

    Attributes:
        mode: minimization algorithm to use
        biggest_step: max allowed step size for BFGS/L-BFGS
        old_force: force on previous step
        old_direction: move direction on previous step
        invhessian_bfgs: stored inverse Hessian matrix for BFGS
        hessian_trm: stored  Hessian matrix for trm
        ls_options:
        {tolerance: energy tolerance for exiting minimization algorithm
        iter: maximum number of allowed iterations for minimization algorithm for each MD step
        step: initial step size for steepest descent and conjugate gradient
        adaptive: T/F adaptive step size for steepest descent and conjugate
                gradient}
        tolerances:
        {energy: change in energy tolerance for ending minimization
        force: force/change in force tolerance foe ending minimization
        position: change in position tolerance for ending minimization}
        corrections_lbfgs: number of corrections to be stored for L-BFGS
        scale_lbfgs: Scale choice for the initial hessian.
        qlist_lbfgs: list of previous positions (x_n+1 - x_n) for L-BFGS. Number of entries = corrections_lbfgs
        glist_lbfgs: list of previous gradients (g_n+1 - g_n) for L-BFGS. Number of entries = corrections_lbfgs
    """

    def __init__(
        self,
        fixcom=False,
        fixatoms_dof=None,
        mode="lbfgs",
        exit_on_convergence=True,
        biggest_step=100.0,
        old_pos=np.zeros(0, float),
        old_pot=np.zeros(0, float),
        old_force=np.zeros(0, float),
        old_direction=np.zeros(0, float),
        invhessian_bfgs=np.eye(0, 0, 0, float),
        hessian_trm=np.eye(0, 0, 0, float),
        tr_trm=np.zeros(0, float),
        ls_options={"tolerance": 1e-4, "iter": 100, "step": 1e-3, "adaptive": 1.0},
        tolerances={"energy": 1e-7, "force": 1e-4, "position": 1e-4},
        corrections_lbfgs=6,  # changed to 6 because it's 6 in inputs/motion/geop.py, which overrides it anyways
        scale_lbfgs=1,
        qlist_lbfgs=np.zeros(0, float),
        glist_lbfgs=np.zeros(0, float),
        pressure=0.0,
        exp_cell_factor=0.0,
        hydrostatic_strain=False,
        maxstep_vc=0.0,
        alpha_vc=0.0,
        x_vc=np.zeros(0, float),
        ref_cells_vc=np.zeros(0, float),
    ):
        """Initialises GeopMotion.

        Args:
           fixcom: An optional boolean which decides whether the centre of mass
              motion will be constrained or not. Defaults to False.
        """
        # if len(fixatoms) > 0:
        #     raise ValueError("The optimization algorithm with fixatoms is not implemented. "
        #                      "We stop here. Comment this line and continue only if you know what you are doing")

        super(GeopMotion, self).__init__(fixcom=fixcom, fixatoms_dof=fixatoms_dof)

        # Optimization Options

        self.mode = mode
        self.conv_exit = exit_on_convergence
        self.big_step = biggest_step
        self.tolerances = tolerances
        self.ls_options = ls_options

        #
        self.old_x = old_pos
        self.old_u = old_pot
        self.old_f = old_force
        self.d = old_direction

        # Classes for minimization routines and specific attributes
        if self.mode == "bfgs":
            self.invhessian = invhessian_bfgs
            self.optimizer = BFGSOptimizer()
        elif self.mode == "bfgstrm":
            self.tr = tr_trm
            self.hessian = hessian_trm
            # kept so that reset() can restore the initial trust radius
            self.initial_values = {"tr_trm": tr_trm}
            self.optimizer = BFGSTRMOptimizer()
        elif self.mode == "lbfgs":
            self.corrections = corrections_lbfgs
            self.scale = scale_lbfgs
            self.qlist = qlist_lbfgs
            self.glist = glist_lbfgs
            self.optimizer = LBFGSOptimizer()
        elif self.mode == "sd":
            self.optimizer = SDOptimizer()
        elif self.mode == "cg":
            self.optimizer = CGOptimizer()
        elif self.mode == "cg_rp":
            self.optimizer = CGRPOptimizer()
        elif self.mode == "damped_bfgs":
            self.invhessian = invhessian_bfgs
            self.optimizer = Damped_BFGSOptimizer()
        elif self.mode in ["vc_lbfgs", "vc_cg_rp"]:
            self.corrections = corrections_lbfgs
            self.qlist = qlist_lbfgs
            self.glist = glist_lbfgs
            self.pressure = pressure
            self.exp_cell_factor = exp_cell_factor
            self.hydrostatic_strain = hydrostatic_strain
            self.maxstep_vc = maxstep_vc
            self.alpha_vc = alpha_vc
            self.x_vc = x_vc
            self.ref_cells_vc = ref_cells_vc
            # each bead relaxes its own box, which the system has to create
            # before the forces are bound (see System.bind)
            self.needs_bead_cells = True
            if self.mode == "vc_lbfgs":
                self.optimizer = VCLBFGSOptimizer()
            else:
                self.optimizer = VCCGRPOptimizer()
        else:
            self.optimizer = DummyOptimizer()

    def reset(self):  # necessary for Al6xxx-kmc and for the RPQA smotion
        # zeroes out all memory of previous steps
        self.old_x *= 0.0
        self.old_f *= 0.0
        self.old_u *= 0.0
        self.d *= 0.0

        # and the optimizer's own state, including the `converged` latch
        self.optimizer.reset()

        if self.mode == "bfgs":
            self.invhessian[:] = np.eye(
                len(self.invhessian), len(self.invhessian), 0, float
            )
        # bfgstrm
        elif self.mode == "bfgstrm":
            self.hessian[:] = np.eye(len(self.hessian), len(self.hessian), 0, float)
            self.tr = self.initial_values["tr_trm"]
        # lbfgs
        elif self.mode == "lbfgs":
            # only the history, not corrections/scale: those are options (how
            # many corrections to keep, which scaling to use), not accumulated
            # state. Zeroing them also turned these ints into floats, which
            # then failed to re-parse from a checkpoint.
            self.qlist *= 0.0
            self.glist *= 0.0
        # vc_lbfgs keeps all of its state in the optimizer, and its reset()
        # above already started a fresh relaxation from the current structure

    def bind(self, ens, beads, nm, cell, bforce, prng, omaker):
        """Binds beads, cell, bforce and prng to GeopMotion

        Args:
        beads: The beads object from which the bead positions are taken.
        nm: A normal modes object used to do the normal modes transformation.
        cell: The cell object from which the system box is taken.
        bforce: The forcefield object from which the force and virial are taken.
        prng: The random number generator object which controls random number generation.
        """

        super(GeopMotion, self).bind(ens, beads, nm, cell, bforce, prng, omaker)
        # Binds optimizer
        self.optimizer.bind(self)

        if len(self.fixatoms_dof) == 3 * len(self.beads[0]):
            raise ValueError(
                "All atoms are fixed, geometry won't change. Exiting simulation"
            )

    def step(self, step=None):
        if self.optimizer.converged:
            # if required, exit upon convergence. otherwise just return without action
            if self.conv_exit:
                self.finish(
                    status="success",
                    message="Geometry optimization converged. Exiting simulation",
                )
            else:
                info(
                    "Convergence threshold met. Will carry on but do nothing.",
                    verbosity.high,
                )
        else:
            self.optimizer.step(step)


class LineMapper(object):
    """Creation of the one-dimensional function that will be minimized.
    Used in steepest descent and conjugate gradient minimizers.

    Attributes:
        x0: initial position
        d: move direction
    """

    def __init__(self):
        self.x0 = self.d = None
        self.fcount = 0

    def bind(self, dumop):
        self.dbeads = dumop.beads.clone()
        self.dcell = dumop.cell.clone()
        self.dforces = dumop.forces.clone(self.dbeads, self.dcell)

        self.fixatoms_mask = np.ones(
            3 * dumop.beads.natoms, dtype=bool
        )  # Mask to exclude fixed atoms from 3N-arrays
        if len(dumop.fixatoms_dof) > 0:
            self.fixatoms_mask[dumop.fixatoms_dof] = 0

    def set_dir(self, x0, mdir):
        self.x0 = x0.copy()

        # exclude fixed degrees of freedom and renormalize direction vector to unit length:
        tmp3 = mdir.copy()[:, self.fixatoms_mask]
        self.d = tmp3 / np.sqrt(np.dot(tmp3.flatten(), tmp3.flatten()))
        del tmp3
        if self.x0[:, self.fixatoms_mask].shape != self.d.shape:
            raise ValueError(
                "Incompatible shape of initial value and displacement direction"
            )

    def __call__(self, x):
        """computes energy and gradient for optimization step
        determines new position (x0+d*x)"""

        self.fcount += 1
        self.dbeads.q[:, self.fixatoms_mask] = (
            self.x0[:, self.fixatoms_mask] + self.d * x
        )
        e = self.dforces.pot  # Energy
        g = -np.dot(
            dstrip(self.dforces.f[:, self.fixatoms_mask]).flatten(), self.d.flatten()
        )  # Gradient
        return e, g


class GradientMapper(object):
    """Creation of the multi-dimensional function that will be minimized.
    Used in the BFGS and L-BFGS minimizers.

    Attributes:
        dbeads:   copy of the bead object
        dcell:   copy of the cell object
        dforces: copy of the forces object
    """

    def __init__(self):
        self.fcount = 0
        pass

    def bind(self, dumop):
        self.dbeads = dumop.beads.clone()
        self.dcell = dumop.cell.clone()
        self.dforces = dumop.forces.clone(self.dbeads, self.dcell)

        self.fixatoms_mask = np.ones(
            3 * dumop.beads.natoms, dtype=bool
        )  # Mask to exclude fixed atoms from 3N-arrays
        if len(dumop.fixatoms_dof) > 0:
            self.fixatoms_mask[dumop.fixatoms_dof] = 0

    def __call__(self, x):
        """computes energy and gradient for optimization step"""

        self.fcount += 1
        self.dbeads.q[:, self.fixatoms_mask] = x
        e = self.dforces.pot  # Energy
        g = -self.dforces.f[:, self.fixatoms_mask]  # Gradient
        return e, g


class GradientMapperRP(GradientMapper):
    """Same as GradientMapper, but returns the potential energy of each bead
    separately instead of the sum over all beads. Used by optimizers that
    treat each bead as an independent structure (e.g. CGRPOptimizer)."""

    def __call__(self, x):
        """computes per-bead energy and gradient for optimization step"""

        self.fcount += 1
        self.dbeads.q[:, self.fixatoms_mask] = x
        e = dstrip(self.dforces.pots).copy()  # Energy, one entry per bead
        g = -self.dforces.f[:, self.fixatoms_mask]  # Gradient
        return e, g


class DummyOptimizer:
    """Dummy class for all optimization classes"""

    def __init__(self):
        """initialises object for LineMapper (1-d function)
        and for GradientMapper (multi-dimensional function)
        """

        self.lm = LineMapper()
        self.gm = GradientMapper()
        self.converged = False

    def step(self, step=None):
        """Dummy simulation time step which does nothing."""
        pass

    def reset(self):
        """Forgets that a previous minimization ever converged.

        `converged` is a latch: exitstep() only ever sets it True. Anything that
        runs the same optimizer for several independent minimizations (the KMC
        driver, the RPQA smotion) has to clear it, or every relaxation after the
        first is a no-op. Subclasses with per-bead or line-search state of their
        own extend this.
        """
        self.converged = False

    def bind(self, geop):
        """
        bind optimization options and call bind function
        of LineMapper and GradientMapper (get beads, cell,forces)
        check whether force size, direction size and inverse Hessian size
        from previous step match system size
        """
        self.beads = geop.beads
        self.cell = geop.cell
        self.forces = geop.forces
        self.fixcom = geop.fixcom
        self.fixatoms_dof = geop.fixatoms_dof

        self.mode = geop.mode
        self.tolerances = geop.tolerances

        # Check for very tight tolerances

        if self.tolerances["position"] < 1e-7:
            raise ValueError(
                "The position tolerance is too small for any typical calculation. "
                "We stop here. Comment this line and continue only if you know what you are doing"
            )
        if self.tolerances["force"] < 1e-7:
            raise ValueError(
                "The force tolerance is too small for any typical calculation. "
                "We stop here. Comment this line and continue only if you know what you are doing"
            )
        if self.tolerances["energy"] < 1e-10:
            raise ValueError(
                "The energy tolerance is too small for any typical calculation. "
                "We stop here. Comment this line and continue only if you know what you are doing"
            )

        # The resize action must be done before the bind
        if geop.old_x.size != self.beads.q.size:
            if geop.old_x.size == 0:
                geop.old_x = np.zeros((self.beads.nbeads, 3 * self.beads.natoms), float)
            else:
                raise ValueError(
                    "Conjugate gradient position size does not match system size"
                )
        if geop.old_u.size != 1:
            if geop.old_u.size == 0:
                geop.old_u = np.zeros(1, float)
            else:
                raise ValueError("Conjugate gradient has weird potential (size != 1)")
        if geop.old_f.size != self.beads.q.size:
            if geop.old_f.size == 0:
                geop.old_f = np.zeros((self.beads.nbeads, 3 * self.beads.natoms), float)
            else:
                raise ValueError(
                    "Conjugate gradient force size does not match system size"
                )
        if geop.d.size != self.beads.q.size:
            if geop.d.size == 0:
                geop.d = np.zeros((self.beads.nbeads, 3 * self.beads.natoms), float)
            else:
                raise ValueError(
                    "Conjugate gradient direction size does not match system size"
                )

        self.old_x = geop.old_x
        self.old_u = geop.old_u
        self.old_f = geop.old_f
        self.d = geop.d

    def exitstep(self, fx, u0, x):
        """Exits the simulation step. Computes time, checks for convergence."""

        info(" @GEOP: Updating bead positions", verbosity.debug)
        self.qtime += time.time()

        if len(self.fixatoms_dof) > 0:
            ftmp = self.forces.f.copy()
            for dqb in ftmp:
                dqb[self.fixatoms_dof] = 0.0
            fmax = np.amax(np.absolute(ftmp))
        else:
            fmax = np.amax(np.absolute(self.forces.f))

        e = np.absolute((fx - u0) / self.beads.natoms)
        info("@GEOP", verbosity.medium)
        self.tolerances["position"]
        info("   Current energy             %e" % (fx))
        info(
            "   Position displacement      %e  Tolerance %e"
            % (x.item(), self.tolerances["position"]),
            verbosity.medium,
        )
        info(
            "   Max force component        %e  Tolerance %e"
            % (fmax.item(), self.tolerances["force"]),
            verbosity.medium,
        )
        info(
            "   Energy difference per atom %e  Tolerance %e"
            % (e.item(), self.tolerances["energy"]),
            verbosity.medium,
        )

        if np.linalg.norm(self.forces.f.flatten() - self.old_f.flatten()) <= 1e-20:
            info(
                "Something went wrong, the forces are not changing anymore."
                " This could be due to an overly small tolerance threshold "
                "that makes no physical sense. Please check if you are able "
                "to reach such accuracy with your force evaluation"
                " code (client)."
            )

        if (
            (np.absolute((fx - u0) / self.beads.natoms) <= self.tolerances["energy"])
            and (fmax <= self.tolerances["force"])
            and (x <= self.tolerances["position"])
        ):
            self.converged = True


class BFGSOptimizer(DummyOptimizer):
    """BFGS Minimization"""

    def bind(self, geop):
        # call bind function from DummyOptimizer
        super(BFGSOptimizer, self).bind(geop)

        if geop.invhessian.size != (self.beads.q.size * self.beads.q.size):
            if geop.invhessian.size == 0:
                geop.invhessian = np.eye(self.beads.q.size, self.beads.q.size, 0, float)
            else:
                raise ValueError("Inverse Hessian size does not match system size")

        self.invhessian = geop.invhessian
        self.gm.bind(self)
        self.big_step = geop.big_step
        self.ls_options = geop.ls_options

    def step(self, step=None):
        """Does one simulation time step.
        Attributes:
        qtime: The time taken in updating the positions.
        """

        self.qtime = -time.time()
        info("\nMD STEP %d" % step, verbosity.debug)

        if step == 0:
            info(" @GEOP: Initializing BFGS", verbosity.debug)
            self.d += dstrip(self.forces.f) / np.sqrt(
                np.dot(self.forces.f.flatten(), self.forces.f.flatten())
            )

            if len(self.fixatoms_dof) > 0:
                for dqb in self.d:
                    dqb[self.fixatoms_dof] = 0.0

        self.old_x[:] = self.beads.q
        self.old_u[:] = self.forces.pot
        self.old_f[:] = self.forces.f

        if len(self.fixatoms_dof) > 0:
            for dqb in self.old_f:
                dqb[self.fixatoms_dof] = 0.0

            fdf0 = (self.old_u, -self.old_f[:, self.gm.fixatoms_mask])

            # Reduce dimensionality
            masked_old_x = self.old_x[:, self.gm.fixatoms_mask]
            masked_d = self.d[:, self.gm.fixatoms_mask]
            masked_invhessian = self.invhessian[
                np.ix_(self.gm.fixatoms_mask, self.gm.fixatoms_mask)
            ]

            # Do one iteration of BFGS
            # The invhessian and the directions are updated inside.
            # Everything passed inside BFGS() in masked form, including the invhessian
            BFGS(
                masked_old_x,
                masked_d,
                self.gm,
                fdf0,
                masked_invhessian,
                self.big_step,
                self.ls_options["tolerance"] * self.tolerances["energy"],
                self.ls_options["iter"],
            )

            # Restore dimensionality of d and invhessian
            self.d[:, self.gm.fixatoms_mask] = masked_d
            self.invhessian[np.ix_(self.gm.fixatoms_mask, self.gm.fixatoms_mask)] = (
                masked_invhessian
            )

        else:
            fdf0 = (self.old_u, -self.old_f)

            # Do one iteration of BFGS
            # The invhessian and the directions are updated inside.
            BFGS(
                self.old_x,
                self.d,
                self.gm,
                fdf0,
                self.invhessian,
                self.big_step,
                self.ls_options["tolerance"] * self.tolerances["energy"],
                self.ls_options["iter"],
            )

        info("   Number of force calls: %d" % (self.gm.fcount))
        self.gm.fcount = 0
        # Update positions and forces
        self.beads.q = self.gm.dbeads.q
        self.forces.transfer_forces(
            self.gm.dforces
        )  # This forces the update of the forces

        # Exit simulation step
        d_x_max = np.amax(np.absolute(np.subtract(self.beads.q, self.old_x)))
        self.exitstep(self.forces.pot, self.old_u, d_x_max)


class BFGSTRMOptimizer(DummyOptimizer):
    """BFGSTRM Minimization with Trust Radius Method."""

    def bind(self, geop):
        # call bind function from DummyOptimizer
        super(BFGSTRMOptimizer, self).bind(geop)

        if geop.hessian.size != (self.beads.q.size * self.beads.q.size):
            if geop.hessian.size == 0:
                geop.hessian = np.eye(self.beads.q.size, self.beads.q.size, 0, float)
            else:
                raise ValueError("Hessian size does not match system size")

        self.hessian = geop.hessian
        if geop.tr.size == 0:
            geop.tr = np.array([0.4])
        self.tr = geop.tr
        self.gm.bind(self)
        self.big_step = geop.big_step

    def step(self, step=None):
        """Does one simulation time step.

        Attributes:
        qtime : The time taken in updating the real positions.
        tr    : current trust radius
        """

        self.qtime = -time.time()
        info("\nMD STEP %d" % step, verbosity.debug)

        if step == 0:
            info(" @GEOP: Initializing BFGSTRM", verbosity.debug)
        self.old_x[:] = self.beads.q
        self.old_u[:] = self.forces.pot
        self.old_f[:] = self.forces.f

        if len(self.fixatoms_dof) > 0:
            for dqb in self.old_f:
                dqb[self.fixatoms_dof] = 0.0

            # Reduce dimensionality
            masked_old_x = self.old_x[:, self.gm.fixatoms_mask]
            masked_hessian = self.hessian[
                np.ix_(self.gm.fixatoms_mask, self.gm.fixatoms_mask)
            ]

            # Do one iteration of BFGSTRM.
            # The Hessian is updated inside. Everything is passed inside BFGSTRM() in masked form, including the Hessian
            BFGSTRM(
                masked_old_x,
                self.old_u,
                self.old_f[:, self.gm.fixatoms_mask],
                masked_hessian,
                self.tr,
                self.gm,
                self.big_step,
            )

            # Restore dimensionality of the hessian
            self.hessian[np.ix_(self.gm.fixatoms_mask, self.gm.fixatoms_mask)] = (
                masked_hessian
            )
        else:
            # Make one step. ( A step is finished when a movement is accepted)
            BFGSTRM(
                self.old_x,
                self.old_u,
                self.old_f,
                self.hessian,
                self.tr,
                self.gm,
                self.big_step,
            )

        info("   Number of force calls: %d" % (self.gm.fcount))
        self.gm.fcount = 0
        # Update positions and forces
        self.beads.q = self.gm.dbeads.q
        self.forces.transfer_forces(
            self.gm.dforces
        )  # This forces the update of the forces

        # Exit simulation step
        d_x_max = np.amax(np.absolute(np.subtract(self.beads.q, self.old_x)))
        self.exitstep(self.forces.pot, self.old_u, d_x_max)


# ---------------------------------------------------------------------------------------


class LBFGSOptimizer(DummyOptimizer):
    """L-BFGS Minimization: Note that the accuracy you can achieve with this method depends
    on how many ''corrections'' you store (default is 5)."""

    def bind(self, geop):
        # call bind function from DummyOptimizer
        super(LBFGSOptimizer, self).bind(geop)

        self.corrections = geop.corrections
        self.gm.bind(self)
        self.big_step = geop.big_step
        self.ls_options = geop.ls_options

        if geop.qlist.size != (self.corrections * self.beads.q.size):
            if geop.qlist.size == 0:
                geop.qlist = np.zeros((self.corrections, self.beads.q.size), float)
            else:
                raise ValueError("qlist size does not match system size")
        if geop.glist.size != (self.corrections * self.beads.q.size):
            if geop.glist.size == 0:
                geop.glist = np.zeros((self.corrections, self.beads.q.size), float)
            else:
                raise ValueError("qlist size does not match system size")

        self.qlist = geop.qlist
        self.glist = geop.glist

        if geop.scale not in [0, 1, 2]:
            raise ValueError("Scale option is not valid")

        self.scale = geop.scale

    def step(self, step=None):
        """Does one simulation time step
        Attributes:
        ttime: The time taken in applying the thermostat steps.
        """

        self.qtime = -time.time()

        info("\nMD STEP %d" % step, verbosity.debug)

        if step == 0:
            info(" @GEOP: Initializing L-BFGS", verbosity.debug)
            self.d += dstrip(self.forces.f) / np.sqrt(
                np.dot(self.forces.f.flatten(), self.forces.f.flatten())
            )

        self.old_x[:] = self.beads.q
        self.old_u[:] = self.forces.pot
        self.old_f[:] = self.forces.f

        if len(self.fixatoms_dof) > 0:
            for dqb in self.old_f:
                dqb[self.fixatoms_dof] = 0.0

            # Reduce the dimensionality
            masked_old_x = self.old_x[:, self.gm.fixatoms_mask]
            masked_d = self.d[:, self.gm.fixatoms_mask]
            # self.gm is reduced inside its __init__() and __call__() functions
            masked_qlist = self.qlist[:, self.gm.fixatoms_mask]
            masked_glist = self.glist[:, self.gm.fixatoms_mask]
            fdf0 = (self.old_u, -self.old_f[:, self.gm.fixatoms_mask])

            # We update everything within L_BFGS (and all other calls).
            L_BFGS(
                masked_old_x,
                masked_d,
                self.gm,
                masked_qlist,
                masked_glist,
                fdf0,
                self.big_step,
                self.ls_options["tolerance"] * self.tolerances["energy"],
                self.ls_options["iter"],
                self.corrections,
                self.scale,
                step,
            )

            # Restore the dimensionality
            self.d[:, self.gm.fixatoms_mask] = masked_d
            self.qlist[:, self.gm.fixatoms_mask] = masked_qlist
            self.glist[:, self.gm.fixatoms_mask] = masked_glist

        else:
            fdf0 = (self.old_u, -self.old_f)

            # We update everything  within L_BFGS (and all other calls).
            L_BFGS(
                self.old_x,
                self.d,
                self.gm,
                self.qlist,
                self.glist,
                fdf0,
                self.big_step,
                self.ls_options["tolerance"] * self.tolerances["energy"],
                self.ls_options["iter"],
                self.corrections,
                self.scale,
                step,
            )

        info("   Number of force calls: %d" % (self.gm.fcount))
        self.gm.fcount = 0

        # Update positions and forces
        self.beads.q = self.gm.dbeads.q
        self.forces.transfer_forces(
            self.gm.dforces
        )  # This forces the update of the forces

        # Exit simulation step
        d_x_max = np.amax(np.absolute(np.subtract(self.beads.q, self.old_x)))
        self.exitstep(self.forces.pot, self.old_u, d_x_max)


class Damped_BFGSOptimizer(DummyOptimizer):
    """Damped BFGS Minimization according to
    the Procedure 18.2 in Nocedal-Wright (2nd ed, ISBN-13: 978-0387-30303-1).
    It is meant to be used in NEB only.
    One of the differences is that it uses neither TRM
    nor line search, because the potential is ill-defined for NEB.
    It just takes the step suggested from invhessian and force
    and downscales it if it's too big.
    Therefore it's MUCH WORSE than the other BFGS versions for geometry optimization.
    It is kept here for testing mainly, to prove that
    the algorithm works for optimization problems.
    """

    def bind(self, geop):
        # call bind function from DummyOptimizer
        super(Damped_BFGSOptimizer, self).bind(geop)

        if geop.invhessian.size != (self.beads.q.size * self.beads.q.size):
            if geop.invhessian.size == 0:
                geop.invhessian = np.eye(self.beads.q.size, self.beads.q.size, 0, float)
            else:
                raise ValueError("Inverse Hessian size does not match system size")

        self.invhessian = geop.invhessian
        self.gm.bind(self)
        self.big_step = geop.big_step
        self.ls_options = geop.ls_options

    def step(self, step=None):
        """Does one simulation time step.
        Attributes:
        qtime: The time taken in updating the positions.
        """

        self.qtime = -time.time()
        info("\nMD STEP %d" % step, verbosity.debug)

        self.old_x[:] = self.beads.q
        self.old_u[:] = self.forces.pot
        self.old_f[:] = self.forces.f

        if len(self.fixatoms_dof) > 0:
            for dqb in self.old_f:
                dqb[self.fixatoms_dof] = 0.0

            fdf0 = (self.old_u, -self.old_f[:, self.gm.fixatoms_mask])

            # Reduce dimensionality
            masked_old_x = self.old_x[:, self.gm.fixatoms_mask]
            masked_invhessian = self.invhessian[
                np.ix_(self.gm.fixatoms_mask, self.gm.fixatoms_mask)
            ]

            # Do one iteration of Damped_BFGS
            # The invhessian and the directions are updated inside.
            # Everything passed inside Damped_BFGS() in masked form, including the invhessian
            Damped_BFGS(
                masked_old_x,
                self.gm,
                fdf0,
                masked_invhessian,
                self.big_step,
            )

            # Restore dimensionality of the invhessian
            self.invhessian[np.ix_(self.gm.fixatoms_mask, self.gm.fixatoms_mask)] = (
                masked_invhessian
            )

        else:
            fdf0 = (self.old_u, -self.old_f)

            # Do one iteration of Damped_BFGS
            # The invhessian and the directions are updated inside.
            Damped_BFGS(
                self.old_x,
                self.gm,
                fdf0,
                self.invhessian,
                self.big_step,
            )

        info("   Number of force calls: %d" % (self.gm.fcount))
        self.gm.fcount = 0
        # Update positions
        self.beads.q = self.gm.dbeads.q
        # This enforces the update of the forces
        self.forces.transfer_forces(self.gm.dforces)

        # Exit simulation step
        d_x_max = np.amax(np.absolute(np.subtract(self.beads.q, self.old_x)))
        self.exitstep(self.forces.pot, self.old_u, d_x_max)


class SDOptimizer(DummyOptimizer):
    """
    Steepest descent minimization
    dq1 = direction of steepest descent
    dq1_unit = unit vector of dq1
    """

    def bind(self, geop):
        # call bind function from DummyOptimizer
        super(SDOptimizer, self).bind(geop)
        self.lm.bind(self)
        self.ls_options = geop.ls_options

    def step(self, step=None):
        """Does one simulation time step
        Attributes:
        ttime: The time taken in applying the thermostat steps.
        """

        self.qtime = -time.time()
        info("\nMD STEP %d" % step, verbosity.debug)

        # Store previous forces for warning exit condition
        self.old_f[:] = self.forces.f

        # Check for fixatoms
        if len(self.fixatoms_dof) > 0:
            for dqb in self.old_f:
                dqb[self.fixatoms_dof] = 0.0

        dq1 = dstrip(self.old_f)

        # Move direction for steepest descent
        dq1_unit = dq1 / np.sqrt(np.dot(dq1.flatten(), dq1.flatten()))
        info(" @GEOP: Determined SD direction", verbosity.debug)

        # Set position and direction inside the mapper
        self.lm.set_dir(dstrip(self.beads.q), dq1_unit)

        # Reuse initial value since we have energy and forces already
        u0, du0 = (
            self.forces.pot.copy(),
            np.dot(dstrip(self.forces.f.flatten()), dq1_unit.flatten()),
        )

        # Do one SD iteration; return positions and energy
        # (x, fx,dfx) = min_brent(self.lm, fdf0=(u0, du0), x0=0.0,  #DELETE
        min_brent(
            self.lm,
            fdf0=(u0, du0),
            x0=0.0,
            tol=self.ls_options["tolerance"] * self.tolerances["energy"],
            itmax=self.ls_options["iter"],
            init_step=self.ls_options["step"],
        )
        info("   Number of force calls: %d" % (self.lm.fcount))
        self.lm.fcount = 0

        # Update positions and forces
        self.beads.q = self.lm.dbeads.q
        self.forces.transfer_forces(
            self.lm.dforces
        )  # This forces the update of the forces

        d_x = np.absolute(np.subtract(self.beads.q, self.lm.x0))
        x = np.linalg.norm(d_x)
        # Automatically adapt the search step for the next iteration.
        # Relaxes better with very small step --> multiply by factor of 0.1 or 0.01

        self.ls_options["step"] = (
            0.1 * x * self.ls_options["adaptive"]
            + (1 - self.ls_options["adaptive"]) * self.ls_options["step"]
        )

        # Exit simulation step
        d_x_max = np.amax(np.absolute(d_x))
        self.exitstep(self.forces.pot, u0, d_x_max)


class CGOptimizer(DummyOptimizer):
    """
    Conjugate gradient, Polak-Ribiere
    gradf1: force at current atom position
    gradf0: force at previous atom position
    dq1 = direction to move
    dq0 = previous direction
    dq1_unit = unit vector of dq1
    """

    def bind(self, geop):
        # call bind function from DummyOptimizer
        super(CGOptimizer, self).bind(geop)
        self.lm.bind(self)
        self.ls_options = geop.ls_options

    def step(self, step=None):
        """Does one simulation time step
        Attributes:
        ptime: The time taken in updating the velocities.
        qtime: The time taken in updating the positions.
        ttime: The time taken in applying the thermostat steps.
        """

        self.ptime = 0.0
        self.ttime = 0.0
        self.qtime = -time.time()

        info("\nMD STEP %d" % step, verbosity.debug)

        if step == 0:
            gradf1 = dq1 = dstrip(self.forces.f)

            # Move direction for 1st conjugate gradient step
            dq1_unit = dq1 / np.sqrt(np.dot(gradf1.flatten(), gradf1.flatten()))
            info(" @GEOP: Determined SD direction", verbosity.debug)

        else:
            gradf0 = self.old_f
            dq0 = self.d
            gradf1 = dstrip(self.forces.f)
            beta = np.dot((gradf1.flatten() - gradf0.flatten()), gradf1.flatten()) / (
                np.dot(gradf0.flatten(), gradf0.flatten())
            )
            dq1 = gradf1 + max(0.0, beta) * dq0
            dq1_unit = dq1 / np.sqrt(np.dot(dq1.flatten(), dq1.flatten()))
            info(" @GEOP: Determined CG direction", verbosity.debug)

        # Store force and direction for next CG step
        self.d[:] = dq1
        self.old_f[:] = gradf1

        if len(self.fixatoms_dof) > 0:
            for dqb in dq1_unit:
                dqb[self.fixatoms_dof] = 0.0

        self.lm.set_dir(dstrip(self.beads.q), dq1_unit)

        # Reuse initial value since we have energy and forces already
        u0, du0 = (
            self.forces.pot.copy(),
            np.dot(dstrip(self.forces.f.flatten()), dq1_unit.flatten()),
        )

        # Do one CG iteration; return positions and energy
        min_brent(
            self.lm,
            fdf0=(u0, du0),
            x0=0.0,
            tol=self.ls_options["tolerance"] * self.tolerances["energy"],
            itmax=self.ls_options["iter"],
            init_step=self.ls_options["step"],
        )
        info("   Number of force calls: %d" % (self.lm.fcount))
        self.lm.fcount = 0

        # Update positions and forces
        self.beads.q = self.lm.dbeads.q
        self.forces.transfer_forces(
            self.lm.dforces
        )  # This forces the update of the forces

        d_x = np.absolute(np.subtract(self.beads.q, self.lm.x0))
        x = np.linalg.norm(d_x)
        # Automatically adapt the search step for the next iteration.
        # Relaxes better with very small step --> multiply by factor of 0.1 or 0.01

        self.ls_options["step"] = (
            0.1 * x * self.ls_options["adaptive"]
            + (1 - self.ls_options["adaptive"]) * self.ls_options["step"]
        )

        # Exit simulation step
        d_x_max = np.amax(np.absolute(d_x))
        self.exitstep(self.forces.pot, u0, d_x_max)


class CGRPOptimizer(DummyOptimizer):
    """Conjugate gradient, Polak-Ribiere, treating each bead as an
    independent structure (no ring-polymer spring coupling). Unlike
    CGOptimizer, which flattens all beads into one vector and so uses a
    single global direction and step length, each bead here gets its own CG
    direction and its own line-search step, while all beads' force
    evaluations stay batched into a single call per line-search iteration.

    The per-bead trial step is *adaptive*: it is carried across steps and
    doubled whenever Armijo accepts on the first try, otherwise it inherits
    whatever the backtracking accepted. Without this the search direction is
    a unit vector and the trial step is a fixed constant, so a step that is
    always accepted never grows and the optimizer crawls at
    ls_options["step"] bohr per iteration.

    Beads that meet the tolerances are frozen (given a zero direction) and
    latched as converged. This is not a micro-optimisation, it is what makes
    the batched line search viable. Every fdf() call re-evaluates the whole
    batch, because taint in the depend graph is not bead-resolved, so one
    optimizer step costs max(trials) * nbeads force evaluations rather than
    sum(trials). A converged bead has a vanishing gradient, so the Armijo
    condition can never be satisfied against numerical noise and it
    backtracks all the way down to alamin -- around 11 trials -- on every
    step, setting max(trials) for the whole batch. Measured on the RPQA
    relax stages, freezing takes the mean trials per bead from 4.27 to 1.38
    and the total cost from 89312 to 18144 force evaluations (a 4.9x
    difference), for a ~0.0005 eV difference in the intermediate minima and
    none in the final ones.

    This is an experimental mode (mode="cg_rp"), kept separate from "cg" so
    the two can be compared directly; it does not support checkpoint restart
    of the per-bead previous potential, trial step or converged mask (all
    recomputed fresh on (re)start).
    """

    # trial-step growth per accepted-on-first-try iteration, and the floor
    # it is never allowed to collapse below (so a bead that has to backtrack
    # hard can still recover within a few steps)
    ls_growth = 2.0
    ls_floor = 1.0e-8

    def bind(self, geop):
        # call bind function from DummyOptimizer
        super(CGRPOptimizer, self).bind(geop)
        self.gm = GradientMapperRP()
        self.gm.bind(self)
        self.ls_options = geop.ls_options
        self.big_step = geop.big_step
        self.reset()

    def reset(self):
        """Clears the per-bead state on top of the `converged` latch.

        old_u_beads is the sentinel for "first iteration" (this optimizer keys
        on it rather than on step == 0), alam is the adapted per-bead trial
        step, and active is the converged-bead mask -- all three are latched
        across a minimization and would otherwise make a second one a no-op.
        """
        super(CGRPOptimizer, self).reset()
        self.old_u_beads = None
        # per-bead trial step, seeded from ls_options and adapted from there
        self.alam = np.full(self.beads.nbeads, self.ls_options["step"], dtype=float)
        # beads still being optimized; frozen ones keep a zero direction
        self.active = np.ones(self.beads.nbeads, dtype=bool)

    def step(self, step=None):
        """Does one simulation time step: one Polak-Ribiere CG iteration,
        independently per bead."""

        self.qtime = -time.time()
        info("\nMD STEP %d" % step, verbosity.debug)

        if self.old_u_beads is None:
            gradf1 = dq1 = dstrip(self.forces.f)
            self.old_u_beads = dstrip(self.forces.pots).copy()
            info(" @GEOP: Determined SD direction", verbosity.debug)
        else:
            gradf0 = self.old_f
            dq0 = self.d
            gradf1 = dstrip(self.forces.f)
            num = np.einsum("bi,bi->b", gradf1 - gradf0, gradf1)
            den = np.einsum("bi,bi->b", gradf0, gradf0)
            beta = np.maximum(
                0.0, np.divide(num, den, out=np.zeros_like(num), where=den > 0)
            )
            dq1 = gradf1 + beta[:, None] * dq0
            # Polak-Ribiere with beta>=0 usually gives a descent direction,
            # but not always; fall back to steepest descent for any bead
            # whose CG direction points uphill, which no step length fixes.
            uphill = np.einsum("bi,bi->b", dq1, gradf1) <= 0.0
            if np.any(uphill):
                dq1[uphill] = gradf1[uphill]
                info(
                    " @GEOP: reset %d bead(s) to SD direction" % np.sum(uphill),
                    verbosity.debug,
                )
            info(" @GEOP: Determined CG direction", verbosity.debug)

        # Store force and direction for next CG step
        self.d[:] = dq1
        self.old_f[:] = gradf1

        # Per-bead unit direction, so that the trial step in alam is directly
        # a displacement in bohr and can be compared against big_step.
        norms = np.linalg.norm(dq1, axis=1, keepdims=True)
        dq1_unit = np.divide(dq1, norms, out=np.zeros_like(dq1), where=norms > 1e-30)

        if len(self.fixatoms_dof) > 0:
            for dqb in dq1_unit:
                dqb[self.fixatoms_dof] = 0.0

        # Freeze converged beads: a zero direction is accepted by the line
        # search on its first trial, so they cost no extra batch iterations.
        dq1_unit[~self.active] = 0.0

        x0 = dstrip(self.beads.q)[:, self.gm.fixatoms_mask]
        d0 = dq1_unit[:, self.gm.fixatoms_mask]
        f0 = self.old_u_beads
        df0 = -dstrip(self.forces.f)[:, self.gm.fixatoms_mask]

        # One CG iteration per bead, each with its own adapted trial step
        x_new, f_new, g_new, alam_used, ntrial = min_approx_batch(
            self.gm,
            x0,
            (f0, df0),
            d0,
            self.big_step,
            self.ls_options["tolerance"] * self.tolerances["energy"],
            self.ls_options["iter"],
            init_alam=self.alam,
        )
        info("   Number of force calls: %d" % (self.gm.fcount))
        # Every fdf() call re-evaluates the whole batch (taint in the depend
        # graph is not bead-resolved), so a step costs max(ntrial) * nbeads
        # force evaluations even though the beads only needed mean(ntrial)
        # each. The gap between these two is wasted work.
        info(
            "   line search trials per bead: mean %.2f, max %d"
            % (ntrial.mean(), ntrial.max()),
            verbosity.medium,
        )
        self.gm.fcount = 0

        # Adapt the per-bead trial step for the next iteration: reward a step
        # that was accepted immediately (it may have been too timid), and
        # otherwise carry over whatever the backtracking settled on. Beads
        # that made no progress at all (alam_used == 0) shrink instead.
        accepted_first = (ntrial == 1) & (alam_used > 0.0)
        next_alam = np.where(alam_used > 0.0, alam_used, 0.1 * self.alam)
        next_alam[accepted_first] *= self.ls_growth
        self.alam = np.clip(next_alam, self.ls_floor, self.big_step)

        # Update positions and forces
        self.beads.q = self.gm.dbeads.q
        self.forces.transfer_forces(
            self.gm.dforces
        )  # This forces the update of the forces

        # Per-bead convergence check, correctly normalized per bead unlike the
        # shared exitstep() used by the other modes.
        d_x = np.absolute(x_new - x0)
        fmax = np.amax(np.absolute(g_new), axis=1)
        de = np.absolute(f_new - f0) / self.beads.natoms
        bead_converged = (
            (de <= self.tolerances["energy"])
            & (fmax <= self.tolerances["force"])
            & (np.amax(d_x, axis=1) <= self.tolerances["position"])
        )
        self.old_u_beads[:] = f_new

        for k in np.where(self.active & bead_converged)[0]:
            info(" @GEOP: bead %d converged" % k, verbosity.debug)
        self.active[self.active & bead_converged] = False
        self.converged = not self.active.any()

        self.qtime += time.time()
        info(
            "   %d/%d beads converged, max|f| %e, max step %e"
            % (
                np.sum(~self.active),
                self.beads.nbeads,
                np.amax(fmax),
                np.amax(d_x),
            ),
            verbosity.medium,
        )


class VCOptimizer(DummyOptimizer):
    """Common machinery of the variable-cell optimizers, which relax each bead
    and its own cell under an external hydrostatic pressure.

    Every bead minimizes its own enthalpy H = U + P V; the ring-polymer
    springs play no role, as in the other geometry optimizers. Atoms and cell
    are relaxed together in the generalized coordinates of ASE's
    FrechetCellFilter (see ipi/utils/cellopt.py). Each bead has its own cell,
    and all beads are evaluated in one batched force call. A bead is
    converged, and frozen, once its largest generalized force (atom forces and
    cell forces, as 3-vectors) is below the force tolerance; the energy and
    position tolerances are not used, like in ASE.

    The optimizer state is the generalized coordinates, not the beads: bead
    positions and cells are rotated into i-PI's upper-triangular frame for the
    force evaluation, and that rotation must not leak back into the
    deformation gradient. It is therefore checkpointed explicitly (x_vc and
    ref_cells_vc), together with whatever state the subclass keeps.
    """

    # restart arrays of the subclass beyond x_vc and ref_cells_vc, as
    # (attribute of GeopMotion, shape in units of (nbeads, ndof, memory))
    restart_arrays = []

    def bind(self, geop):
        # DummyOptimizer.bind resizes the restart arrays to the size of the
        # beads, which does not fit the extra cell coordinates; only the plain
        # attributes are taken from it here
        self.beads = geop.beads
        self.cell = geop.cell
        self.forces = geop.forces
        self.fixcom = geop.fixcom
        self.fixatoms_dof = geop.fixatoms_dof
        self.mode = geop.mode
        self.tolerances = geop.tolerances
        self.geop = geop

        if len(self.fixatoms_dof) > 0:
            raise ValueError("fixatoms is not supported by the variable-cell optimizer")
        self.bead_cells = self.forces.bead_cells
        if self.bead_cells is None:
            raise ValueError(
                "The variable-cell optimizer needs one cell per bead, but the "
                "system did not create them"
            )

        self.nbeads = self.beads.nbeads
        self.natoms = self.beads.natoms
        self.ndof = 3 * (self.natoms + 3)
        self.pressure = geop.pressure
        self.hydrostatic = geop.hydrostatic_strain

        # the defaults are those of ASE (exp_cell_factor = number of atoms,
        # maxstep = 0.2 A), with ASE's unit of length, the angstrom, carried
        # into the cell coordinates so that the scales of atoms and cell match
        # those of an ASE run
        angstrom = unit_to_internal("length", "angstrom", 1.0)
        self.ecf = geop.exp_cell_factor
        if self.ecf <= 0.0:
            self.ecf = self.natoms * angstrom
        self.maxstep = geop.maxstep_vc
        if self.maxstep <= 0.0:
            self.maxstep = 0.2 * angstrom

    def restore_or_reset(self):
        """Starts from the checkpointed state if there is one, or afresh."""
        geop = self.geop
        if geop.x_vc.size == 0:
            self.reset()
            return
        nb, nd = self.nbeads, self.ndof
        # the arrays come back flattened from the checkpoint
        for name, shape in [
            ("x_vc", (nb, nd)),
            ("ref_cells_vc", (nb, 3, 3)),
        ] + [(name, shape(nb, nd)) for name, shape in self.restart_arrays]:
            arr = getattr(geop, name)
            if arr.size != np.prod(shape):
                raise ValueError(
                    "Restart array %s of the variable-cell optimizer has "
                    "size %d, expected %d" % (name, arr.size, np.prod(shape))
                )
            setattr(geop, name, np.asarray(arr, float).reshape(shape).copy())
        self.converged = False
        self.active = np.ones(nb, dtype=bool)
        self._set_structures()

    def reset(self):
        """Starts a fresh relaxation from the current beads and bead cells.

        The current cells become the reference cells (F = 1), the converged
        mask is cleared, and the subclass state is zeroed.
        """
        super(VCOptimizer, self).reset()
        geop = self.geop
        nb, nd = self.nbeads, self.ndof

        geop.ref_cells_vc = np.array([dstrip(c.h).copy() for c in self.bead_cells])
        q = dstrip(self.beads.q).reshape(nb, self.natoms, 3)
        geop.x_vc = np.array(
            [
                cart_to_frechet(
                    q[b], geop.ref_cells_vc[b], geop.ref_cells_vc[b], self.ecf
                )
                for b in range(nb)
            ]
        ).reshape(nb, nd)
        for name, shape in self.restart_arrays:
            setattr(geop, name, np.zeros(shape(nb, nd)))
        self.active = np.ones(nb, dtype=bool)
        self._set_structures()

    def _set_structures(self):
        """Puts the structures described by x_vc into the beads and cells."""
        geop = self.geop
        q_all = np.zeros((self.nbeads, 3 * self.natoms))
        self.F = np.zeros((self.nbeads, 3, 3))
        self.R = np.zeros((self.nbeads, 3, 3))
        for b in range(self.nbeads):
            x = geop.x_vc[b].reshape(self.natoms + 3, 3)
            q, h, self.F[b] = frechet_to_cart(x, geop.ref_cells_vc[b], self.ecf)
            h_ut, q_ut, self.R[b] = to_upper_triangular(h, q)
            self.bead_cells[b].h = h_ut
            q_all[b] = q_ut.flatten()
        self.beads.q = q_all

    def generalized_forces(self):
        """Generalized forces of every bead, minus the enthalpy gradient."""
        geop = self.geop
        f_all = dstrip(self.forces.f).reshape(self.nbeads, self.natoms, 3)
        virs = dstrip(self.forces.virs)
        g = np.zeros((self.nbeads, self.ndof))
        for b in range(self.nbeads):
            R = self.R[b]
            # back from i-PI's upper-triangular frame to the physical one
            f = f_all[b] @ R.T
            vir = R @ symmetric_virial(virs[b]) @ R.T
            h = self.F[b] @ geop.ref_cells_vc[b]
            g[b] = frechet_forces(
                f,
                vir,
                h,
                geop.ref_cells_vc[b],
                self.pressure,
                self.ecf,
                hydrostatic=self.hydrostatic,
                logF=geop.x_vc[b, -9:].reshape(3, 3) / self.ecf,
            ).flatten()
        return g

    def enthalpies(self):
        """Enthalpy and volume of every bead."""
        volumes = np.array([abs(np.linalg.det(c.h)) for c in self.bead_cells])
        return dstrip(self.forces.pots) + self.pressure * volumes, volumes

    def check_convergence(self, g):
        """Freezes the beads whose largest generalized force is below the
        force tolerance, logs the state of every bead, and returns True once
        all of them are converged."""

        fmax = np.amax(np.linalg.norm(g.reshape(self.nbeads, -1, 3), axis=2), axis=1)
        enthalpies, volumes = self.enthalpies()

        newly = self.active & (fmax < self.tolerances["force"])
        for k in np.where(newly)[0]:
            info(" @GEOP: bead %d converged" % k, verbosity.debug)
        self.active[newly] = False

        info("@GEOP", verbosity.medium)
        for b in range(self.nbeads):
            info(
                "   bead %4d  H %18.10e  V %14.6e  max gen. force %e%s"
                % (
                    b,
                    enthalpies[b],
                    volumes[b],
                    fmax[b],
                    "" if self.active[b] else "  (converged)",
                ),
                verbosity.medium,
            )
        info(
            "   %d/%d beads converged, max gen. force %e  Tolerance %e"
            % (
                np.sum(~self.active),
                self.nbeads,
                np.amax(fmax),
                self.tolerances["force"],
            ),
            verbosity.medium,
        )

        if not self.active.any():
            self.converged = True
        return self.converged


class VCLBFGSOptimizer(VCOptimizer):
    """Variable-cell L-BFGS (mode="vc_lbfgs"), see VCOptimizer.

    The step is the one of ASE's LBFGS without line search: a two-loop
    recursion with a constant initial inverse Hessian 1/alpha, scaled down so
    that no atom or cell row moves by more than maxstep. With the same alpha,
    maxstep, memory and force tolerance, a single-bead run follows ASE's
    iterates step by step. Each bead keeps its own history, checkpointed with
    the previous coordinates and forces (qlist/glist, old_pos/old_force).
    """

    def bind(self, geop):
        super(VCLBFGSOptimizer, self).bind(geop)
        self.memory = geop.corrections
        mem = self.memory
        self.restart_arrays = [
            ("old_x", lambda nb, nd: (nb, nd)),
            ("old_f", lambda nb, nd: (nb, nd)),
            ("qlist", lambda nb, nd: (nb, mem, nd)),
            ("glist", lambda nb, nd: (nb, mem, nd)),
        ]
        self.alpha = geop.alpha_vc
        if self.alpha <= 0.0:
            # ASE's default
            self.alpha = unit_to_internal("hessian", "ev/ang^2", 70.0)
        self.restore_or_reset()
        # pairs are stored oldest first, and a stored pair is never zero
        self.npairs = np.count_nonzero(np.any(geop.qlist != 0.0, axis=2), axis=1)
        # the first step of a bead has no previous point to update from
        self.has_prev = np.any(geop.old_f != 0.0, axis=1)

    def reset(self):
        super(VCLBFGSOptimizer, self).reset()
        self.npairs = np.zeros(self.nbeads, dtype=int)
        self.has_prev = np.zeros(self.nbeads, dtype=bool)

    def step(self, step=None):
        """One L-BFGS step for every bead that has not converged yet."""

        self.qtime = -time.time()
        info("\nMD STEP %d" % step, verbosity.debug)
        geop = self.geop

        # this is where the batched force evaluation happens
        g = self.generalized_forces()
        if self.check_convergence(g):
            self.qtime += time.time()
            return

        for b in np.where(self.active)[0]:
            x = geop.x_vc[b]
            # update the history with the last step, as ASE's LBFGS.update()
            if self.has_prev[b]:
                s = x - geop.old_x[b]
                y = geop.old_f[b] - g[b]
                if self.npairs[b] == self.memory:
                    geop.qlist[b, :-1] = geop.qlist[b, 1:].copy()
                    geop.glist[b, :-1] = geop.glist[b, 1:].copy()
                    self.npairs[b] -= 1
                geop.qlist[b, self.npairs[b]] = s
                geop.glist[b, self.npairs[b]] = y
                self.npairs[b] += 1

            # two-loop recursion, as ASE's LBFGSMethod.compute_step()
            n = self.npairs[b]
            sl = geop.qlist[b, :n]
            yl = geop.glist[b, :n]
            rho = 1.0 / np.einsum("ij,ij->i", yl, sl)
            a = np.zeros(n)
            v = -g[b]
            for i in range(n - 1, -1, -1):
                a[i] = rho[i] * np.dot(sl[i], v)
                v = v - a[i] * yl[i]
            z = v / self.alpha
            for i in range(n):
                beta = rho[i] * np.dot(yl[i], z)
                z = z + sl[i] * (a[i] - beta)
            dr = -z

            # no row (atom or cell vector) moves by more than maxstep
            longest = np.amax(np.linalg.norm(dr.reshape(-1, 3), axis=1))
            if longest >= self.maxstep:
                dr *= self.maxstep / longest

            geop.old_x[b] = x
            geop.old_f[b] = g[b]
            self.has_prev[b] = True
            geop.x_vc[b] = x + dr

        self._set_structures()
        self.qtime += time.time()


class VCCGRPOptimizer(VCOptimizer):
    """Variable-cell conjugate gradient (mode="vc_cg_rp"), see VCOptimizer.

    CGRPOptimizer on the generalized coordinates: a Polak-Ribiere direction
    per bead, and the batched approximate line search min_approx_batch on the
    enthalpy of each bead, with an adaptive per-bead trial step seeded from
    ls_options["step"]. The trial step along the unit direction is capped by
    maxstep_vc rather than by biggest_step, which is far too large for a cell.

    The convergence test is that of vc_lbfgs, not that of cg_rp, so the two
    modes stop at the same point and their relaxed structures can be compared
    directly. The previous forces and directions are checkpointed
    (old_force/old_direction); the adapted trial steps are not, as in cg_rp,
    and restart from ls_options["step"].
    """

    ls_growth = CGRPOptimizer.ls_growth
    ls_floor = CGRPOptimizer.ls_floor

    def bind(self, geop):
        super(VCCGRPOptimizer, self).bind(geop)
        self.restart_arrays = [
            ("old_f", lambda nb, nd: (nb, nd)),
            ("d", lambda nb, nd: (nb, nd)),
        ]
        self.ls_options = geop.ls_options
        self.fcount = 0
        self.restore_or_reset()
        self.has_prev = np.any(geop.old_f != 0.0, axis=1)
        self.alam = np.full(self.nbeads, self.ls_options["step"], dtype=float)

    def reset(self):
        super(VCCGRPOptimizer, self).reset()
        self.has_prev = np.zeros(self.nbeads, dtype=bool)
        self.alam = np.full(self.nbeads, self.ls_options["step"], dtype=float)

    def fdf(self, x):
        """Enthalpy and its gradient of every bead at coordinates x, for the
        line search. The trial structures are put into the real beads and
        cells, so that the force calls stay batched over the whole ring."""
        self.fcount += 1
        self.geop.x_vc[:] = x
        self._set_structures()
        return self.enthalpies()[0], -self.generalized_forces()

    def step(self, step=None):
        """One Polak-Ribiere CG iteration, independently per bead."""

        self.qtime = -time.time()
        info("\nMD STEP %d" % step, verbosity.debug)
        geop = self.geop

        gradf1 = self.generalized_forces()
        if self.check_convergence(gradf1):
            self.qtime += time.time()
            return

        # Polak-Ribiere direction, steepest descent on a bead's first step
        dq1 = gradf1.copy()
        prev = self.has_prev
        if np.any(prev):
            gradf0 = geop.old_f[prev]
            num = np.einsum("bi,bi->b", gradf1[prev] - gradf0, gradf1[prev])
            den = np.einsum("bi,bi->b", gradf0, gradf0)
            beta = np.maximum(
                0.0, np.divide(num, den, out=np.zeros_like(num), where=den > 0)
            )
            dq1[prev] = gradf1[prev] + beta[:, None] * geop.d[prev]
            # fall back to steepest descent for any bead whose CG direction
            # points uphill, which no step length fixes
            uphill = np.einsum("bi,bi->b", dq1, gradf1) <= 0.0
            dq1[uphill] = gradf1[uphill]
        geop.d[:] = dq1
        geop.old_f[:] = gradf1
        self.has_prev[:] = True

        norms = np.linalg.norm(dq1, axis=1, keepdims=True)
        d0 = np.divide(dq1, norms, out=np.zeros_like(dq1), where=norms > 1e-30)
        # converged beads get a zero direction, which the line search accepts
        # on its first trial
        d0[~self.active] = 0.0

        x0 = geop.x_vc.copy()
        f0 = self.enthalpies()[0]
        x_new, f_new, g_new, alam_used, ntrial = min_approx_batch(
            self.fdf,
            x0,
            (f0, -gradf1),
            d0,
            self.maxstep,
            self.ls_options["tolerance"] * self.tolerances["energy"],
            self.ls_options["iter"],
            init_alam=self.alam,
        )
        info("   Number of force calls: %d" % self.fcount)
        info(
            "   line search trials per bead: mean %.2f, max %d"
            % (ntrial.mean(), ntrial.max()),
            verbosity.medium,
        )
        self.fcount = 0

        # adapt the per-bead trial step as CGRPOptimizer does
        accepted_first = (ntrial == 1) & (alam_used > 0.0)
        next_alam = np.where(alam_used > 0.0, alam_used, 0.1 * self.alam)
        next_alam[accepted_first] *= self.ls_growth
        self.alam = np.clip(next_alam, self.ls_floor, self.maxstep)

        # the line search may have reverted some beads to x0 after its last
        # evaluation; only then do the structures have to be set again, which
        # costs one more batched force call at the next step
        if not np.array_equal(x_new, geop.x_vc):
            geop.x_vc[:] = x_new
            self._set_structures()
        self.qtime += time.time()
