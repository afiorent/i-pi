"""Deals with creating the ensembles class.

Copyright (C) 2013, Joshua More and Michele Ceriotti

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program. If not, see <http.//www.gnu.org/licenses/>.

Inputs created by Michele Ceriotti and Benjamin Helfrecht, 2015

Classes:
   InputGeop: Deals with creating the Geop object from a file, and
      writing the checkpoints.
"""

import numpy as np
from ipi.engine.motion import *
from ipi.utils.inputvalue import *
from ipi.inputs.thermostats import *
from ipi.inputs.initializer import *
from ipi.utils.units import *

__all__ = ["InputGeop"]


class InputGeop(InputDictionary):
    """Geometry optimization options.

    Contains options related with geometry optimization, such as method,
    thresholds, linear search strategy, etc.

    """

    attribs = {
        "mode": (
            InputAttribute,
            {
                "dtype": str,
                "default": "lbfgs",
                "help": """The geometry optimization algorithm to be used.
                    'vc_lbfgs' relaxes the atoms and the cell together under the external
                    'pressure', with each bead relaxing its own cell independently (no
                    ring-polymer springs). It follows ASE's LBFGS on a FrechetCellFilter,
                    and stops when the largest generalized force is below the force
                    tolerance (the energy and position tolerances are not used).
                    'vc_cg_rp' does the same with the per-bead conjugate gradient of
                    'cg_rp', its trial step capped by maxstep_vc.""",
                "options": [
                    "sd",
                    "cg",
                    "cg_rp",
                    "bfgs",
                    "bfgstrm",
                    "lbfgs",
                    "damped_bfgs",
                    "vc_lbfgs",
                    "vc_cg_rp",
                ],
            },
        )
    }

    # options of the method (mostly tolerances)
    fields = {
        "ls_options": (
            InputDictionary,
            {
                "dtype": [float, int, float, float],
                "help": """"Options for line search methods. Includes:
                              tolerance: stopping tolerance for the search (as a fraction of the overall energy tolerance),
                              iter: the maximum number of iterations,
                              step: initial step for bracketing,
                              adaptive: whether to update initial step.
                              """,
                "options": ["tolerance", "iter", "step", "adaptive"],
                "default": [1e-4, 100, 1e-3, 1.0],
                "dimension": ["energy", "undefined", "length", "undefined"],
            },
        ),
        "exit_on_convergence": (
            InputValue,
            {
                "dtype": bool,
                "default": True,
                "help": "Terminates the simulation when the convergence criteria are met.",
            },
        ),
        "tolerances": (
            InputDictionary,
            {
                "dtype": float,
                "options": ["energy", "force", "position"],
                "default": [1e-7, 1e-4, 1e-3],
                "help": "Convergence criteria for optimization. Default values are extremely conservative. Set them to appropriate values for production runs.",
                "dimension": ["energy", "force", "length"],
            },
        ),
        "biggest_step": (
            InputValue,
            {
                "dtype": float,
                "default": 100.0,
                "help": "The maximum step size for (L)-BFGS line minimizations.",
            },
        ),
        "scale_lbfgs": (
            InputValue,
            {
                "dtype": int,
                "default": 2,
                "help": """Scale choice for the initial hessian.
                                            0 identity.
                                            1 Use first member of position/gradient list.
                                            2 Use last  member of position/gradient list.""",
            },
        ),
        "corrections_lbfgs": (
            InputValue,
            {
                "dtype": int,
                "default": 6,
                "help": "The number of past vectors to store for L-BFGS.",
            },
        ),
        "pressure": (
            InputValue,
            {
                "dtype": float,
                "default": 0.0,
                "help": "The external hydrostatic pressure for variable-cell optimization (vc_lbfgs, vc_cg_rp). Each bead minimizes U + pressure * V.",
                "dimension": "pressure",
            },
        ),
        "exp_cell_factor": (
            InputValue,
            {
                "dtype": float,
                "default": 0.0,
                "help": """Scale of the cell coordinates in vc_lbfgs and vc_cg_rp, which are exp_cell_factor * log(F) for the
                    deformation gradient F. A larger value makes the cell stiffer relative to the atoms. The
                    default (0) means the number of atoms times one angstrom, which is ASE's default for
                    FrechetCellFilter in ASE's units.""",
                "dimension": "length",
            },
        ),
        "hydrostatic_strain": (
            InputValue,
            {
                "dtype": bool,
                "default": False,
                "help": "In vc_lbfgs and vc_cg_rp, keep only the isotropic part of the cell force, so the cell is only scaled and keeps its shape.",
            },
        ),
        "maxstep_vc": (
            InputValue,
            {
                "dtype": float,
                "default": 0.0,
                "help": "Largest displacement of any atom or cell row in one vc_lbfgs step, and largest trial step (norm over all coordinates of a bead) of the vc_cg_rp line search. The default (0) means 0.2 angstrom, as in ASE.",
                "dimension": "length",
            },
        ),
        "alpha_vc": (
            InputValue,
            {
                "dtype": float,
                "default": 0.0,
                "help": "Curvature of the initial Hessian of vc_lbfgs, whose inverse is 1/alpha_vc. The default (0) means 70 eV/A^2, as in ASE.",
                "dimension": "hessian",
            },
        ),
        # re-start parameters, estimate hessian, etc.
        "x_vc": (
            InputArray,
            {
                "dtype": float,
                "default": input_default(factory=np.zeros, args=(0,)),
                "help": "The generalized coordinates (atoms and cell) of each bead in vc_lbfgs and vc_cg_rp.",
                "dimension": "length",
            },
        ),
        "ref_cells_vc": (
            InputArray,
            {
                "dtype": float,
                "default": input_default(factory=np.zeros, args=(0,)),
                "help": "The reference cell of each bead in vc_lbfgs and vc_cg_rp, from which the cell deformation is measured.",
                "dimension": "length",
            },
        ),
        "old_pos": (
            InputArray,
            {
                "dtype": float,
                "default": input_default(factory=np.zeros, args=(0,)),
                "help": "The previous positions in an optimization step.",
                "dimension": "length",
            },
        ),
        "old_pot": (
            InputArray,
            {
                "dtype": float,
                "default": input_default(factory=np.zeros, args=(0,)),
                "help": "The previous potential energy in an optimization step.",
                "dimension": "energy",
            },
        ),
        "old_force": (
            InputArray,
            {
                "dtype": float,
                "default": input_default(factory=np.zeros, args=(0,)),
                "help": "The previous force in an optimization step.",
                "dimension": "force",
            },
        ),
        "old_direction": (
            InputArray,
            {
                "dtype": float,
                "default": input_default(factory=np.zeros, args=(0,)),
                "help": "The previous direction in a CG or SD optimization.",
            },
        ),
        "invhessian_bfgs": (
            InputArray,
            {
                "dtype": float,
                "default": input_default(factory=np.eye, args=(0,)),
                "help": "Approximate inverse Hessian for BFGS, if known.",
            },
        ),
        "hessian_trm": (
            InputArray,
            {
                "dtype": float,
                "default": input_default(factory=np.eye, args=(0,)),
                "help": "Approximate Hessian for trm, if known.",
            },
        ),
        "tr_trm": (
            InputArray,
            {
                "dtype": float,
                "default": input_default(factory=np.zeros, args=(0,)),
                "help": "The trust radius in trm.",
                "dimension": "length",
            },
        ),
        "qlist_lbfgs": (
            InputArray,
            {
                "dtype": float,
                "default": input_default(factory=np.zeros, args=(0,)),
                "help": "List of previous position differences for L-BFGS, if known.",
            },
        ),
        "glist_lbfgs": (
            InputArray,
            {
                "dtype": float,
                "default": input_default(factory=np.zeros, args=(0,)),
                "help": "List of previous gradient differences for L-BFGS, if known.",
            },
        ),
    }

    dynamic = {}

    default_help = (
        "A Geometry Optimization class implementing most of the standard methods"
    )
    default_label = "GEOP"

    def store(self, geop):
        if geop == {}:
            return

        self.mode.store(geop.mode)
        self.tolerances.store(geop.tolerances)
        self.exit_on_convergence.store(geop.conv_exit)

        if geop.mode == "bfgs":
            self.old_direction.store(geop.d)
            self.invhessian_bfgs.store(geop.invhessian)
            self.biggest_step.store(geop.big_step)
        elif geop.mode == "bfgstrm":
            self.hessian_trm.store(geop.hessian)
            self.tr_trm.store(geop.tr)
            self.biggest_step.store(geop.big_step)
        elif geop.mode == "lbfgs":
            self.old_direction.store(geop.d)
            self.qlist_lbfgs.store(geop.qlist)
            self.glist_lbfgs.store(geop.glist)
            self.corrections_lbfgs.store(geop.corrections)
            self.scale_lbfgs.store(geop.scale)
            self.biggest_step.store(geop.big_step)
        elif geop.mode == "sd":
            self.ls_options.store(geop.ls_options)
        elif geop.mode == "cg":
            self.old_direction.store(geop.d)
            self.ls_options.store(geop.ls_options)
            self.old_force.store(geop.old_f)
        elif geop.mode == "cg_rp":
            self.old_direction.store(geop.d)
            self.ls_options.store(geop.ls_options)
            self.old_force.store(geop.old_f)
        elif geop.mode == "vc_lbfgs":
            self.pressure.store(geop.pressure)
            self.exp_cell_factor.store(geop.exp_cell_factor)
            self.hydrostatic_strain.store(geop.hydrostatic_strain)
            self.maxstep_vc.store(geop.maxstep_vc)
            self.alpha_vc.store(geop.alpha_vc)
            self.corrections_lbfgs.store(geop.corrections)
            self.x_vc.store(geop.x_vc)
            self.ref_cells_vc.store(geop.ref_cells_vc)
            self.old_pos.store(geop.old_x)
            self.old_force.store(geop.old_f)
            self.qlist_lbfgs.store(geop.qlist)
            self.glist_lbfgs.store(geop.glist)
        elif geop.mode == "vc_cg_rp":
            self.pressure.store(geop.pressure)
            self.exp_cell_factor.store(geop.exp_cell_factor)
            self.hydrostatic_strain.store(geop.hydrostatic_strain)
            self.maxstep_vc.store(geop.maxstep_vc)
            self.ls_options.store(geop.ls_options)
            self.x_vc.store(geop.x_vc)
            self.ref_cells_vc.store(geop.ref_cells_vc)
            self.old_force.store(geop.old_f)
            self.old_direction.store(geop.d)
        if geop.mode == "damped_bfgs":
            self.old_direction.store(geop.d)
            self.invhessian_bfgs.store(geop.invhessian)
            self.biggest_step.store(geop.big_step)

    def fetch(self):
        rv = super(InputGeop, self).fetch()
        rv["mode"] = self.mode.fetch()
        return rv
