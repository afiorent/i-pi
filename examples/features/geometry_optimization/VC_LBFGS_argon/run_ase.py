"""ASE socket client driving a Lennard-Jones potential for the argon example.

Only the species of the atoms object matter here: i-PI sends the positions and
the cell of each bead over the socket, and this just evaluates the potential.

Needs `ase`; see README.md.
"""

import os

from ase.calculators.lj import LennardJones
from ase.calculators.socketio import SocketClient
from ase.io import read

HERE = os.path.dirname(os.path.abspath(__file__))

# argon: sigma 3.405 A, epsilon 0.0104 eV (120 K). The energy goes smoothly to
# zero between ro and rc, so the forces stay continuous as the cell changes.
LJ = dict(sigma=3.405, epsilon=0.0104, rc=10.0, ro=8.0, smooth=True)

if __name__ == "__main__":
    atoms = read(os.path.join(HERE, "structures", "start_ring.xyz"), index=0)
    atoms.calc = LennardJones(**LJ)
    # must match <address> in input.xml; the stress is what drives the cell
    SocketClient(unixsocket="vc_ar").run(atoms, use_stress=True)
