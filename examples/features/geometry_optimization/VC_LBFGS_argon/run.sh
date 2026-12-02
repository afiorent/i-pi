#!/bin/bash
# Variable-cell relaxation of four argon crystals at 1 GPa, each bead in its
# own cell. The LJ forces come from ASE through a socket client, so only i-PI
# and ASE are needed.

source ../../../../env.sh

nworker=${NWORKER:-4}
IPI_ADDRESS=vc_ar

rm -f /tmp/ipi_${IPI_ADDRESS}

i-pi input.xml &> log.ipi &

sleep 5

# one client per bead evaluates the whole ring in parallel
for w in $(seq 1 $nworker); do
    python run_ase.py &> log.driver.$w &
done

wait

echo "Final enthalpy and cell of each bead:"
python compare_ase.py --ipi-only
