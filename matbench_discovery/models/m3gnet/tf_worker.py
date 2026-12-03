"""Serve the original TensorFlow M3GNet (MP-2021.2.8-EFS) to the shared runners.

TensorFlow has no Python 3.14 wheels, so matbench_discovery.calculators starts this
script in the model's YAML environment and sends one JSON structure per line on
stdin; each reply line holds energy (eV), forces (eV/Å) and stress (eV/Å^3, Voigt),
or the error the model raised on that structure.
"""

import json
import os
import sys

# replies go to a copy of fd 1; fd 1 itself (Python and C/C++ prints) goes to stderr
reply_channel = os.fdopen(os.dup(1), "w")
os.dup2(2, 1)

import tensorflow as tf  # noqa: E402
from ase import Atoms  # noqa: E402
from ase.units import GPa  # noqa: E402
from m3gnet.models import M3GNet, M3GNetCalculator, Potential  # noqa: E402

potential = Potential(M3GNet.load())
# stress_weight converts m3gnet's GPa to ASE's eV/Å^3
calc = M3GNetCalculator(potential=potential, stress_weight=GPa)
reply_channel.write(json.dumps({"ready": True}) + "\n")
reply_channel.flush()
for line in sys.stdin:
    atoms = Atoms(**json.loads(line))  # keys: numbers, positions, cell, pbc
    atoms.calc = calc
    try:  # a structure the model can't convert or evaluate
        # m3gnet's zero-triplet guard (utils/_math.py) fails under tf.function
        # tracing, so structures without bond triplets (dimers) run eagerly
        triplets = potential.graph_converter(atoms).triple_bond_indices
        tf.config.run_functions_eagerly(len(triplets) == 0)
        reply = {
            "energy": float(atoms.get_potential_energy()),
            "forces": atoms.get_forces().tolist(),
            "stress": atoms.get_stress().tolist(),
        }
    except Exception as exc:  # noqa: BLE001 - reported to the runner, which raises it
        reply = {"error": f"{type(exc).__name__}: {exc}"[:2000]}
    reply_channel.write(json.dumps(reply) + "\n")
    reply_channel.flush()
