"""Serve the original TensorFlow M3GNet (MP-2021.2.8-EFS) to the shared runners.

TensorFlow has no Python 3.14 wheels, so matbench_discovery.calculators starts this
script in the model's YAML environment and sends one JSON structure per line on
stdin. The ready line reports the worker's backend and package versions (run
provenance); each reply line holds energy (eV), forces (eV/Å) and stress (eV/Å^3,
Voigt), or the error the model raised on that structure, plus the worker's peak RSS.
"""

import importlib.metadata
import json
import os
import resource
import sys

# replies go to a copy of fd 1; fd 1 itself (Python and C/C++ prints) goes to stderr
reply_channel = os.fdopen(os.dup(1), "w")
os.dup2(2, 1)

import tensorflow as tf  # noqa: E402
from ase import Atoms  # noqa: E402
from m3gnet.models import M3GNet, M3GNetCalculator, Potential  # noqa: E402

potential = Potential(M3GNet.load())
# stress_weight converts m3gnet's GPa to ASE's eV/Å^3
calc = M3GNetCalculator(potential=potential, stress_weight=1 / 160.21766208)
packages = ("ase", "keras", "m3gnet", "numpy", "pymatgen", "scipy", "tensorflow")
versions = {"python": sys.version.split()[0]}
versions |= {name: importlib.metadata.version(name) for name in packages}
ready = {"ready": True, "backend": "tensorflow", "versions": versions}
reply_channel.write(json.dumps(ready) + "\n")
reply_channel.flush()
# ru_maxrss unit is bytes on macOS but KiB on Linux
rss_factor = 1 if sys.platform == "darwin" else 1024
for line in sys.stdin:
    atoms = Atoms(**json.loads(line))  # keys: numbers, positions, cell, pbc
    atoms.calc = calc
    # m3gnet's zero-triplet guard (utils/_math.py) only works eagerly: tf.function
    # tracing runs both branches and tf.repeat fails on the empty triplet tensor, so
    # structures without triplets (dimers, atoms flying apart) skip graph mode
    graph = potential.graph_converter(atoms)
    tf.config.run_functions_eagerly(len(graph.triple_bond_indices) == 0)
    reply: dict[str, object]
    try:  # a structure the model can't evaluate
        reply = {
            "energy": float(atoms.get_potential_energy()),
            "forces": atoms.get_forces().tolist(),
            "stress": atoms.get_stress().tolist(),
        }
    except Exception as exc:  # noqa: BLE001 - reported to the runner, which raises it
        reply = {"error": f"{type(exc).__name__}: {exc}"[:2000]}
    max_rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    reply["max_rss_bytes"] = max_rss * rss_factor
    reply_channel.write(json.dumps(reply) + "\n")
    reply_channel.flush()
