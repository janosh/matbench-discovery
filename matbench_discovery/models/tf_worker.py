"""Serve a TensorFlow model to the shared runners on `cpu` or `cuda`: `tf_worker.py
<device> m3gnet` for the original M3GNet (MP-2021.2.8-EFS), `tf_worker.py <device> grace
<name>` for a GRACE foundation model.

The pinned TensorFlow, Keras 2 and ase versions clash with the runner env (GRACE's TF
also has no Python 3.14 wheels), so calculators.py starts this script in the model's
YAML environment and sends one JSON structure per line on
stdin; each reply line holds energy (eV), forces (eV/Å) and stress (eV/Å^3, Voigt),
or the error the model raised on that structure. The ready line carries the worker's
package versions and, on cuda, its GPU's name as gpu; every line carries its raw
ru_maxrss as max_rss (not on Windows) and, on cuda, its peak VRAM in bytes as
max_gpu_mem.
"""

import ctypes
import glob
import importlib.metadata
import importlib.util
import json
import os
import sys
from collections.abc import Callable

# replies go to a copy of fd 1; fd 1 itself (Python and C/C++ prints) goes to stderr
reply_channel = os.fdopen(os.dup(1), "w")
os.dup2(2, 1)

from ase import Atoms  # noqa: E402


def preload_cuda_libraries() -> None:
    """Load pip's CUDA libraries, so TensorFlow finds them by name: its own lookup is
    relative to its install directory, which misses them in uv's cached environments.
    """
    spec = importlib.util.find_spec("nvidia")
    pending = [
        lib_path
        for package_dir in (spec.submodule_search_locations or () if spec else ())
        for lib_path in glob.glob(f"{package_dir}/*/lib/*.so.*")
    ]
    n_pending = len(pending) + 1
    while len(pending) < n_pending:  # retry those whose dependencies came later
        n_pending, failed = len(pending), []
        for lib_path in pending:
            try:
                ctypes.CDLL(lib_path, mode=ctypes.RTLD_GLOBAL)
            except OSError:
                failed.append(lib_path)
        pending = failed


def send(reply: dict[str, object]) -> None:
    """Write one reply line with the worker's peak RSS (raw ru_maxrss) and VRAM."""
    try:
        import resource

        reply["max_rss"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    except ImportError:  # Windows
        pass
    if device == "cuda":
        memory_info = tf.config.experimental.get_memory_info("GPU:0")
        reply["max_gpu_mem"] = memory_info["peak"]
    reply_channel.write(json.dumps(reply) + "\n")
    reply_channel.flush()


usage = "usage: tf_worker.py cpu|cuda m3gnet | tf_worker.py cpu|cuda grace <name>"
device, *args = sys.argv[1:] or [""]
if device == "cpu":
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
elif device == "cuda":
    os.environ["TF_FORCE_GPU_ALLOW_GROWTH"] = "true"  # else TF reserves the whole GPU
    preload_cuda_libraries()
else:
    raise SystemExit(f"{usage}, got {sys.argv[1:]}")
# both models need Keras 2 (tf-keras), not TF's Keras 3
os.environ["TF_USE_LEGACY_KERAS"] = "1"
import tensorflow as tf  # noqa: E402

ready: dict[str, object] = {}
if device == "cuda":
    if not (gpus := tf.config.list_physical_devices("GPU")):  # TF would run on CPU
        raise SystemExit("TensorFlow sees no GPU")
    tf.config.set_visible_devices(gpus[0], "GPU")  # the one it labels and measures
    # TF's default rounds float32 matmul inputs to 11 significant bits on Ampere+ GPUs,
    # which made M3GNet's forces on an A100 differ from the CPU's by up to 0.015 eV/A
    tf.config.experimental.enable_tensor_float_32_execution(enabled=False)
    ready["gpu"] = tf.config.experimental.get_device_details(gpus[0])["device_name"]

before_run: Callable[[Atoms], None] | None = None
if args == ["m3gnet"]:
    from ase.units import GPa
    from m3gnet.models import M3GNet, M3GNetCalculator, Potential

    potential = Potential(M3GNet.load())
    build_graph = potential.graph_converter
    # stress_weight converts m3gnet's GPa to ASE's eV/Å^3
    calc = M3GNetCalculator(potential=potential, stress_weight=GPa)

    def before_run(atoms: Atoms) -> None:
        """Run structures without bond triplets (dimers) eagerly: m3gnet's zero-triplet
        guard (utils/_math.py) fails under tf.function tracing.
        """
        graph = build_graph(atoms)
        tf.config.run_functions_eagerly(len(graph.triple_bond_indices) == 0)
        # reused by M3GNetCalculator, whose rebuild would add to the timed cost
        potential.graph_converter = lambda _atoms: graph

elif len(args) == 2 and args[0] == "grace":
    from tensorpotential.calculator import grace_fm

    calc = grace_fm(args[1])
else:
    raise SystemExit(f"{usage}, got {sys.argv[1:]}")

versions = {"python": sys.version.split()[0]}
for dist in importlib.metadata.distributions():  # first wins, like importlib's lookup
    if dist.name:  # None for broken installs
        versions.setdefault(dist.name, dist.version)
send(ready | {"versions": versions})
for line in sys.stdin:
    atoms = Atoms(**json.loads(line))  # keys: numbers, positions, cell, pbc
    atoms.calc = calc
    try:  # a structure the model can't convert or evaluate
        if before_run:
            before_run(atoms)
        reply: dict[str, object] = {
            "energy": float(atoms.get_potential_energy()),
            "forces": atoms.get_forces().tolist(),
            "stress": atoms.get_stress().tolist(),
        }
    except Exception as exc:  # noqa: BLE001 - reported to the runner, which raises it
        reply = {"error": f"{type(exc).__name__}: {exc}"[:2000]}
    send(reply)
