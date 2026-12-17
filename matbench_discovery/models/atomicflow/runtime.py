"""Load the public AtomicFlow release and its vendored Prophet implementation."""

import sys
import tarfile
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING

from filelock import FileLock

from matbench_discovery import DEFAULT_CACHE_DIR, file_digest
from matbench_discovery.calculators import download_checkpoint
from matbench_discovery.enums import Model
from matbench_discovery.remote.download import download_file

if TYPE_CHECKING:
    from prophet_flow.models.v51_energy_trunk_asvd import (
        V51AutonomousEnergyFirstCascade,
    )

REVISION = "b933cf55faea806a4fe592e3de23026d4dbe99e6"
SOURCE_SHA256 = "98d3a811992cef95f21372a776f0b5a6935704e166e76abc1fb8c91de9368980"


def setup_atomicflow() -> Path:
    """Cache a verified source archive, including third_party omitted from the wheel."""
    cache = Path(DEFAULT_CACHE_DIR) / "atomicflow"
    cache.mkdir(parents=True, exist_ok=True)
    root = cache / f"AtomicFlow-{REVISION}"
    with FileLock(f"{root}.lock"):
        if not root.exists():
            with TemporaryDirectory(dir=cache) as tmp:
                archive = Path(tmp) / "release.tar.gz"
                url = f"https://codeload.github.com/SuthPhy2Ai/AtomicFlow/tar.gz/{REVISION}"
                download_file(str(archive), url)
                if file_digest(str(archive)) != SOURCE_SHA256:
                    raise ValueError("AtomicFlow source SHA-256 mismatch")
                with tarfile.open(archive) as tar:
                    tar.extractall(tmp, filter="data")
                (Path(tmp) / root.name).rename(root)
    for path in (root, root / "third_party" / "prophet"):
        if str(path) not in sys.path:
            sys.path.insert(0, str(path))
    return root


def get_checkpoint(path: str | Path | None = None) -> Path:
    """Accept only the weights corresponding to the reported WBM run."""
    model = Model["atomicflow"]
    checkpoint = Path(path or download_checkpoint(model, ext=".pt"))
    config = model.metadata["hyperparams"]["upstream_config"]
    if file_digest(str(checkpoint)) != config["checkpoint_sha256"]:
        raise ValueError(f"AtomicFlow checkpoint SHA-256 mismatch: {checkpoint}")
    return checkpoint


def load_cascade(device: str, checkpoint: Path) -> V51AutonomousEnergyFirstCascade:
    """Load a verified bundle inside the caller's zero-teacher guard."""
    import torch
    from prophet_flow.models.v51_energy_trunk_asvd import (
        load_autonomous_cascade_any_version,
    )

    bundle = torch.load(checkpoint, map_location="cpu", weights_only=True)
    cascade = load_autonomous_cascade_any_version(bundle, device=device)
    cascade.eval()
    cascade.requires_grad_(requires_grad=False)
    return cascade
