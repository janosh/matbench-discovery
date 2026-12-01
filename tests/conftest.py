"""Shared pytest fixtures for the test suite."""

from collections.abc import Iterator
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import requests
from pymatgen.core import Lattice, Structure
from requests.adapters import HTTPAdapter, Retry

import matbench_discovery
from matbench_discovery import cli
from matbench_discovery.metrics.diatomics import DiatomicCurves
from matbench_discovery.remote import download
from matbench_discovery.runners import ISOLATED_ENV_VAR

# scripts and helpers read cli.cli_args, which strictly parses sys.argv on first use;
# give them the shared defaults instead of pytest's own flags
cli.parse_cli_args([])


@pytest.fixture(autouse=True)
def no_download_retry_delay(monkeypatch: pytest.MonkeyPatch) -> None:
    """Keep download_file's transient-error retries instant in tests."""
    monkeypatch.setattr(download, "HTTP_RETRY_DELAYS", (0,) * 4)


@pytest.fixture(autouse=True)
def runners_run_in_process(monkeypatch: pytest.MonkeyPatch) -> None:
    """Mark tests as an isolated runner process so runners don't relaunch via uv."""
    monkeypatch.setenv(ISOLATED_ENV_VAR, "1")


@pytest.fixture
def artifact_cache(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Resolve model artifacts (artifact_path/artifact_name) under tmp_path, so tests
    write ``tmp_path/models/<family>/<key>/...`` instead of the real cache dir.
    """
    monkeypatch.setattr(matbench_discovery, "DEFAULT_CACHE_DIR", str(tmp_path))
    return tmp_path


@pytest.fixture(scope="session")
def url_session() -> Iterator[requests.Session]:
    """Reuse HTTP connections and retry transient errors for live artifact checks."""
    with requests.Session() as session:
        session.headers["User-Agent"] = "unit test"
        session.mount(
            "https://",
            HTTPAdapter(
                pool_connections=16,
                pool_maxsize=16,
                max_retries=Retry(
                    total=3,
                    backoff_factor=1,
                    status_forcelist=(429, 500, 502, 503, 504),
                    raise_on_status=False,
                ),
            ),
        )
        yield session


@pytest.fixture
def dummy_struct() -> Structure:
    coords = ((0, 0, 0), (0.5, 0.5, 0.5))
    return Structure(lattice=Lattice.cubic(4.2), species=("Fe", "O"), coords=coords)


@pytest.fixture
def cubic_struct() -> Structure:
    lattice = Lattice.cubic(4.2)
    return Structure(lattice, ["Si", "Si"], [[0, 0, 0], [0.5, 0.5, 0.5]])


@pytest.fixture
def tetragonal_struct() -> Structure:
    lattice = Lattice.tetragonal(a=4, c=6)
    coords = [[0, 0, 0], [0.5, 0.5, 0], [0, 0.5, 0.5]]
    return Structure(lattice, ["Ti", "O", "O"], coords)


@pytest.fixture
def monoclinic_struct() -> Structure:
    lattice = Lattice.monoclinic(a=5, b=4, c=6, beta=100)
    x1 = [0, 0, 0]
    x2 = [0.25, 0.25, 0.25]
    x3 = [0.75, 0.75, 0.25]
    x4 = [0.25, 0.75, 0.75]
    x5 = [0.75, 0.25, 0.75]
    return Structure(lattice, ["P", "O", "O", "O", "O"], [x1, x2, x3, x4, x5])


@pytest.fixture
def df_float() -> pd.DataFrame:
    rng = np.random.default_rng(seed=0)
    return pd.DataFrame(rng.normal(size=(10, 5)), columns=list("ABCDE"))


@pytest.fixture
def df_mixed() -> pd.DataFrame:
    rng = np.random.default_rng(seed=0)

    floats = rng.random(size=10)
    bools = rng.choice([True, False], size=10)
    strings = rng.choice([*"abcdef"], size=10)
    return pd.DataFrame(dict(floats=floats, bools=bools, strings=strings))


@pytest.fixture
def pred_ref_diatomic_curves() -> tuple[DiatomicCurves, DiatomicCurves]:
    """Reference and predicted diatomic curves for H and He."""
    distances = np.logspace(1, -1, 40)
    # Reference: Simple Morse potential
    e_h_ref = 5 * (1 - np.exp(-2 * (distances - 1.5))) ** 2 - 5
    e_he_ref = 4 * (1 - np.exp(-2 * (distances - 1.5))) ** 2 - 4
    # Prediction: Slightly perturbed Morse potential
    e_h_pred = 5.2 * (1 - np.exp(-2.1 * (distances - 1.48))) ** 2 - 5.1
    e_he_pred = 4.2 * (1 - np.exp(-2.1 * (distances - 1.48))) ** 2 - 4.1

    np_rng = np.random.default_rng(seed=0)

    # forces have shape (2, 3), 2 atoms with 3 force components
    f_h_ref = 0.5 * np_rng.normal(size=(len(distances), 2, 3))
    f_h_pred = 0.55 * np_rng.normal(size=(len(distances), 2, 3))
    f_he_ref = 0.1 * np_rng.normal(size=(len(distances), 2, 3))
    f_he_pred = 0.15 * np_rng.normal(size=(len(distances), 2, 3))

    ref_curves = {
        "distances": distances,
        "homo-nuclear": {
            "H": {"energies": e_h_ref, "forces": f_h_ref},
            "He": {"energies": e_he_ref, "forces": f_he_ref},
        },
    }
    pred_curves = {
        "distances": distances,
        "homo-nuclear": {
            "H": {"energies": e_h_pred, "forces": f_h_pred},
            "He": {"energies": e_he_pred, "forces": f_he_pred},
        },
    }
    return DiatomicCurves.from_dict(ref_curves), DiatomicCurves.from_dict(pred_curves)
