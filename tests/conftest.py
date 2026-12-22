"""Shared pytest fixtures for the test suite."""

from collections.abc import Iterator
from pathlib import Path

import pytest
import requests
from pymatgen.core import Lattice, Structure
from requests.adapters import HTTPAdapter, Retry

import matbench_discovery
from matbench_discovery.remote import download
from matbench_discovery.runners import ISOLATED_ENV_VAR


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
    """CsCl-type FeO cell with two sites."""
    coords = ((0, 0, 0), (0.5, 0.5, 0.5))
    return Structure(lattice=Lattice.cubic(4.2), species=("Fe", "O"), coords=coords)
