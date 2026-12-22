"""Guards for the energy/kappa parity plot assets on model detail pages.

Model pages fetch their energy/kappa parity plot data (too large for git) from the
v1.0.0 GitHub release. Maintainers ingesting a model (`uv run --with-editable .
scripts/ingest_model.py <model> --archive`) generate the assets, upload them to the
release, and commit their metadata to the parity manifests. These tests fail fast
when either step was skipped (404s model pages in production).

model-pr-guard.yml runs this file as a required PR check (authed, so the release
test never rate-limit-skips there).
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import subprocess
import sys
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from pathlib import Path
from types import SimpleNamespace
from typing import Any
from zipfile import ZipFile

import numpy as np
import pandas as pd
import pytest
import requests
import yaml

from matbench_discovery import ROOT, file_digest, json_ready
from matbench_discovery.enums import Model
from matbench_discovery.model_yaml import kappa_sidecar_section
from matbench_discovery.phonons.pipeline import write_json_records
from tests.utils import import_repo_script, make_harmonic_record

asset_helpers = import_repo_script("asset_helpers", "site/scripts/asset_helpers.py")
energy_assets = import_repo_script(
    "generate_energy_parity_assets",
    "site/scripts/generate-energy-parity-assets.py",
)
kappa_assets = import_repo_script(
    "generate_kappa_parity_assets", "site/scripts/generate-kappa-parity-assets.py"
)

# parity assets come from ingestion, which needs maintainer Figshare and release access
INGEST_HINT = (
    "a maintainer runs `scripts/ingest_model.py <model> --archive` (submissions keep "
    "`lifecycle: pending` until then; contributors validate with `--check`)"
)


def parity_manifest(kind: str) -> dict[str, Any]:
    """Load the committed energy or kappa parity asset manifest."""
    with open(
        f"{ROOT}/site/src/lib/parity/{kind}-parity-manifest.json", encoding="utf-8"
    ) as file:
        return json.load(file)


def model_has_parity_preds(model: Model, kind: str) -> bool:
    """Whether a model has the prediction file backing its `kind` parity plot."""
    section = model.metrics.get("discovery" if kind == "energy" else "phonons") or {}
    if kind == "kappa":
        section = section.get("kappa_103") or {}
    return bool(section.get("pred_file"))


@pytest.fixture(scope="module")
def published_release_assets(
    url_session: requests.Session,
) -> dict[str, dict[str, Any]]:
    """Asset metadata in the GitHub release serving parity data."""
    url = "https://api.github.com/repos/janosh/matbench-discovery/releases/tags/v1.0.0"
    token = os.getenv("GH_TOKEN") or os.getenv("GITHUB_TOKEN")
    headers = {"Authorization": f"Bearer {token}"} if token else {}
    try:
        response = url_session.get(url, headers=headers, timeout=30)
    except requests.RequestException as exc:  # offline local dev -> skip
        pytest.skip(f"GitHub API unreachable: {exc}")
    # rate-limited (unauthenticated runs share a per-IP quota) -> no evidence either
    # way, skip. Any other HTTP error fails: a 404 means the release itself is gone,
    # exactly the drift this test exists to catch.
    if response.status_code in {403, 429}:
        pytest.skip(f"GitHub API rate-limited: {response.status_code} for {url}")
    assert response.ok, f"GitHub API error {response.status_code} for {url}"
    return {asset["name"]: asset for asset in response.json()["assets"]}


@pytest.mark.parametrize("kind", ["energy", "kappa"])
def test_parity_manifest_matches_active_models(kind: str) -> None:
    """The manifest roster exactly matches active models with predictions."""
    # missing entry: ingest skipped; stale entry: generators not rerun to prune it
    expected = {mdl.key for mdl in Model.active() if model_has_parity_preds(mdl, kind)}
    manifest = parity_manifest(kind)
    assert manifest["schema_version"] == asset_helpers.PARITY_MANIFEST_SCHEMA_VERSION
    in_manifest = set(manifest["model_assets"])
    assert in_manifest == expected, (
        f"missing models: {sorted(expected - in_manifest)}; "
        f"stale models: {sorted(in_manifest - expected)}. To fix, {INGEST_HINT}"
    )
    prefix = manifest["asset_prefix"]
    assert asset_helpers.is_content_addressed_name(
        f"{prefix}-base", manifest["base"]["asset"]
    )
    for bundle_idx, asset in enumerate(manifest.get("structure_bundles", ())):
        assert asset_helpers.is_content_addressed_name(
            f"{prefix}-structures-{bundle_idx:03d}", asset["asset"]
        )
    # modes exist exactly for models whose kappa run stored the harmonic sidecar.
    # Equality, not subset: a model declaring phonon_file without a rerun would
    # otherwise ship with the mode explorer silently missing
    with_modes = {
        model_key
        for model_key, kinds in manifest["model_assets"].items()
        if "modes" in kinds
    }
    expected_modes = {
        mdl.key
        for mdl in Model.active()
        if kind == "kappa" and kappa_sidecar_section(mdl.metrics).get("phonon_file")
    }
    assert with_modes == expected_modes, (
        f"missing mode assets: {sorted(expected_modes - with_modes)}; "
        f"stale: {sorted(with_modes - expected_modes)}. To fix, {INGEST_HINT}"
    )
    for model_key, kinds in manifest["model_assets"].items():
        assert "parity" in kinds, f"{model_key} has no parity asset"
        if "modes" in kinds:
            sidecar = kappa_sidecar_section(Model.from_ref(model_key).metrics)[
                "phonon_file"
            ]
            assert kinds["modes"]["source_md5"] == sidecar["md5"], (
                f"Stale phonon modes for {model_key}. To fix, {INGEST_HINT}"
            )
        for asset_kind, asset in kinds.items():
            stem = asset_helpers.model_asset_stem(prefix, asset_kind, model_key)
            assert asset_helpers.is_content_addressed_name(stem, asset["asset"])


@pytest.mark.parametrize("kind", ["energy", "kappa", "symmetry"])
@pytest.mark.network
def test_release_has_all_parity_manifest_assets(
    kind: str,
    published_release_assets: dict[str, dict[str, Any]],
    url_session: requests.Session,
) -> None:
    """Release assets match manifest hashes and embed canonical model keys."""
    manifest = parity_manifest(kind)
    entries = [
        manifest["base"],
        *(
            asset
            for kinds in manifest["model_assets"].values()
            for asset in kinds.values()
        ),
    ]
    entries.extend(manifest.get("structure_bundles", ()))
    # a truncated assets listing fails here (never false-passes)
    missing = {entry["asset"] for entry in entries} - published_release_assets.keys()
    assert not missing, (
        f"{kind} parity manifest references unpublished release assets: "
        f"{sorted(missing)}. To publish verified local assets, a maintainer runs "
        "`uv run --no-project scripts/ingest_model.py --publish-parity`"
    )
    for entry in entries:
        released = published_release_assets[entry["asset"]]
        expected_digest = f"sha256:{entry['sha256']}"
        assert released.get("digest") == expected_digest, (
            f"{entry['asset']}: release digest {released.get('digest')!r} != "
            f"manifest digest {expected_digest!r}"
        )

    def verify_model_asset(item: tuple[str, dict[str, Any]]) -> None:
        """Validate one model asset's bytes and identity."""
        model_key, entry = item
        released = published_release_assets[entry["asset"]]
        assert os.path.basename(entry["asset"]) == entry["asset"]
        cached = f"{ROOT}/site/static/{kind}-parity/assets/{entry['asset']}"
        # Fresh release metadata above proves the asset still exists with this digest.
        # Cached bytes undergo the same hash and embedded-model checks as downloads.
        if os.path.isfile(cached):
            with open(cached, "rb") as file:
                compressed = file.read()
        else:
            response = url_session.get(released["browser_download_url"], timeout=60)
            response.raise_for_status()
            compressed = response.content
        assert hashlib.sha256(compressed).hexdigest() == entry["sha256"]
        payload = json.loads(gzip.decompress(compressed))
        assert payload["model"]["model_key"] == model_key

    parity_entries = [
        (model_key, kinds["parity"])
        for model_key, kinds in manifest["model_assets"].items()
    ]
    with ThreadPoolExecutor(max_workers=8) as pool:
        list(pool.map(verify_model_asset, parity_entries))


@pytest.mark.parametrize("cache_state", ["missing", "valid", "corrupt"])
def test_parity_asset_cache_checks_bytes_and_avoids_downloads(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, cache_state: str
) -> None:
    """Cached assets still require matching bytes and never trigger a download."""
    from unittest.mock import Mock

    compressed = gzip.compress(json.dumps({"model": {"model_key": "test"}}).encode())
    digest = hashlib.sha256(compressed).hexdigest()
    entry = {"asset": "model.json.gz", "sha256": digest}
    manifest = {"base": entry, "model_assets": {"test": {"parity": entry}}}
    monkeypatch.setattr(sys.modules[__name__], "ROOT", str(tmp_path))
    monkeypatch.setattr(
        sys.modules[__name__], "parity_manifest", lambda _kind: manifest
    )
    cache_file = tmp_path / "site/static/energy-parity/assets/model.json.gz"
    if cache_state != "missing":
        cache_file.parent.mkdir(parents=True)
        cache_file.write_bytes(b"corrupt" if cache_state == "corrupt" else compressed)
    session = Mock(spec=requests.Session)
    session.get.return_value.content = compressed
    released = {
        "model.json.gz": {
            "digest": f"sha256:{digest}",
            "browser_download_url": "https://example.com/model.json.gz",
        }
    }
    with pytest.raises(AssertionError) if cache_state == "corrupt" else nullcontext():
        test_release_has_all_parity_manifest_assets("energy", released, session)
    assert session.get.call_count == int(cache_state == "missing")


def test_deploy_fetches_and_prunes_exact_parity_assets() -> None:
    """The deploy fetches exactly the manifest's parity assets and prunes the rest."""
    with open(f"{ROOT}/.github/workflows/gh-pages.yml", encoding="utf-8") as file:
        deploy = file.read()
    assert (
        ".base.asset, (.model_assets[] | .[].asset), "
        "((.structure_bundles // [])[] | .asset)" in deploy
    )
    assert "jq -er" in deploy
    build_commands = [
        step.get("run") for step in yaml.safe_load(deploy)["jobs"]["build"]["steps"]
    ]
    assert build_commands.index("pnpm fetch:parity") < build_commands.index(
        "pnpm exec vp build"
    )
    with open(f"{ROOT}/site/package.json", encoding="utf-8") as file:
        assert json.load(file)["scripts"]["fetch:parity"] == (
            "node scripts/fetch-parity-assets.ts"
        )
    assert "-*.json.gz" not in deploy
    assert "cancel-in-progress: ${{ github.event_name == 'pull_request' }}" in deploy
    cleanup = deploy.split("prune-parity-assets:", 1)[1]
    assert "needs: deploy" in cleanup
    assert "contents: write" in cleanup
    assert "github.ref == 'refs/heads/main'" in cleanup
    assert "gh pr list --state open" in cleanup
    assert "now - 3600" in cleanup
    assert "gh release delete-asset v1.0.0" in cleanup


@pytest.mark.skipif(
    sys.platform == "win32",
    reason="runs the Ubuntu cleanup step under /bin/bash with a fake gh",
)
@pytest.mark.parametrize("pr_list_fails", [False, True])
def test_parity_cleanup_deletes_only_unprotected_assets(
    tmp_path: Path, *, pr_list_fails: bool
) -> None:
    """Cleanup tolerates an inaccessible PR and deletes nothing without the PR list."""
    with open(f"{ROOT}/.github/workflows/gh-pages.yml", encoding="utf-8") as file:
        workflow = yaml.safe_load(file)
    step = workflow["jobs"]["prune-parity-assets"]["steps"][0]
    # GitHub adds pipefail only for an explicit bash. Without it a failed PR list would
    # leave the assets of open PRs unprotected.
    assert step["shell"] == "bash"
    fake_gh = tmp_path / "gh"
    fake_gh.write_text(
        r"""#!/bin/bash
set -eu
if [[ "$1 $2" == "api --method" ]]; then
  endpoint=$4
  if [[ "$endpoint" == repos/stale/repo/* ]]; then
    exit 1
  fi
  manifest=${endpoint#*contents/}
  manifest=${manifest%%\?*}
  base64 < "$REPO_ROOT/$manifest" | tr -d '\n'
elif [[ "$1 $2" == "pr list" ]]; then
  printf 'stale/repo\tdeadbeef\n'
  exit "$PR_LIST_STATUS"
elif [[ "$1 $2" == "release view" ]]; then
  printf '%s\n' $PROTECTED_ASSETS $STALE_ASSETS notes.txt
elif [[ "$1 $2" == "release delete-asset" ]]; then
  printf '%s\n' "$4" >> "$DELETED_LOG"
else
  exit 2
fi
""",
        encoding="utf-8",
    )
    fake_gh.chmod(0o755)
    kinds = ("energy", "kappa", "symmetry")
    protected = [parity_manifest(kind)["base"]["asset"] for kind in kinds]
    stale = [f"{kind}-parity-obsolete-{'0' * 16}.json.gz" for kind in kinds]
    deleted_log = tmp_path / "deleted"
    env = os.environ | {
        "DELETED_LOG": str(deleted_log),
        "GH_REPO": "janosh/matbench-discovery",
        "GITHUB_SHA": "main-sha",
        "PATH": f"{tmp_path}:{os.environ['PATH']}",
        "PR_LIST_STATUS": str(int(pr_list_fails)),
        "PROTECTED_ASSETS": " ".join(protected),
        "REPO_ROOT": ROOT,
        "STALE_ASSETS": " ".join(stale),
    }
    result = subprocess.run(
        ["/bin/bash", "-e", "-o", "pipefail", "-c", step["run"]],
        cwd=ROOT,
        env=env,
        capture_output=True,
        check=False,
        text=True,
    )
    assert result.returncode == int(pr_list_fails), result.stderr
    assert "Skipping unavailable or invalid stale/repo@deadbeef" in result.stderr
    assert deleted_log.exists() is not pr_list_fails
    if not pr_list_fails:
        deleted = deleted_log.read_text(encoding="utf-8")
        assert deleted.splitlines() == stale


@pytest.fixture
def refresh_manifest() -> tuple[dict[str, Any], dict[str, Any]]:
    """Build a compatible base and model asset manifest for targeted refreshes."""
    base = {"material_ids": ["material-1", "material-2"]}
    manifest = {
        "schema_version": asset_helpers.PARITY_MANIFEST_SCHEMA_VERSION,
        "asset_prefix": "parity-v1",
        "base": {
            "asset": asset_helpers.content_addressed_name(
                "parity-v1-base", asset_helpers.json_content_sha256(base)
            ),
            "sha256": "d" * 64,
        },
        "model_assets": {
            model_key: {
                kind: {
                    "asset": asset_helpers.content_addressed_name(
                        asset_helpers.model_asset_stem("parity-v1", kind, model_key),
                        "b" * 64,
                    ),
                    "sha256": "a" * 64,
                }
                for kind in ("parity", "modes")
            }
            for model_key in (
                Model["mace_mp_0"].key,
                Model["chgnet_0_3_0"].key,
                "retired",
            )
        },
    }
    return manifest, base


def test_targeted_parity_requires_matching_base(
    refresh_manifest: tuple[dict[str, Any], dict[str, Any]],
) -> None:
    """Targeted refresh rejects missing, stale, or malformed manifest entries."""
    manifest, base = refresh_manifest
    model_key = Model["mace_mp_0"].key
    kinds = manifest["model_assets"][model_key]
    with pytest.raises(FileNotFoundError, match="existing manifest"):
        asset_helpers.retained_parity_assets(None, (), base, "parity-v1")
    with pytest.raises(ValueError, match="base content changed"):
        asset_helpers.retained_parity_assets(
            manifest, (), base | {"values": [1]}, "parity-v1"
        )
    for update, message in (
        ({"asset_prefix": "parity-v2"}, "asset prefix changed"),
        ({"schema_version": 2}, "predates per-model asset kinds"),
        ({"base": manifest["base"] | {"sha256": "invalid"}}, "base asset metadata"),
        ({"model_assets": {model_key: {"modes": kinds["modes"]}}}, "has no parity"),
        ({"model_assets": {model_key: kinds | {"bogus": kinds["parity"]}}}, "Unknown"),
        (
            {
                "model_assets": {
                    model_key: {"parity": kinds["parity"] | {"sha256": "invalid"}}
                }
            },
            "parity asset metadata",
        ),
    ):
        with pytest.raises(ValueError, match=message):
            asset_helpers.retained_parity_assets(
                manifest | update, (), base, "parity-v1"
            )
    # An absent model_assets must fail: returning {} would erase peer models.
    manifest.pop("model_assets")
    with pytest.raises(TypeError, match="model_assets must be an object"):
        asset_helpers.retained_parity_assets(manifest, (), base, "parity-v1")


@pytest.mark.parametrize("targeted", [False, True])
def test_retained_parity_assets_drops_targeted_and_inactive_models(
    refresh_manifest: tuple[dict[str, Any], dict[str, Any]],
    targeted: bool,
) -> None:
    """Retain immutable base and active peers, including their complete asset kinds."""
    assert asset_helpers.resolve_models(["mace_mp_0", "mace-mp-0"]) == (
        Model["mace_mp_0"],
    )
    manifest, base = refresh_manifest
    target_keys = (Model["mace_mp_0"].key,) if targeted else ()
    expected = {
        key: kinds
        for key, kinds in manifest["model_assets"].items()
        if key != "retired" and key not in target_keys
    }
    assert asset_helpers.retained_parity_assets(
        manifest, target_keys, base, "parity-v1"
    ) == (
        manifest["base"],
        expected,
    )


@pytest.mark.parametrize("replace_fails", [False, True])
def test_prune_unreferenced_assets_keeps_exactly_the_manifest(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, replace_fails: bool
) -> None:
    """Pruning after the write deletes only files the new manifest does not name."""
    model_key = Model["mace_mp_0"].key
    # a peer whose key extends the target key must survive: name-prefix matching alone
    # would delete `<key>-variant` when refreshing `<key>`
    extended_key = f"{model_key}-variant"
    kept = {
        "parity-v1-base-" + "0" * 16 + ".json.gz",
        f"parity-v1-model-{model_key}-{'0' * 16}.json.gz",
        f"parity-v1-modes-{model_key}-{'0' * 16}.json.gz",
        f"parity-v1-model-{extended_key}-{'0' * 16}.json.gz",
        "parity-v1-structures-000-" + "0" * 16 + ".json.gz",
    }
    stale = {
        f"parity-v1-model-{model_key}-{'1' * 16}.json.gz",  # superseded content hash
        "parity-v1-model-retired-model-" + "0" * 16 + ".json.gz",  # deactivated model
        f"parity-v1-modes-{extended_key}-{'0' * 16}.json.gz",  # dropped sidecar
    }
    for name in kept | stale:
        (tmp_path / name).touch()
    (tmp_path / "unrelated-prefix-asset.json.gz").touch()

    manifest = {
        "base": {"asset": "parity-v1-base-" + "0" * 16 + ".json.gz"},
        "model_assets": {
            model_key: {
                "parity": {"asset": f"parity-v1-model-{model_key}-{'0' * 16}.json.gz"},
                "modes": {"asset": f"parity-v1-modes-{model_key}-{'0' * 16}.json.gz"},
            },
            extended_key: {
                "parity": {
                    "asset": f"parity-v1-model-{extended_key}-{'0' * 16}.json.gz"
                }
            },
        },
        "structure_bundles": [
            {"asset": "parity-v1-structures-000-" + "0" * 16 + ".json.gz"}
        ],
    }
    manifest_path = tmp_path / "manifest.json"
    manifest_path.write_text('{"previous": true}\n')
    if replace_fails:

        def fail_replace(*_args: object) -> None:
            """Simulate a failed manifest replacement."""
            raise OSError("replace failed")

        monkeypatch.setattr("os.replace", fail_replace)
        with pytest.raises(OSError, match="replace failed"):
            asset_helpers.write_manifest(manifest_path, manifest)
        assert manifest_path.read_text() == '{"previous": true}\n'
        assert {path.name for path in tmp_path.iterdir()} == kept | stale | {
            "manifest.json",
            "unrelated-prefix-asset.json.gz",
        }
        return
    asset_helpers.write_manifest(manifest_path, manifest)
    assert json.loads(manifest_path.read_text()) == manifest
    removed = asset_helpers.prune_unreferenced_assets(tmp_path, "parity-v1", manifest)
    assert set(removed) == stale
    # files under another prefix are never touched
    assert {path.name for path in tmp_path.iterdir()} == kept | {
        "manifest.json",
        "unrelated-prefix-asset.json.gz",
    }


def test_compact_phonon_modes_keys_endpoint_eigenvectors_by_q_index() -> None:
    """The site modes asset keys stored endpoint eigenvectors by q-point index."""
    record = make_harmonic_record()
    compact = kappa_assets.compact_phonon_modes(record)
    assert set(compact) == {
        "primitive",
        "segments",
        "q_points",
        "distances",
        "frequencies",
        "eigenvectors",
    }
    assert compact["primitive"]["symbols"] == ["Na", "Cl"]
    assert compact["primitive"]["lattice"][0][0] == round(3.123456789, 4)
    assert compact["segments"] == record["band_path"]["segments"]
    # every path point keeps frequencies, eigenvectors exist only at endpoints and
    # are keyed by q-point index, not by storage position
    np.testing.assert_allclose(
        compact["frequencies"], record["band_path"]["frequencies"], atol=5e-5, rtol=0
    )
    assert list(compact["eigenvectors"]) == ["0", "2", "4"]
    stored = record["band_path"]["endpoint_eigenvectors"]
    for position, vectors in enumerate(compact["eigenvectors"].values()):
        np.testing.assert_allclose(vectors, stored[position], atol=5e-5, rtol=0)
    # JSON must round-trip (no numpy scalars/arrays left behind)
    json.dumps(compact)


# The client indexes these arrays together; reject malformed shapes before export.
@pytest.mark.parametrize(
    ("field_path", "value", "expected"),
    [
        (("band_path", "q_points"), np.zeros((2, 3)), "finite q_points"),
        (("band_path", "q_points"), np.zeros((5, 2)), "finite q_points"),
        (("band_path", "distances"), [0, 1, 0, 2, 3], "decreasing"),
        (("band_path", "frequencies"), np.full((5, 6), np.nan), "finite frequencies"),
        (
            ("band_path", "endpoint_indices"),
            [0, 2.0, 4],
            "differ from segment endpoints",
        ),
        (("band_path", "distances"), np.zeros(7), "finite distances"),
        (("primitive", "masses"), [1.0], "finite masses"),
        (("primitive", "masses"), [0.0, 1.0], "masses must be positive"),
        (
            ("band_path", "endpoint_eigenvectors"),
            np.zeros((3, 6, 2, 3, 2)),
            "zero displacement",
        ),
        (("primitive", "frac_coords"), np.zeros((1, 3)), "finite frac_coords"),
        (
            ("band_path", "frequencies"),
            np.zeros((5, 5)),
            r"finite frequencies of shape \(5, 6\)",
        ),
        (("band_path", "segments", 1, "end_index"), 99, "outside 0..4"),
        (("band_path", "segments", 0, "start_index"), -1, "outside 0..4"),
        (("band_path", "segments", 0, "end_index"), 1, "differ from segment endpoints"),
        (("band_path", "endpoint_indices"), [0, 1, 4], "differ from segment endpoints"),
        (("band_path", "endpoint_indices"), [4, 2, 0], "differ from segment endpoints"),
        (
            ("band_path", "endpoint_eigenvectors"),
            np.zeros((3, 6, 3, 3, 2)),
            r"endpoint_eigenvectors .*got \(3, 6, 3, 3, 2\)",
        ),
        (
            ("band_path", "endpoint_eigenvectors"),
            np.zeros((2, 6, 2, 3, 2)),
            r"endpoint_eigenvectors .*got \(2, 6, 2, 3, 2\)",
        ),
        (("band_path", "segments"), [], "no band-path segments"),
    ],
)
def test_compact_phonon_modes_rejects_inconsistent_shapes(
    field_path: tuple[str | int, ...], value: object, expected: str
) -> None:
    """Every array the client indexes is checked against the frequency grid."""
    record = make_harmonic_record()
    target: Any = record
    for key in field_path[:-1]:
        target = target[key]
    target[field_path[-1]] = value
    with pytest.raises(ValueError, match=expected):
        kappa_assets.compact_phonon_modes(record)


def test_load_phonon_modes(tmp_path: Path) -> None:
    """Sidecars load into ID-sorted compact modes whatever their record order/layout."""
    records = [make_harmonic_record(material_id=f"material-{idx}") for idx in (1, 2, 3)]

    def load(
        payload: list[dict[str, Any]] | dict[str, str], *, plain: bool = False
    ) -> dict[str, dict[str, Any]]:
        """Round-trip records through a real compressed sidecar."""
        path = tmp_path / "model-phonons.json.gz"
        with gzip.open(path, mode="wt", encoding="utf-8") as file:
            if plain:  # what a contributor gets from a bare json.dump
                json.dump(json_ready(payload), file, indent=2)
            else:
                assert isinstance(payload, list)
                write_json_records(file, payload)
        return kappa_assets.load_phonon_modes(str(path))

    modes = load(records)
    assert list(modes) == ["material-1", "material-2", "material-3"]
    assert modes["material-1"]["segments"][0]["start_label"] == "GAMMA"
    # record order and JSON layout must not reach the content-addressed asset name
    assert modes == load(records[::-1]) == load(records, plain=True)
    failed = make_harmonic_record(material_id="material-4")
    del failed["band_path"]
    failed["errors"] = {"band_path": {"message": "seekpath failed"}}
    assert list(load([records[0], failed])) == ["material-1"]
    with pytest.raises(ValueError, match="duplicate material material-4"):
        load([failed, failed])
    assert load([failed]) == {}
    with pytest.raises(ValueError, match="has no records"):
        load([])
    with pytest.raises(TypeError, match="must hold a JSON array"):
        load({"material-1": "a mapping, not the expected array"}, plain=True)
    del failed["errors"]
    with pytest.raises(KeyError, match="errors"):
        load([failed])


def test_structure_bundle_metadata_is_complete() -> None:
    """Structure bundle metadata requires exact count, order, names, and digests."""
    bundles = [
        {
            "asset": asset_helpers.content_addressed_name(
                f"parity-v1-structures-{bundle_idx:03d}", "a" * 64
            ),
            "sha256": "b" * 64,
        }
        for bundle_idx in range(2)
    ]
    assert energy_assets.valid_structure_bundles(bundles, "parity-v1", 2)
    invalid_bundles = [
        None,
        bundles[:1],
        bundles[::-1],
        [bundles[0] | {"sha256": "invalid"}, bundles[1]],
    ]
    assert all(
        not energy_assets.valid_structure_bundles(value, "parity-v1", 2)
        for value in invalid_bundles
    )


def test_targeted_energy_requires_matching_structure_bundles(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A targeted energy refresh cannot recreate shared structure assets."""
    df_preds = pd.DataFrame({energy_assets.Key.mat_id: ["material-1"]})
    monkeypatch.setattr(energy_assets, "load_wbm_preds", lambda **_kwargs: df_preds)
    monkeypatch.setattr(energy_assets, "read_manifest", lambda _path: {})

    with pytest.raises(ValueError, match="structures changed; run a full refresh"):
        energy_assets.main(["--models", Model["mace_mp_0"].name])


@pytest.mark.parametrize(
    "parse_args", [energy_assets.parse_args, kappa_assets.parse_args]
)
def test_parity_generators_reject_empty_target_lists(
    parse_args: Callable[[list[str]], object],
) -> None:
    """An explicit empty --models cannot silently become a full refresh."""
    with pytest.raises(SystemExit):
        parse_args(["--models"])


NOT_POSITIVE = "expected a positive integer"
SCRATCH_MANIFEST = "--limit-rows requires a scratch --manifest path"


@pytest.mark.parametrize(
    ("argv", "expected_error"),
    [
        *(
            ([option, value], NOT_POSITIVE)
            for option in ("--structure-shard-size", "--structure-bundle-size")
            for value in ("0", "-1")
        ),
        # debug row limits must never overwrite the committed manifest
        (["--limit-rows", "5"], SCRATCH_MANIFEST),
        (
            ["--limit-rows", "5", "--manifest", energy_assets.MANIFEST_PATH],
            SCRATCH_MANIFEST,
        ),
        (["--limit-rows", "0", "--manifest", "scratch.json"], NOT_POSITIVE),
        (["--limit-rows", "5", "--manifest", "scratch.json"], None),
    ],
)
def test_energy_parse_args_validation(
    argv: list[str], expected_error: str | None, capsys: pytest.CaptureFixture[str]
) -> None:
    """Sizes and row limits must be positive; row limits need a scratch manifest."""
    if expected_error is None:
        assert energy_assets.parse_args(argv).limit_rows == 5
        return
    with pytest.raises(SystemExit):
        energy_assets.parse_args(argv)
    assert expected_error in capsys.readouterr().err


@pytest.mark.parametrize("missing", ["structure", "metadata"])
def test_kappa_requires_complete_reference_data(
    monkeypatch: pytest.MonkeyPatch, missing: str
) -> None:
    """Kappa generation fails instead of emitting incomplete reference rows."""
    reference = pd.DataFrame(index=["material-1"])
    structures = {} if missing == "structure" else {"material-1": {}}
    metadata = (
        {}
        if missing == "metadata"
        else {"material-1": {"formula": "H", "n_sites": 1, "spacegroup": 1}}
    )
    monkeypatch.setattr(kappa_assets, "resolve_models", lambda _refs: ())
    monkeypatch.setattr(
        kappa_assets, "load_reference", lambda: (reference, structures, metadata)
    )
    with pytest.raises(KeyError, match="material-1"):
        kappa_assets.main([])


@pytest.mark.parametrize(
    ("resolution_error", "read_error"),
    [
        (FileNotFoundError("missing"), None),
        (ValueError("checksum"), None),
        (None, OSError("corrupt")),
        (None, None),  # all band paths may fail without invalidating the run
    ],
)
def test_targeted_kappa_handles_declared_artifacts(
    monkeypatch: pytest.MonkeyPatch,
    resolution_error: Exception | None,
    read_error: Exception | None,
    tmp_path: Path,
) -> None:
    """Artifact errors abort generation, while failed bands retain a modes asset."""

    class BrokenModel:
        """Minimal model whose declared kappa artifact cannot be loaded."""

        key = "broken-model"
        label = "Broken model"
        kappa_103_phonon_path = str(tmp_path / "phonons.json.gz")

        @property
        def kappa_103_path(self) -> str:
            """Raise the configured artifact resolution failure."""
            if resolution_error is not None:
                raise resolution_error
            return "prediction.json.gz"

    monkeypatch.setattr(kappa_assets, "resolve_models", lambda _refs: (BrokenModel(),))
    reference = pd.DataFrame(
        {kappa_assets.KAPPA_TOT_AVG: [[1.0]]}, index=["material-1"]
    )
    structures = {"material-1": {"sites": []}}
    metadata = {"material-1": {"formula": "H", "n_sites": 1, "spacegroup": 1}}
    monkeypatch.setattr(
        kappa_assets, "load_reference", lambda: (reference, structures, metadata)
    )
    monkeypatch.setattr(
        kappa_assets, "read_manifest", lambda _path: {"model_assets": {}}
    )
    monkeypatch.setattr(
        kappa_assets,
        "retained_parity_assets",
        lambda *_args: ({"asset": "base.json.gz", "sha256": "a" * 64}, {}),
    )
    monkeypatch.setattr(
        kappa_assets, "prune_unreferenced_assets", lambda *_args, **_kwargs: []
    )

    def read_kappa_json(_path: str) -> pd.DataFrame:
        """Return reference data or raise the configured read failure."""
        if read_error is not None:
            raise read_error
        return reference

    monkeypatch.setattr(kappa_assets, "read_kappa_json", read_kappa_json)
    manifest_path = tmp_path / "manifest.json"
    args = [
        "--models",
        BrokenModel.key,
        "--manifest",
        str(manifest_path),
        "--out-dir",
        str(tmp_path),
    ]
    if artifact_error := resolution_error or read_error:
        with pytest.raises(type(artifact_error), match=str(artifact_error)):
            kappa_assets.main(args)
    else:
        failed = make_harmonic_record()
        del failed["band_path"]
        failed["errors"] = {"band_path": {"message": "seekpath failed"}}
        with gzip.open(BrokenModel.kappa_103_phonon_path, "wt") as file:
            write_json_records(file, [failed])
        kappa_assets.main(args)
        manifest = json.loads(manifest_path.read_text())
        modes = manifest["model_assets"][BrokenModel.key]["modes"]
        assert modes["source_md5"] == file_digest(
            BrokenModel.kappa_103_phonon_path, "md5"
        )
        with gzip.open(tmp_path / "assets" / modes["asset"], "rt") as file:
            assert json.load(file)["model"] == {
                "model_key": BrokenModel.key,
                "materials": {},
            }


@pytest.mark.parametrize("grouped", [False, True])
def test_write_structure_shards(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, *, grouped: bool
) -> None:
    """Resolve WBM frames by ID even with grouped ZIP members and reordered rows."""
    source = tmp_path / "source.zip"
    requested = ["wbm-1-2", "wbm-1-1"]
    header = "1\nProperties=species:S:1:pos:R:3 material_id="
    frames = {mid: f"{header}{mid}\nH 0 0 1.23456\n" for mid in reversed(requested)}
    with ZipFile(source, mode="w") as archive:
        if grouped:
            archive.writestr("wbm-1-1--wbm-1-2.extxyz", "".join(frames.values()))
        else:
            for mid, frame in frames.items():
                archive.writestr(f"{mid}.extxyz", frame)
    files = SimpleNamespace(wbm_initial_atoms=SimpleNamespace(path=str(source)))
    monkeypatch.setattr(energy_assets, "DataFiles", files)
    [bundle] = energy_assets.write_structure_shards(requested, tmp_path, "test", 1, 2)
    with gzip.open(tmp_path / bundle["asset"]) as stream:
        shards = json.load(stream)["shards"]
    for idx, material_id in enumerate(requested):
        assert shards[str(idx)] == {
            material_id: f"{header}{material_id}\nH 0.0 0.0 1.235\n"
        }


def test_compact_extxyz_rounds_positions_and_drops_negative_zero() -> None:
    """Positions round to the requested decimals; ulp-level -0.0 becomes 0.0."""
    text = (
        '2\nLattice="3 0 0 0 3 0 0 0 3" Properties=species:S:1:pos:R:3 pbc="T T T"\n'
        "Na -1e-17 1.23456 0.0\nCl 1.5 -1.5004 1.5\n"
    )
    compact = asset_helpers.compact_extxyz(text, decimals=3).splitlines()
    assert compact[2:] == ["Na 0.0 1.235 0.0", "Cl 1.5 -1.5 1.5"]
