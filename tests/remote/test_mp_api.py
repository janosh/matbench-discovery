"""Tests for the Materials Project API client."""

import io
import json
import urllib.parse
import urllib.request

import pytest

from matbench_discovery.remote import mp_api


def test_query_mp_api_pages_until_total(monkeypatch: pytest.MonkeyPatch) -> None:
    """query_mp_api pages with _skip/_limit, sends the key and stops at total_doc."""
    docs = [{"material_id": f"mp-{idx}"} for idx in range(5)]
    requests: list[urllib.request.Request] = []

    def fake_urlopen(request: urllib.request.Request, timeout: float) -> io.BytesIO:  # noqa: ARG001
        """Serve one page of docs from the request's _skip and _limit."""
        requests.append(request)
        query = urllib.parse.parse_qs(urllib.parse.urlsplit(request.full_url).query)
        skip, limit = int(query["_skip"][0]), int(query["_limit"][0])
        page = {"data": docs[skip : skip + limit], "meta": {"total_doc": len(docs)}}
        return io.BytesIO(json.dumps(page).encode())

    monkeypatch.setattr(mp_api.urllib.request, "urlopen", fake_urlopen)
    monkeypatch.delenv("MP_API_KEY", raising=False)
    with pytest.raises(KeyError, match="MP_API_KEY"):
        mp_api.query_mp_api("materials/thermo", ["material_id"])

    monkeypatch.setenv("MP_API_KEY", "test-key")
    out = mp_api.query_mp_api(
        "/materials/thermo/", ["material_id", "chemsys"], page_size=2, nelements=1
    )
    assert out == docs
    assert len(requests) == 3
    first = urllib.parse.urlsplit(requests[0].full_url)
    assert first.path == "/materials/thermo/"
    assert urllib.parse.parse_qs(first.query) == {
        "nelements": ["1"],
        "_fields": ["material_id,chemsys"],
        "_limit": ["2"],
        "_skip": ["0"],
    }
    assert requests[0].get_header("X-api-key") == "test-key"
