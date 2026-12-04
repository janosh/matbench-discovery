"""Materials Project REST API client."""

import json
import os
import urllib.parse
import urllib.request
from collections.abc import Sequence
from typing import Any, Final

MP_API_URL: Final = "https://api.materialsproject.org"


def query_mp_api(
    endpoint: str, fields: Sequence[str], *, page_size: int = 1000, **params: str | int
) -> list[dict[str, Any]]:
    """Fetch every document of a Materials Project API endpoint as plain dicts.

    Args:
        endpoint (str): API path such as "materials/thermo".
        fields (Sequence[str]): Document fields to return.
        page_size (int): Documents per request (the API allows at most 1000).
        **params: Query filters, e.g. thermo_types="GGA_GGA+U" or nelements=1.

    Returns:
        list[dict[str, Any]]: All matching documents, in API order.
    """
    if not (api_key := os.environ.get("MP_API_KEY")):
        raise KeyError("set MP_API_KEY to a Materials Project API key")
    docs: list[dict[str, Any]] = []
    while True:
        query = {**params, "_fields": ",".join(fields), "_limit": page_size}
        query["_skip"] = len(docs)
        url = f"{MP_API_URL}/{endpoint.strip('/')}/?{urllib.parse.urlencode(query)}"
        # fixed https host, so urllib's file:/custom-scheme risk (S310) cannot apply
        request = urllib.request.Request(url, headers={"X-API-KEY": api_key})  # noqa: S310
        with urllib.request.urlopen(request, timeout=120) as response:  # noqa: S310
            page = json.load(response)
        docs += page["data"]
        if not page["data"] or len(docs) >= page["meta"]["total_doc"]:
            return docs
