"""Small client for the QLever Wikidata SPARQL endpoint."""

import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

QLEVER_API = "https://qlever.dev/api/wikidata"

# The public endpoint answers "429 Too Many Requests" (and occasionally 5xx)
# when it is busy; these are worth waiting out, other errors are not.
_RETRY_STATUS = {429, 500, 502, 503, 504}
_RETRY_WAITS = (30, 60, 120, 240)


def download_qlever_csv(
    query: str,
    output_path: str | Path,
    timeout: int = 900,
    retry_waits: tuple[int, ...] = _RETRY_WAITS,
) -> None:
    """Run a SPARQL query on QLever and save the result as CSV.

    The file is written next to its final name and renamed when complete, so
    a failed or interrupted download never leaves a truncated CSV behind.

    Args:
        query: SPARQL query text.
        output_path: Path where the CSV file will be written.
        timeout: Seconds to wait for the response.
        retry_waits: Seconds to wait before each retry when the server is
            busy (HTTP 429 or 5xx). An empty tuple disables retries.
    """
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    body = urllib.parse.urlencode(
        {
            "query": query,
            "action": "csv_export",
            "filename": output_path.name,
        },
    ).encode("utf-8")
    req = urllib.request.Request(
        QLEVER_API,
        data=body,
        headers={"Content-Type": "application/x-www-form-urlencoded"},
        method="POST",
    )
    partial_path = output_path.with_name(output_path.name + ".part")
    for wait in (*retry_waits, None):
        try:
            with (
                urllib.request.urlopen(req, timeout=timeout) as response,
                open(partial_path, "wb") as out,
            ):
                while chunk := response.read(1 << 20):
                    out.write(chunk)
            break
        except urllib.error.HTTPError as err:
            if err.code in _RETRY_STATUS and wait is not None:
                print(f"  QLever returned HTTP {err.code}; retrying in {wait} s")
                time.sleep(wait)
                continue
            # QLever explains rejected queries in a JSON body; surface it.
            detail = err.read().decode("utf-8", errors="replace")
            try:
                detail = json.loads(detail).get("exception", detail)
            except json.JSONDecodeError:
                pass
            msg = f"QLever returned HTTP {err.code}: {detail}"
            raise RuntimeError(msg) from err
    os.replace(partial_path, output_path)
