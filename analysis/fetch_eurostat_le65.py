#!/usr/bin/env python3
"""Fetch the Eurostat LE65 validation slice.

Requires: Python requests and the Eurostat demo_mlexpec API; no pipeline run.
Produces: the OUTPUT.csv consumed by analysis/literature_validation.R, and
  OUTPUT.csv.manifest.json with the retrieval time (UTC), the request URL, the
  dataset's last update reported by Eurostat and the SHA-256 of OUTPUT.csv.
How to run: python analysis/fetch_eurostat_le65.py results/paper_validation_new/eurostat_le65.csv
Notes: the API is queried at run time; cite the manifest's retrieval date as the
  access date of the Eurostat data.
"""

import csv
import datetime
import hashlib
import itertools
import json
import math
import subprocess
import sys
from pathlib import Path

import requests


DATASET = "demo_mlexpec"
API = f"https://ec.europa.eu/eurostat/api/dissemination/statistics/1.0/data/{DATASET}"
GEOS = ["EU27_2020", "ES", "SE", "PL"]
YEARS = ["2019", "2023"]


def ordered_codes(dimension):
    index = dimension["category"]["index"]
    if isinstance(index, list):
        return index
    return [code for code, _ in sorted(index.items(), key=lambda item: item[1])]


def flatten_jsonstat(payload):
    ids = payload["id"]
    sizes = payload["size"]
    codes = [ordered_codes(payload["dimension"][dim]) for dim in ids]
    values = payload.get("value", {})
    rows = []
    for positions in itertools.product(*[range(size) for size in sizes]):
        flat = 0
        for pos, size in zip(positions, sizes):
            flat = flat * size + pos
        if isinstance(values, list):
            value = values[flat] if flat < len(values) else None
        else:
            value = values.get(str(flat), values.get(flat))
        row = {dim: codes[i][pos] for i, (dim, pos) in enumerate(zip(ids, positions))}
        row["value"] = value
        rows.append(row)
    return rows


def main(output):
    params = [
        ("lang", "en"),
        ("freq", "A"),
        ("unit", "YR"),
        ("sex", "T"),
        ("age", "Y65"),
    ]
    params.extend(("geo", geo) for geo in GEOS)
    params.extend(("time", year) for year in YEARS)
    retrieved_at = datetime.datetime.now(datetime.timezone.utc)
    response = requests.get(API, params=params, timeout=60)
    response.raise_for_status()
    payload = response.json()
    rows = [
        row
        for row in flatten_jsonstat(payload)
        if row.get("geo") in GEOS and row.get("time") in YEARS
    ]
    if len(rows) != len(GEOS) * len(YEARS):
        raise RuntimeError(f"Expected 8 values, got {len(rows)}")
    if any(row["value"] is None or not math.isfinite(float(row["value"])) for row in rows):
        raise RuntimeError("Eurostat returned a missing or non-finite value")
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=["geo", "year", "LE65", "source_url"])
        writer.writeheader()
        for row in sorted(rows, key=lambda item: (item["geo"], item["time"])):
            writer.writerow(
                {
                    "geo": row["geo"],
                    "year": row["time"],
                    "LE65": row["value"],
                    "source_url": response.url,
                }
            )
    write_manifest(output, retrieved_at, response, payload, len(rows))
    print(output)


def git_commit():
    try:
        return subprocess.run(
            ["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=True,
            cwd=Path(__file__).resolve().parent,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def write_manifest(output, retrieved_at, response, payload, n_rows):
    """Record when and how the data were retrieved (the access date to cite)."""
    manifest = {
        "dataset": DATASET,
        "publisher": "Eurostat",
        "retrieved_at_utc": retrieved_at.isoformat(timespec="seconds"),
        "access_date": retrieved_at.date().isoformat(),
        "request_url": response.url,
        "http_status": response.status_code,
        "eurostat_last_update": payload.get("updated"),
        "dataset_label": payload.get("label"),
        "rows": n_rows,
        "output": output.name,
        "output_sha256": hashlib.sha256(output.read_bytes()).hexdigest(),
        "script": "analysis/fetch_eurostat_le65.py",
        "git_commit": git_commit(),
    }
    path = output.with_name(output.name + ".manifest.json")
    path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(path)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: fetch_eurostat_le65.py OUTPUT.csv")
    main(sys.argv[1])
