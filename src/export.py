"""CSV and JSON serialisation for design results."""

from __future__ import annotations

import csv
import io
import json


def flatten_row(row: dict, prefix: str = "") -> dict:
    """Flatten nested dicts into dotted keys; lists become JSON strings."""
    flat: dict = {}
    for key, value in row.items():
        name = f"{prefix}.{key}" if prefix else str(key)
        if isinstance(value, dict):
            flat.update(flatten_row(value, name))
        elif isinstance(value, list):
            flat[name] = json.dumps(value)
        else:
            flat[name] = value
    return flat


def rows_to_csv(rows: list[dict]) -> str:
    """Serialise result rows to CSV text with flattened nested fields."""
    if not rows:
        return ""
    flat_rows = [flatten_row(row) for row in rows]
    fieldnames: list[str] = []
    for flat in flat_rows:
        for key in flat:
            if key not in fieldnames:
                fieldnames.append(key)
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(flat_rows)
    return buffer.getvalue()


def rows_to_json(rows: list[dict]) -> str:
    """Serialise result rows to indented JSON text."""
    return json.dumps(rows, indent=2)
