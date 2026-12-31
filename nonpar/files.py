"""Read selected columns and retain an audit of the analyzed records."""

import csv
import gzip
import json
import math
from array import array
from pathlib import Path


def _records(stream, name, columns):
    if name.endswith(".json"):
        rows = json.load(stream)
        if not isinstance(rows, list):
            raise ValueError("expected a JSON array of records")
        for row in rows:
            if not isinstance(row, dict) or not row.keys() >= set(columns):
                raise ValueError("missing JSON column")
            yield [row[c] for c in columns]
    else:
        rows = csv.reader(stream, strict=True)
        header = next(rows, [])
        if len(set(header)) != len(header):
            raise ValueError("duplicate CSV header")
        indices = [header.index(c) for c in columns]
        for row in rows:
            if len(row) != len(header):
                raise ValueError(f"ragged CSV at line {rows.line_num}")
            yield [row[i] for i in indices]


def _missing(v):
    return v is None or str(v).strip().lower() in {"", ".", "na", "nan", "n/a", "null"}


def load_columns(path, columns, missing="omit", by=None):
    if not columns or missing not in ("omit", "raise"):
        raise ValueError("specify columns and a valid missing policy")
    path = Path(path)
    compressed = path.suffix == ".gz"
    opener = gzip.open if compressed else open
    name = path.stem if compressed else path.name
    selected = [*columns, by] if by else columns
    values = [array("d") for _ in columns]
    labels = []
    dropped = 0
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        for i, row in enumerate(_records(stream, name, selected), 1):
            if any(map(_missing, row)):
                if missing == "raise":
                    raise ValueError(f"missing value at record {i}")
                dropped += 1
                continue
            if by:
                labels.append(str(row.pop()).strip())
            for col, v in zip(values, row):
                x = float(v)
                if not math.isfinite(x):
                    raise ValueError(f"nonfinite value at record {i}")
                col.append(x)
    if not values[0]:
        raise ValueError("no complete records")
    return values, labels, {"used": len(values[0]), "dropped": dropped}


def analyze_file(method, path, columns, *, by=None, missing="omit", **options):
    import nonpar

    if method not in nonpar.__all__:
        raise ValueError("unknown test")
    values, labels, audit = load_columns(path, columns, missing, by)
    if by:
        if len(columns) != 1 or method not in (
            "mann_whitney",
            "ks",
            "kruskal",
            "jonckheere",
        ):
            raise ValueError("grouped input needs a single response")
        groups = {}
        for label, v in zip(labels, values[0]):
            groups.setdefault(label, []).append(v)
        audit.update(groups=list(groups), sizes=list(map(len, groups.values())))
        values = list(groups.values())
        if method in ("kruskal", "jonckheere"):
            values = [values]
        elif len(groups) != 2:
            raise ValueError("need two groups")
    elif method in ("kruskal", "jonckheere"):
        values = [values]
    elif method in ("friedman", "cochran"):
        values = [zip(*values)]
    elif method in ("mcnemar", "fisher"):
        if any(not v.is_integer() or v >= 2**53 for col in values for v in col):
            raise ValueError("expected integer counts below 2^53")
        values = [[list(map(int, row)) for row in zip(*values)]]
    elif len(values) != 2 and not (method == "wilcoxon" and len(values) == 1):
        raise ValueError("expected two columns")
    return dict(getattr(nonpar, method)(*values, **options), records=audit)
