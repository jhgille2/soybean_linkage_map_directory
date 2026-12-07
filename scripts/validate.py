"""Check every table under data/ against schema/tables.yaml.

Fails when a table is missing, its columns differ from the schema (order included), it has fewer
rows than min_rows, a primary key is duplicated, or a data file is not described in the schema.

    python scripts/validate.py
"""
from __future__ import annotations

import sys

import pandas as pd

from common import DATA, ROOT, load_yaml


def main() -> int:
    schema = load_yaml(ROOT / "schema" / "tables.yaml")["tables"]
    errors, seen = [], set()
    for name, t in schema.items():
        for path in [t["path"]] + t.get("also", []):
            seen.add(path)
            f = ROOT / path
            if not f.exists():
                errors.append(f"{name}: missing {path}")
                continue
            d = pd.read_csv(f, sep="\t", low_memory=False)
            cols = list(t["columns"])
            if list(d.columns) != cols:
                extra = [c for c in d.columns if c not in cols]
                miss = [c for c in cols if c not in d.columns]
                errors.append(f"{path}: columns differ (undocumented {extra}, missing {miss}, or order)")
            if len(d) < t.get("min_rows", 1):
                errors.append(f"{path}: {len(d)} rows < min_rows {t.get('min_rows')}")
            pk = t.get("primary_key")
            if pk and d[pk].duplicated().any():
                errors.append(f"{path}: duplicated {pk}: {d[pk][d[pk].duplicated()].head(3).tolist()}")
            print(f"ok  {path}  {len(d):,} rows")
    for f in sorted(DATA.rglob("*.tsv*")):
        rel = f.relative_to(ROOT).as_posix()
        if not rel.startswith("data/raw/") and rel not in seen:
            errors.append(f"{rel}: not described in schema/tables.yaml")
    for e in errors:
        print("ERROR", e)
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
