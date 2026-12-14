#!/usr/bin/env python3
"""Export the exact CellPhoneDB v2 gene universe and SQLite schema."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sqlite3
from pathlib import Path


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    db = Path(args.db).resolve()
    out = Path(args.outdir).resolve()
    out.mkdir(parents=True, exist_ok=True)

    con = sqlite3.connect(str(db))
    tables = [r[0] for r in con.execute(
        "SELECT name FROM sqlite_master WHERE type='table' ORDER BY name"
    )]
    schema = {}
    for table in tables:
        schema[table] = [dict(zip(
            ["cid", "name", "type", "notnull", "default", "pk"], row
        )) for row in con.execute(f'PRAGMA table_info("{table}")')]

    gene_cols = {x["name"] for x in schema.get("gene_table", [])}
    if "hgnc_symbol" not in gene_cols:
        raise RuntimeError("Exact CPDB database lacks gene_table.hgnc_symbol")
    genes = [r[0] for r in con.execute(
        "SELECT DISTINCT hgnc_symbol FROM gene_table "
        "WHERE hgnc_symbol IS NOT NULL AND TRIM(hgnc_symbol) <> '' "
        "ORDER BY hgnc_symbol"
    )]
    con.close()

    with (out / "cpdb_v2_hgnc_symbols.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["hgnc_symbol"])
        w.writerows([[x] for x in genes])
    digest = hashlib.sha256(db.read_bytes()).hexdigest().upper()
    manifest = {
        "database_path": str(db),
        "database_bytes": db.stat().st_size,
        "database_sha256": digest,
        "table_count": len(tables),
        "hgnc_symbol_count": len(genes),
        "schema": schema,
    }
    (out / "cpdb_v2_database_manifest.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps({k: manifest[k] for k in (
        "database_sha256", "table_count", "hgnc_symbol_count"
    )}, ensure_ascii=False))


if __name__ == "__main__":
    main()
