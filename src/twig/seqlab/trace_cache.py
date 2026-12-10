"""Reusable raw query tracebacks, pinned to the search executable, database and options."""

import hashlib
import json
import sqlite3
import zlib
from contextlib import closing

from twig.locus.annotation import _unique_fasta
from twig.utils import TwigError


def _digest(b):
    return hashlib.sha256(b).hexdigest()


def _cached_search(query, output, cache, signature, search):
    try:
        cache.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise sqlite3.OperationalError(str(exc)) from exc
    pin = _digest(json.dumps(signature, sort_keys=True).encode())
    records = dict(_unique_fasta(query))
    keys = {name: _digest(seq.encode()) for name, seq in records.items()}
    with closing(sqlite3.connect(cache / "raw-hsps.sqlite", timeout=90)) as db:
        db.execute(
            "CREATE TABLE IF NOT EXISTS hits (pin TEXT, seq TEXT, payload BLOB, checksum TEXT, PRIMARY KEY(pin,seq))"
        )
        rows, missing = {}, {}
        for name, key in keys.items():
            if key in rows or key in missing:
                continue
            hit = db.execute(
                "SELECT payload,checksum FROM hits WHERE pin=? AND seq=?", (pin, key)
            ).fetchone()
            if hit is None:
                missing[key] = records[name]
            else:
                try:
                    payload = zlib.decompress(hit[0])
                except zlib.error as exc:
                    raise sqlite3.DatabaseError(
                        f"Corrupt DIAMOND cache entry {key}"
                    ) from exc
                if _digest(payload) != hit[1]:
                    raise sqlite3.DatabaseError("Corrupt DIAMOND cache entry")
                rows[key] = payload.decode().splitlines()
        if missing:
            inp = output.with_suffix(".queries.fa")
            raw = output.with_suffix(".misses.tsv")
            with inp.open("w") as f:
                for key, seq in missing.items():
                    f.write(f">{key}\n{seq}\n")
                    rows[key] = []
            search(inp, raw)
            with raw.open() as f:
                for line in f:
                    key, suffix = line.rstrip("\n").split("\t", 1)
                    if key not in missing:
                        raise TwigError("DIAMOND returned an unknown cached query")
                    rows[key].append(suffix)
            with db:
                for key in missing:
                    payload = "\n".join(rows[key]).encode()
                    digest = _digest(payload)
                    inserted = db.execute(
                        "INSERT OR IGNORE INTO hits VALUES(?,?,?,?)",
                        (pin, key, zlib.compress(payload), digest),
                    )
                    # Races are harmless only if both workers observed the same hits.
                    if (
                        not inserted.rowcount
                        and db.execute(
                            "SELECT checksum FROM hits WHERE pin=? AND seq=?",
                            (pin, key),
                        ).fetchone()[0]
                        != digest
                    ):
                        raise TwigError(
                            f"Conflicting concurrent DIAMOND cache results for {key}"
                        )
        with output.open("w") as out:
            for name, key in keys.items():
                for suffix in rows[key]:
                    out.write(f"{name}\t{suffix}\n")
    return dict(
        unique_queries=len(set(keys.values())), computed=len(missing), database_pin=pin
    )
