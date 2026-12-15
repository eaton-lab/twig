"""Interleave DIAMOND builds with a fixed database and explicit no-hit output."""

import argparse
import json
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from .simulate import _digest, _tsv


def _probe(root, other, count, explicit):
    data = json.loads((root / "experiment.json").read_text())
    cmd = data["command"]
    expected = set(data["names"])
    for key, flag in [("database_sha", "--db"), ("query_sha", "--query")]:
        if _digest(Path(cmd[cmd.index(flag) + 1])) != data[key]:
            raise ValueError("Replay input changed")
    binaries = [Path(cmd[0]), other]
    out = root / ("controls" if explicit else "matched")
    out.mkdir()
    for b in binaries:
        print(
            b,
            _digest(b),
            subprocess.check_output([b, "version"], text=True).strip(),
            flush=True,
        )

    def run(i):
        index = i % 2
        path = out / f"{i}.tsv"
        un = out / f"{i}.fa"
        args = cmd.copy()
        args[0] = str(binaries[index])
        args[args.index("--out") + 1] = str(path)
        proc = subprocess.run(
            args + (["--un", str(un)] if explicit else []),
            capture_output=True,
            text=True,
        )
        lines = path.read_text().splitlines() if path.exists() else []
        matched = {s.split()[0] for s in lines}
        unmatched = (
            {s[1:] for s in un.read_text().splitlines() if s.startswith(">")}
            if un.exists()
            else set()
        )
        absent = expected - (matched | unmatched)
        return dict(
            binary=index,
            run=i,
            rc=proc.returncode,
            stderr=proc.stderr.strip()[:160],
            rows=len(lines),
            lost_frame0=sum(
                n.endswith("_0") and key not in matched
                for key, n in data["names"].items()
            ),
            missing=len(absent) if explicit else None,
            overlap=len(matched & unmatched),
            sha256=_digest(path) if lines else "",
        )

    with ThreadPoolExecutor(4) as pool:
        records = list(pool.map(run, range(count * 2)))
    _tsv(out / "runs.tsv", records)
    print(
        Counter(
            (
                r["binary"],
                r["rc"],
                r["rows"],
                r["missing"],
                r["lost_frame0"],
                r["stderr"],
            )
            for r in records
        ),
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("other", type=Path)
    parser.add_argument("-n", type=int, default=60)
    parser.add_argument("--explicit", action="store_true")
    args = parser.parse_args()
    _probe(args.root, args.other, args.n, args.explicit)
