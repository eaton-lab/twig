"""Replay archived synthetic within-family DIAMOND searches outside Twig and SQLite."""

import argparse
import hashlib
import json
import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from twig.locus.annotation import _translate, _unique_fasta

from .simulate import _digest, _tsv


def _setup(root, folder, group, *, project=None):
    src = root / "prepared/orthogroups" / group / "input.cds.fa"
    folder.mkdir(parents=True)
    seqs = list(dict.fromkeys(seq for _, seq in _unique_fasta(src)))
    targets = list(dict.fromkeys(_translate(s).replace("*", "X") for s in seqs))
    queries = {}
    for i, s in enumerate(seqs):
        for frame in range(3):
            aa = _translate(s[frame:]).replace("*", "X")
            queries.setdefault(aa, f"{i}_{frame}")
    names = {hashlib.sha256(seq.encode()).hexdigest(): n for seq, n in queries.items()}
    fasta = folder / "family.fa"
    fasta.write_text("".join(f">{i}\n{s}\n" for i, s in enumerate(targets)))
    (folder / "queries.fa").write_text(
        "".join(f">{key}\n{seq}\n" for key, seq in zip(names, queries, strict=True))
    )
    binary = Path(sys.prefix) / "bin/diamond"
    db = folder / "family.dmnd"
    subprocess.run(
        [
            binary,
            "makedb",
            "--ignore-warnings",
            "--threads",
            "1",
            "--quiet",
            "--in",
            fasta,
            "--db",
            db,
        ],
        check=True,
    )
    runs = sorted(
        ((project or root / "standard") / "twig-pre" / group).glob(
            "*.provenance/*/events.jsonl"
        )
    )
    events = list(map(json.loads, runs[0].read_text().splitlines()))
    event = next(e for e in events if "blastp" in e.get("argv", []))
    if _digest(binary) != event["executable_sha256"]:
        raise ValueError("Different executable")
    cmd = event["argv"]
    cmd[cmd.index("--db") + 1] = str(db)
    cmd[cmd.index("--query") + 1] = str(folder / "queries.fa")
    return cmd, names


def _experiment(root, out, group, n):
    cmd, names = _setup(root, out, group)
    (out / "experiment.json").write_text(
        json.dumps(
            dict(
                command=cmd,
                names=names,
                query_sha=_digest(out / "queries.fa"),
                database_sha=_digest(out / "family.dmnd"),
            ),
            indent=2,
        )
    )
    records = []
    for mode, workers, flags in [
        ("serial", 1, []),
        ("parallel", 6, []),
        ("one_chunk", 6, ["--index-chunks", "1"]),
        ("isolated", 6, ["--tmpdir"]),
        ("query_index", 6, ["--algo", "1"]),
    ]:

        def run(i):
            path = out / f"{mode}-{i}.tsv"
            args = cmd.copy()
            args[args.index("--out") + 1] = str(path)
            if flags and flags[0] == "--algo":
                args[args.index("--algo") + 1] = flags[1]
            elif mode == "isolated":
                scratch = out / f"tmp-{i}"
                scratch.mkdir()
                args.extend(["--tmpdir", str(scratch)])
            else:
                args.extend(flags)
            proc = subprocess.run(args, capture_output=True, text=True)
            rows = []
            if path.exists():
                for row in path.read_text().splitlines():
                    key, suffix = row.split("\t", 1)
                    rows.append(names[key] + "\t" + suffix)
                path.write_text("".join(row + "\n" for row in rows))
            missing = sorted(
                set(q for q in names.values() if q.endswith("_0"))
                - {s.split("\t")[0] for s in rows}
            )
            return dict(
                mode=mode,
                run=i,
                rc=proc.returncode,
                error=proc.stderr.strip(),
                rows=len(rows),
                missing=",".join(missing),
                digest=hashlib.sha256("\n".join(sorted(rows)).encode()).hexdigest(),
            )

        with ThreadPoolExecutor(workers) as pool:
            new = list(pool.map(run, range(n)))
        records.extend(new)
        print(mode, Counter((r["rc"], r["rows"], r["error"]) for r in new), flush=True)
        _tsv(out / "trials.tsv", records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("group")
    parser.add_argument("-n", type=int, default=30)
    args = parser.parse_args()
    _experiment(args.root, args.output, args.group, args.n)
