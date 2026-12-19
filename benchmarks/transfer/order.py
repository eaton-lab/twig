"""Test domain-order conflicts on synthetic controls without additional gene gains."""

import argparse
import json
from bisect import bisect_left
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from twig.locus.annotation import _translate
from twig.seqlab.align_cds import _write_fasta_records
from twig.seqlab.protein_alignment import _protein_msa

from .history import SAMPLES
from .placement import _fasta
from .score import _read
from .simulate import _tsv


def _collinear(left, right):
    """Longest common subsequence length for two paths of unique ancestral sites."""
    order = {s: i for i, s in enumerate(right)}
    if len(order) != len(right) or len(set(left)) != len(left):
        raise ValueError("Site IDs must be unique per copy")
    # Common sites in a linear alignment must occur in increasing order.
    ends = []
    for s in left:
        if s not in order:
            continue
        n = order[s]
        k = bisect_left(ends, n)
        if k == len(ends):
            ends.append(n)
        else:
            ends[k] = n
    return len(ends)


def _test(job):
    out, seq, sites, group, target = job
    rows = []
    for mode in ("control", "reordered"):
        d = out / group / mode
        d.mkdir(parents=True)
        data = seq.copy()
        paths = sites.copy()
        if mode == "reordered":
            # Move the first ancestral block behind the second, with no
            # change to any within-block sequence, length or residue identity.
            ids = sites[target]
            i = next(j for j, k in enumerate(ids) if k >= 100000)
            data[target] = seq[target][3 * i :] + seq[target][: 3 * i]
            paths[target] = ids[i:] + ids[:i]
        _write_fasta_records(list(data.items()), d / "cds.fa")
        (d / "paths.json").write_text(json.dumps(paths))
        msa = _protein_msa({t: _translate(s) for t, s in data.items()}, d)
        columns = {}
        for t, s in msa.items():
            coords = [j for j, c in enumerate(s) if c != "-"]
            columns[t] = dict(zip(paths[t], coords, strict=True))
        total = correct = possible = 0
        for t in data:
            if t == target:
                continue
            common = columns[t].keys() & columns[target].keys()
            total += len(common)
            correct += sum(columns[t][k] == columns[target][k] for k in common)
            possible += _collinear(paths[t], paths[target])
        if not 0 <= correct <= possible <= total or not total:
            raise ValueError("Invalid collinearity bound")
        rows.append(
            dict(
                group=group,
                assembly=target,
                mode=mode,
                shared=total,
                retained=correct,
                upper=possible,
                recall=correct / total,
                upper_fraction=possible / total,
            )
        )
    return rows


def _order(data, out):
    out.mkdir(parents=True)
    cds = {t: _fasta(data / f"inputs/{t}.cds") for t in SAMPLES}
    paths = json.loads((data / "truth/sites.json").read_text())
    jobs = []
    for row in _read(data / "truth/histories.tsv"):
        if int(row["mosaic"]):
            continue
        g = row["family"]
        seq = {t: cds[t][g + ".1"] for t in SAMPLES}
        sites = {t: paths[t + "__" + g + ".1"] for t in SAMPLES}
        jobs.append((out, seq, sites, g, "R" + str(len(jobs) % 4 + 1)))
    with ThreadPoolExecutor(3) as pool:
        result = [r for batch in pool.map(_test, jobs) for r in batch]
    _tsv(out / "scores.tsv", result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    _order(args.data, args.out)
