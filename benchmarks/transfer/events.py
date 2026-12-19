"""Compare AleRax recipient branches and their surviving descendants with truth."""

import argparse
import json
import re
import tarfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

from .score import _read
from .simulate import _tsv


def _events(xml, ids):
    """Return unique recipient and descendant combinations for a single draw."""
    # Repeated transfer events on the same path get one vote per sampled tree.
    root = ET.fromstring(xml).find(".//{*}recGeneTree")
    for n in root.iter():
        n.tag = n.tag.split("}")[-1]
    # AleRax writes NULL for internal nodes and loss for absent lineages.
    # Unexpected aliases must fail even when every expected tip is present.
    seen = [n.text for n in root.iter("name") if n.text not in {"NULL", "loss"}]
    if sorted(seen) != sorted(ids):
        raise ValueError("Changed gene tree labels")
    results = set()
    for node in root.iter("clade"):
        for event in node.findall("eventsRec/transferBack"):
            dest = event.attrib["destinationSpecies"]
            leaves = tuple(
                sorted(ids[n.text] for n in node.iter("name") if n.text in ids)
            )
            if leaves:
                results.add((dest, leaves))
    return results


def _extract(out):
    profiles = {r["group"]: json.loads(r["ids"]) for r in _read(out / "key.tsv")}
    expected = {
        line[2:]
        for line in (out / "inputs/test.txt").read_text().splitlines()
        if line.startswith("- ")
    }
    counts = defaultdict(Counter)
    samples = defaultdict(set)
    with tarfile.open(out / "results.tar.gz", "r|gz") as tf:
        for member in tf:
            m = re.fullmatch(
                r"test/reconciliations/all/(G\d+)_sample_(\d+).xml", member.name
            )
            if not m:
                continue
            group, num = m.groups()
            if num in samples[group]:
                raise ValueError("Duplicate draw")
            samples[group].add(num)
            events = _events(tf.extractfile(member).read(), profiles[group])
            counts[group].update(events)
    if set(samples) != expected or any(
        {int(n) for n in s} != set(range(50)) for s in samples.values()
    ):
        raise ValueError("Missing sampled reconciliations")
    rows = [
        dict(group=g, recipient=d, descendants=",".join(ids), draws=n)
        for g in sorted(samples)
        for (d, ids), n in sorted(counts[g].items())
    ]
    _tsv(out / "events.tsv", rows)
    print(
        len(samples),
        "input trees",
        sum(map(len, samples.values())),
        "validated reconciliations",
    )


def _score(project, fresh, out):
    histories = {}
    targets = defaultdict(set)
    names = {}
    for p in (project, fresh):
        for h in _read(p / "data/truth/families.tsv"):
            if h["fold"] == "test":
                histories[h["family"]] = h
        for c in _read(p / "data/truth/copies.tsv"):
            names[c["protein"]] = c["assembly"] + "__" + c["gene"]
            if c["locus"] == "X":
                targets[c["family"]].add(names[c["protein"]])
    keys = {r["group"]: r for r in _read(out / "key.tsv")}
    calls = defaultdict(list)
    for r in _read(out / "events.tsv"):
        call = (
            int(r["draws"]),
            r["recipient"],
            {names[n] for n in r["descendants"].split(",")},
        )
        calls[r["group"]].append(call)
    panel = _read(project / "scores/panel.tsv")
    omitted = (
        {(r["method"], r["group"]) for r in _read(out / "omitted.tsv")}
        if (out / "omitted.tsv").exists()
        else set()
    )
    methods = defaultdict(list)
    for g, r in keys.items():
        fid = r["family"]
        if fid not in histories:
            continue
        method = r["method"]
        methods[method, fid].append(g)
    for r in panel:
        fid = r["families"]
        for method in ("standard", "guided"):
            old = method if r["guide"] == "1" else "standard"
            if (old, r["group"]) in omitted:
                continue
            (g,) = [g for g in methods[old, fid] if keys[g]["og"] == r["group"]]
            methods[method + "-workflow", fid].append(g)
    rows = []
    for (method, fid), groups in sorted(methods.items()):
        if method in ("standard", "guided"):
            continue
        if method.endswith("-workflow") and len(groups) != sum(
            r["families"] == fid for r in panel
        ):
            continue
        events = [e for g in groups for e in calls[g]]
        h = histories[fid]
        truth = targets[fid]
        focal = [
            e for e in events if e[1] in ("R1", "R2", "R3", "R4", "R12", "R34", "Anc18")
        ]
        exact = [n for n, d, tips in focal if tips == truth and d == h["recipient"]]
        copy = [n for n, d, tips in focal if tips == truth]
        other = [n for n, d, tips in focal if tips != truth or d != h["recipient"]]
        rows.append(
            dict(
                method=method,
                family=fid,
                scenario=h["scenario"],
                regime=h["regime"],
                positive=int(bool(truth)),
                recipient=h["recipient"] if truth else "",
                exact=max(exact, default=0),
                copy=max(copy, default=0),
                competing=max(other, default=0),
                strongest=max(focal, default=(0, "", []), key=lambda e: e[0])[1],
            )
        )
    _tsv(out / "calls.tsv", rows)
    summary = []
    for method in sorted({r["method"] for r in rows}):
        for scenario in ["all"] + sorted({r["scenario"] for r in rows}):
            subset = [
                r
                for r in rows
                if r["method"] == method
                and (scenario == "all" or r["scenario"] == scenario)
            ]
            for threshold in (26, 40, 48):
                pos = [r for r in subset if r["positive"]]
                neg = [r for r in subset if not r["positive"]]
                summary.append(
                    dict(
                        method=method,
                        scenario=scenario,
                        min_draws=threshold,
                        positive=len(pos),
                        negative=len(neg),
                        exact=sum(r["exact"] >= threshold for r in pos),
                        copy=sum(r["copy"] >= threshold for r in pos),
                        competing=sum(r["competing"] >= threshold for r in pos),
                        false_alarm=sum(r["competing"] >= threshold for r in neg),
                    )
                )
    _tsv(out / "summary.tsv", summary)


def _controls(stress, out):
    histories = {r["family"]: r for r in _read(stress / "truth/histories.tsv")}
    calls = defaultdict(list)
    for r in _read(out / "events.tsv"):
        if r["recipient"] in ("R1", "R2", "R3", "R4", "R12", "R34", "Anc18"):
            calls[r["group"]].append(int(r["draws"]))
    rows = []
    for r in _read(out / "key.tsv"):
        history = histories[r["family"]]
        rows.append(
            dict(
                family=r["family"],
                method=r["method"],
                level=history["level"],
                mosaic=history["mosaic"],
                discordant=history["discordant"],
                peak=max(calls[r["group"]], default=0),
            )
        )
    _tsv(out / "controls.tsv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "fresh", "out"):
        p.add_argument(name, type=Path)
    p.add_argument("--stress", type=Path)
    a = p.parse_args()
    _extract(a.out)
    if a.stress:
        _controls(a.stress, a.out)
    else:
        _score(a.project, a.fresh, a.out)
