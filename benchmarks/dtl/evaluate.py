"""Run AleRax v1.5 fixed-rate evaluations on blind held-out family manifests."""

import csv
import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

BASE = (0.025, 0.065, 0.015)
SHIFT = (0.075, 0.16, 0.015)
R = {"R1", "R2", "R3", "R4", "R12", "R34", "Anc18"}
BINARY = os.environ.get(
    "ALERAX",
    "/mnt/data0/deren/parasitic-plant-hgt/software/AleRax-v1.5.0/build/bin/alerax",
)


def _read(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _rates(p):
    return {
        r["species"]: tuple(map(float, (r["D"], r["L"], r["T"])))
        for r in _read(p / "model_parameters/per_species_rates.tsv")
    }


def _command(panel, output, draws, seed):
    return [
        "nice",
        "-n",
        "14",
        "mpirun",
        "--bind-to",
        "none",
        "-np",
        "4",
        BINARY,
        "-s",
        "species.nwk",
        "-f",
        panel + ".txt",
        "-r",
        "UndatedDTL",
        "--species-tree-search",
        "SKIP",
        "--origination",
        "ROOT",
        "--min-covered-species",
        "3",
        "--gene-tree-rooting",
        "UNIFORM",
        "--model-parametrization",
        "clades.txt",
        "--transfer-constraint",
        "PARENTS",
        "--seed",
        str(seed),
        "-g",
        str(draws),
        "--fix-rates",
        "--d",
        str(BASE[0]),
        "--l",
        str(BASE[1]),
        "--t",
        str(BASE[2]),
        "-p",
        str(output),
    ]


def _run(cmd, log):
    with log.open("w") as out:
        print(shlex.join(cmd), file=out, flush=True)
        subprocess.run(
            cmd,
            env={**os.environ, "OMP_NUM_THREADS": "1"},
            stdout=out,
            stderr=subprocess.STDOUT,
            check=True,
        )


def _vector(label):
    if "oracle" not in label:
        fit = Path("fit") / label
        rates = _rates(fit)
        vec = (fit / "checkpoint" / (label.split("-")[0] + "G00001.txt")).read_text()
        return rates, vec
    # Derive the internal branch ordering from a two-class checkpoint. Verify
    # the resulting *named* branch rates after every fixed-parameter evaluation.
    fit = Path("fit/H1-100-C")
    order = _rates(fit)
    raw = (fit / "checkpoint/H1G00001.txt").read_text().split()
    rates = {
        k: SHIFT if label.startswith(("H", "L")) and k in R else BASE for k in order
    }
    if label.startswith("L"):
        rates = {k: (d, loss, 0.0015) for k, (d, loss, _) in rates.items()}
    values = []
    for i in range(2, len(raw), 3):
        triplet = tuple(map(float, raw[i : i + 3]))
        if triplet not in {order["R1"], order["D1"]} or order["R1"] == order["D1"]:
            raise ValueError("Unknown branch order")
        values.extend(rates["R1" if triplet == order["R1"] else "D1"])
    return rates, "3 31\n" + " ".join(map(str, values)) + "\n"


def _events(data, tips):
    # Check tip aliases even for negative draws. RecPhyloXML nests losses
    # under transferBack. Only descendants observed at tips identify a copy.
    root = ET.fromstring(data).find(".//{*}recGeneTree")
    for node in root.iter():
        node.tag = node.tag.split("}")[-1]
    labels = [n.text for n in root.iter("name") if n.text not in {"NULL", "loss"}]
    if sorted(labels) != tips:
        raise ValueError("Changed tip aliases")
    events = set()
    for node in root.iter("clade"):
        for e in node.find("eventsRec"):
            if e.tag == "transferBack":
                retained = sorted(n.text for n in node.iter("name") if n.text in tips)
                if retained:
                    events.add((e.attrib["destinationSpecies"], ",".join(retained)))
    return events


def _evaluate(panel, label, draws=100, seed=123):
    target = Path("scores")
    target.mkdir(exist_ok=True)
    tag = panel + "." + label
    out = target / (tag + ".json")
    if out.exists():
        raise FileExistsError(out)
    base = Path("template-" + panel)
    if label == "init":
        _run(_command(panel, base, 0, seed), target / (tag + ".log"))
        return
    start = time.monotonic()
    expected, vector = _vector(label)
    with tempfile.TemporaryDirectory(dir=os.getenv("SCRATCH", "/dev/shm")) as folder:
        work = Path(folder) / "test"
        for d in ["ccps", "species_trees", "checkpoint"]:
            shutil.copytree(base / d, work / d)
        check = work / "checkpoint"
        main = check / "mainCheckpoint.txt"
        lines = main.read_text().splitlines()
        if (
            lines[1] != "7"
            or lines[2:]
            != (
                Path("fit/H1-100-C/checkpoint/mainCheckpoint.txt")
                .read_text()
                .splitlines()[2:]
            )
        ):
            raise ValueError("Unexpected AleRax checkpoint or species tree")
        # v1.5.0 accepts only scalar starting rates. Resume fixed-rate
        # scoring at stage 5, before evaluation and reconciliation sampling.
        lines[1] = "5"
        main.write_text("\n".join(lines) + "\n")
        families = (check / "fams.txt").read_text().splitlines()
        if set(families) != {
            x[2:]
            for x in Path(panel + ".txt").read_text().splitlines()
            if x.startswith("- ")
        }:
            raise ValueError("Held-out panel changed")
        for g in families:
            (check / (g + ".txt")).write_text(vector)
        # Only relocate the scratch output, set draw count and sampling seed.
        args = check / "args.txt"
        old = _command(panel, base, 0, 123)
        cmd = _command(panel, work, draws, seed)
        original = " ".join(old[old.index(BINARY) :])
        if args.read_text().splitlines()[-1] != original:
            raise ValueError("Incompatible evaluation template")
        args.write_text(
            args.read_text().replace(original, " ".join(cmd[cmd.index(BINARY) :]))
        )
        _run(cmd, target / (tag + ".log"))
        rates = _rates(work)
        if rates != expected:
            raise ValueError((rates, expected))
        likes = _read(work / "per_fam_likelihoods.tsv")
        if {r["family"] for r in likes} != set(families):
            raise ValueError("Incomplete likelihoods")
        scores = {}
        path = work / "reconciliations/all"
        for g in families:
            tips = sorted(
                x.split()[0] for x in Path(f"trees/{g}.link").read_text().splitlines()
            )
            calls = Counter()
            for i in range(draws):
                calls.update(_events((path / f"{g}_sample_{i}.xml").read_bytes(), tips))
            scores[g] = [[s, k, n] for (s, k), n in sorted(calls.items())]
        result = dict(
            panel=panel,
            label=label,
            draws=draws,
            seed=seed,
            seconds=time.monotonic() - start,
            rates=rates,
            likelihoods=likes,
            calls=scores,
        )
        tmp = out.with_suffix(".tmp")
        tmp.write_text(json.dumps(result))
        tmp.replace(out)


if __name__ == "__main__":
    _evaluate(*sys.argv[1:3], *map(int, sys.argv[3:]))
