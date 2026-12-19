"""Simulate branch-site selection before constructing any estimated alignment."""

import argparse
import json
from pathlib import Path

from twig.locus.annotation import _TABLE
from .simulate import SENSE, STEP, _digest, _rng, _tsv

# Three root children. The last two pairs in the second clade descend from a
# duplication before the two species diverge. Only the first clade is tested.
TREE = (
    ("Fore", (("F12", ("F1", "F2")), ("F34", ("F3", "F4")))),
    ("Dup", (("A12", ("A1", "A2")), ("B12", ("B1", "B2")))),
    ("Ref", ("R1", "R2")),
)
ASSEMBLY_MAP = {"A1": "D1", "A2": "D2", "B1": "D1", "B2": "D2"}
MODES = ("insertions", "paralog-insertions", "connected-insertions")
DESIGN = tuple(
    (regime, rep)
    for rep in range(16)
    for regime in ("control", "relaxed", "purifying", "positive")
)
# Both null strata have the same parameters. Replicate labels separate RNG streams.
PROFILES = {
    "control": (1, 0.08, 1.0),
    "purifying": (1, 0.08, 1.0),
    "relaxed": (0.2, 0.08**0.2, 1.0),
    "positive": (None, 0.08, 5.0),
}


def _tree(pair, foreground):
    if isinstance(pair, str):
        body = pair
    else:
        label, children = pair
        body = "(" + ",".join(_tree(c, foreground) for c in children) + ")" + label
    return body + ("{Test}" if foreground else "{Reference}")


def _write(path, rows):
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in sorted(rows.items())))


def _draw(
    seed,
    group,
    regime,
    rep,
    profiles=PROFILES,
    *,
    design=None,
    focal=None,
    challenge=None,
):
    """Simulate a two-class codon process with inherited, ordered site numbers."""
    if focal is not None and (design or not 51 <= focal[0] <= 88 or focal[1] < 1):
        raise ValueError("Use an internal focal insertion on the standard tree")
    if challenge is not None:
        allowed = {"unequal", "divergent", "adjacent"}
        if focal is None or challenge not in allowed:
            raise ValueError("A boundary challenge requires a focal insertion")
        if (challenge == "unequal" and rep % 2 == 0) or (
            challenge == "divergent" and rep % 2
        ):
            raise ValueError(
                "Unequal requires independent and divergent requires shared inserts"
            )
    rng = _rng(seed, "selection-v1", group)
    length = design["length"] if design else 132
    ancestral = rng.choices(SENSE, k=length)
    order = [(i, 0, 0) for i in range(length)]
    root = dict(zip(order, ancestral))
    rates = {}
    events = []
    rows = {}
    marker = 0
    k, low, high = profiles[regime]
    collision = rep % 2 == 1
    fragmented = rep % 4 >= 2
    # Use a separate stream so assignment of challenges never depends on
    # substitutions or observed alignment quality.
    settings = _rng(seed, "boundary-v1", group)
    branch = settings.choice(("F12", "F34"))
    extra = settings.randint(2, 4) if challenge == "unequal" else 0
    deletion = []
    if challenge == "adjacent":
        size = settings.randint(1, 3)
        first = focal[0] + settings.choice((1 - size, 1))
        deletion = list(range(first, first + size))

    def evolve(pair, parent, foreground):
        nonlocal marker
        label = pair if isinstance(pair, str) else pair[0]
        if design:
            foreground = label in design["test"]
        child = parent.copy()
        # Force an independent insertion at a shared breakpoint in the
        # challenge stratum. Other indels use independent internal breakpoints.
        if design:
            starts = (
                [rng.randrange(10, length - 10) for _ in range(length // 150 + 1)]
                if label in design["insert"]
                else []
            )
            if collision and label in design["collision"]:
                starts.append(length // 2)
        elif label in ("F12", "F34", "A12", "B12", "Ref"):
            starts = [rng.randrange(22, 50), rng.randrange(90, 117)]
            if focal is None and collision and label in ("F12", "F34"):
                starts.append(70)
        else:
            starts = []
        # The same tips carry the same number of extra codons under both
        # hypotheses. Only the ancestral event IDs distinguish the histories.
        if focal is not None:
            origins = ("F12", "F34") if collision else ("Fore",)
            if label in origins:
                starts.append(focal[0])
        if starts:
            for start in starts:
                marker += 1
                if focal is not None and start == focal[0]:
                    width = focal[1] + (extra if label == branch else 0)
                else:
                    width = (
                        4
                        if start == (length // 2 if design else 70)
                        else rng.randint(2, 7)
                    )
                for pos in range(width):
                    key = (start, marker, pos)
                    child[key] = rng.choice(SENSE)
                    order.append(key)
                events.append((label, start, marker, width))
        if rng.random() < 0.55:
            start = rng.randrange(15, length - 15 if design else 115)
            for j in range(start, start + rng.randint(1, 4)):
                if j not in deletion:
                    child.pop((j, 0, 0), None)
        if label == branch:
            for j in deletion:
                child.pop((j, 0, 0))
        duration = rng.uniform(0.31, 0.58)
        if design:
            duration *= design["scale"][label]
        rates[label] = duration
        for site, old in child.items():
            # Independent class per branch and site. Uniformization gives
            # symmetric single-base rates with a transition bias of two.
            # Scaling proposal intensity by max(1,omega) permits omega > 1.
            omega = (
                (low if foreground else 0.08)
                if rng.random() < 0.8
                else (high if foreground else 1.0)
            )
            rate = max(1.0, omega)
            t = duration
            # Speed up both synonymous and nonsynonymous changes in the two
            # daughter lineages while retaining the generator's selection class.
            if (
                challenge == "divergent"
                and label in ("F12", "F34")
                and site[0] == focal[0]
                and site[1]
            ):
                t *= 6
            while True:
                t -= rng.expovariate(rate)
                if t < 0:
                    break
                new = rng.choice(STEP[old])
                scale = 1 if _TABLE[old] == _TABLE[new] else omega
                if _TABLE[new] != "*" and rng.random() * rate < scale:
                    old = new
            child[site] = old
        if isinstance(pair, str):
            rows[label] = child
        else:
            for sub in pair[1]:
                evolve(sub, child, foreground)

    for node in design["tree"] if design else TREE:
        evolve(node, root, node[0] == "Fore")
    ends = {}
    if fragmented:
        for n in rng.sample(sorted(rows), len(rows) // 4 if design else 3):
            keys = sorted(rows[n])
            size = rng.randint(12, 32)
            side = rng.choice(("left", "right"))
            ends[n] = [side, size]
            for key in keys[:size] if side == "left" else keys[-size:]:
                del rows[n][key]
    # Original sites retain their original numbers, even after deletions.
    # Use ordered keys for the oracle and integer IDs for independent scoring.
    ids = {site: i for i, site in enumerate(order)}
    kept = [site for site in sorted(order) if any(site in row for row in rows.values())]
    oracle = {
        n: "".join(row.get(site, "---") for site in kept) for n, row in rows.items()
    }
    observed = {n: s.replace("-", "") for n, s in oracle.items()}
    truth = dict(
        group=group,
        seed=seed,
        regime=regime,
        rep=rep,
        k=k,
        omega_test=[low, high],
        omega_reference=[0.08, 1.0],
        weights=[0.8, 0.2],
        collision=collision,
        ends=ends,
        durations=rates,
        events=events,
        root_size=length,
        sites={n: [ids[j] for j in sorted(row)] for n, row in rows.items()},
        oracle_order=[ids[j] for j in kept],
    )
    if focal is not None:
        truth["focal"] = dict(
            breakpoint=focal[0],
            width=focal[1],
            origin="independent" if collision else "shared",
            sites=[ids[s] for s in order if s[0] == focal[0] and s[1] > 0],
        )
        if challenge:
            truth["focal"].update(
                challenge=challenge,
                branch=branch if extra or deletion else None,
                extra=extra,
                deleted=deletion,
                rate_multiplier=6 if challenge == "divergent" else 1,
            )
    return observed, oracle, truth


def _generate(root, seed, *, weak=False):
    profiles = dict(PROFILES)
    if weak:
        profiles.update(relaxed=(0.65, 0.08**0.65, 1.0), positive=(None, 0.08, 2.0))
    root.mkdir(parents=True, exist_ok=True)
    with (root / "panel.json").open("x") as f:
        json.dump(dict(seed=seed, design=DESIGN, profiles=profiles), f)
    tree = "(" + ",".join(_tree(c, c[0] == "Fore") for c in TREE) + ");\n"
    (root / "tree.nwk").write_text(tree)
    records = []
    for i, (regime, rep) in enumerate(DESIGN):
        g = f"S{i:03}"
        folder = root / g
        folder.mkdir()
        observed, oracle, truth = _draw(seed, g, regime, rep, profiles)
        _write(folder / "cds.fa", observed)
        _write(folder / "oracle.fa", oracle)
        (folder / "truth.json").write_text(json.dumps(truth))
        records.append(
            dict(
                group=g,
                regime=regime,
                rep=rep,
                oracle=_digest(folder / "oracle.fa"),
                source=_digest(folder / "cds.fa"),
                truth=_digest(folder / "truth.json"),
            )
        )
    _tsv(root / "sources.tsv", records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument(
        "--weak",
        action="store_true",
        help="Use K=0.65 and foreground positive class omega=2.",
    )
    args = parser.parse_args()
    _generate(args.root, args.seed, weak=args.weak)
