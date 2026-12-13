"""Experimental protein placement for uncertain CDSs with intact reading frames."""

import shutil
from collections import defaultdict
from itertools import zip_longest
from statistics import median
from time import perf_counter

from twig.locus.annotation import _translate, _unique_fasta
from twig.utils import TwigError
from twig.utils.provenance import run_command


def _frame_scores(row):
    """Compare the strongest shifted hit against three independent in-frame peers."""
    own = row.get("biological_taxon") or row.get("taxon")
    primary = defaultdict(float)
    shifted = 0.0
    peers = row.get("peers", [])
    refs = row.get("reference_hits", [])
    for hits in (peers, refs):
        if not isinstance(hits, list):
            return 0, 0
        for hit in hits:
            if (
                not isinstance(hit, list)
                or len(hit) != 4
                or not isinstance(hit[0], str)
                or type(hit[2]) is not int
                or hit[2] not in (0, 1, 2)
                or type(hit[3]) not in (int, float)
                or not 0 < hit[3] < float("inf")
            ):
                return 0, 0
    for taxon, _, frame, score in peers:
        if frame:
            shifted = max(shifted, score)
        elif taxon and taxon != own:
            primary[taxon] = max(primary[taxon], score)
    for _, _, frame, score in refs:
        if frame:
            shifted = max(shifted, score)
    third = sorted(primary.values(), reverse=True)[2] if len(primary) >= 3 else 0
    return third, shifted


def _plan(records, flags, rows, method):
    """Keep explicit uncertainty, coding defects and competing frames on MACSE."""
    lengths = [len(s) for n, s in records.items() if not flags[n]]
    middle = median(lengths) if lengths else 0
    plan = {}
    for n, s in records.items():
        aa = _translate(s)
        defects = []
        if len(s) % 3:
            defects.append("partial_codon")
        if "*" in aa[:-1]:
            defects.append("internal_stop")
        if set(s) - set("ACGT"):
            defects.append("ambiguous")
        if not aa.rstrip("*"):
            defects.append("empty_protein")
        reasons = flags[n]
        competing = "alternative_frame_hit" in reasons
        # Standard hybrid placement must also accept legacy evidence without
        # numeric per-peer scores. Missing scores never qualify a shortcut.
        third, shifted = _frame_scores(rows.get(n, {}))
        weak = competing and 0 < shifted <= 0.2 * third
        # A short alternative HSP can reflect a different paralog. Never use
        # this heuristic to overrule explicit coding damage or user designations.
        locked = bool(
            defects
            or set(reasons)
            & {"user_designated_uncertain", "partial_terminal_codon", "internal_stop"}
        )
        if not reasons:
            route = "backbone"
        elif (
            method == "macse"
            or locked
            or (
                competing
                and not (
                    method in {"adaptive-evidence", "local-frame", "guarded"} and weak
                )
            )
        ):
            route = "macse"
        else:
            route = "addfragments" if len(s) < 0.6 * middle else "add"
        plan[n] = dict(
            route=route,
            defects=defects,
            third_peer=third,
            shifted=shifted,
            weak_competition=weak,
        )
    return plan


def _extend(msa, additions, route, work):
    """Accept only profiles with unchanged original columns and complete queries."""
    from twig.seqlab.align_cds import _write_fasta_records

    binary = shutil.which("mafft")
    if not binary:
        raise TwigError("Adaptive enrichment needs mafft on PATH")
    names = list(msa) + list(additions)
    start = len(msa)
    base = _write_fasta_records(
        [(str(i), s) for i, s in enumerate(msa.values())], work / f"{route}.base.fa"
    )
    incoming = _write_fasta_records(
        [(str(i), s) for i, s in enumerate(additions.values(), start)],
        work / f"{route}.query.fa",
    )
    proc = run_command(
        [
            binary,
            "--quiet",
            "--amino",
            "--thread",
            "1",
            f"--{route}",
            str(incoming),
            str(base),
        ],
        capture_output=True,
        text=True,
    )
    if proc.returncode:
        raise TwigError(f"MAFFT --{route} failed: {proc.stderr[-500:]}")
    path = work / f"{route}.result.fa"
    path.write_text(proc.stdout)
    out = dict(_unique_fasta(path))
    if (
        set(out) != {str(i) for i in range(len(names))}
        or len({len(s) for s in out.values()}) != 1
    ):
        raise TwigError(f"Invalid MAFFT --{route} output identifiers or widths")
    result = {name: out[str(i)].upper() for i, name in enumerate(names)}
    # Strip only columns inserted across ALL old rows. Ungapped equality
    # alone would miss realignment of an intact backbone relative to its peers.
    old = tuple(msa.values())
    new = tuple(result[n] for n in msa)
    preserved = (col for col in zip(*new) if any(c != "-" for c in col))

    if any(a != b for a, b in zip_longest(zip(*old), preserved)):
        raise TwigError(f"MAFFT --{route} changed existing backbone columns")
    if any(result[n].replace("-", "") != seq for n, seq in additions.items()):
        raise TwigError(f"MAFFT --{route} changed submitted residues")
    return result


def _place(msa, records, plan, work, timings):
    """Add intact uncertain rows only after the original backbone passes its checks."""
    for route in ("add", "addfragments"):
        group = {
            n: _translate(records[n]).removesuffix("*")
            for n, p in plan.items()
            if p["route"] == route
        }
        if group:
            start = perf_counter()
            msa = _extend(msa, group, route, work)
            timings[route] = perf_counter() - start
    return msa
