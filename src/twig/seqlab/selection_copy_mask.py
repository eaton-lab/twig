"""Conservative per-copy sensitivity masks on an immutable phylogeny alignment."""

from collections import Counter, defaultdict

from twig.locus.annotation import _TABLE, _unique_fasta
from twig.seqlab.alignment_identity import _sample_assembly
from twig.seqlab.local_post import _MAX_CELLS, _MAX_COPIES, _runs
from twig.seqlab.selection_guard import _gap_distance, _ordinal_columns, _reversed_msa
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, digest_file

_RADIUS = 4
_MAX_RUN = 11


def _votes(placements, samples):
    """Give each assembly one vote and abstain when its callable copies disagree."""
    by_assembly = defaultdict(set)
    for name, column in placements.items():
        by_assembly[samples[name]].add(column)
    votes = Counter(next(iter(v)) for v in by_assembly.values() if len(v) == 1)
    total = sum(votes.values())
    if total < 3:
        return None
    winner, count = votes.most_common(1)[0]
    if 2 * count <= total:
        return None
    return winner, count, total


def _screen(rows, samples, *, indels_only=False):
    """Restrict short, discordant placements to the requested alignment context."""
    widths = {len(row) for row in rows.values()}
    if (
        len(widths) != 1
        or 0 in widths
        or next(iter(widths)) % 3
        or rows.keys() != samples.keys()
    ):
        raise TwigError(
            "Expected a rectangular codon matrix with a assembly for each copy"
        )
    width = widths.pop() // 3
    audit = dict(
        status="unassessed",
        radius=_RADIUS,
        max_run=_MAX_RUN,
        columns=width,
        copies=len(rows),
        masked=0,
        changes=[],
        abstentions={},
    )
    if indels_only:
        audit["indels_only"] = True
    if len(rows) > _MAX_COPIES or len(rows) * width > _MAX_CELLS:
        return dict(audit, reason="size_limit")
    # Replace disruptions with a single unknown residue for the comparison only.
    # Its ordinal must survive projection, but it can neither vote nor be masked.
    clean = {}
    bounds = {}
    for n, row in sorted(rows.items()):
        codons = [row[i : i + 3].upper() for i in range(0, len(row), 3)]
        calls = [i for i, c in enumerate(codons) if c in _TABLE and _TABLE[c] != "*"]
        if not calls:
            continue
        bounds[n] = calls[0], calls[-1], len(calls)
        clean[n] = "".join(
            c if c == "---" or (c in _TABLE and _TABLE[c] != "*") else "NNN"
            for c in codons
        )
    if len({samples[n] for n in clean}) < 3:
        return dict(audit, reason="insufficient_samples")
    gaps = _gap_distance(clean)
    alt = _reversed_msa(clean, fast=True)
    placements = _ordinal_columns(clean, alt)
    proposals = defaultdict(dict)
    skipped = Counter()
    for i, column in enumerate(placements):
        calls = {
            n: j for n, j in column.items() if clean[n][3 * i : 3 * i + 3] != "NNN"
        }
        if len(set(calls.values())) <= 1:
            continue
        verdict = _votes(calls, samples)
        if verdict is None:
            skipped["no_consensus_columns"] += 1
            continue
        winner, count, total = verdict
        for n, j in calls.items():
            if j == winner:
                continue
            left, right, _ = bounds[n]
            end = min(i - left, right - i) < _RADIUS
            # width + 1 means no internal gap, even for very short alignments.
            indel = gaps[i + 1] <= min(_RADIUS, width)
            # Restrict proposals before the per-copy and run-length safeguards.
            if not (indel or (end and not indels_only)):
                skipped["outside_context_cells"] += 1
                continue
            proposals[n][i] = dict(
                copy=n,
                codon=i + 1,
                alternate=j + 1,
                consensus=winner + 1,
                support=count,
                voters=total,
                near_end=end,
                near_gap=indel,
            )
    for n, sites in sorted(proposals.items()):
        # Long rearrangements and badly damaged fragments need separate review.
        if 4 * len(sites) > bounds[n][2]:
            skipped["extensive_cells"] += len(sites)
            continue
        for lo, hi in _runs(sites):
            if hi - lo + 1 > _MAX_RUN:
                skipped["long_run_cells"] += hi - lo + 1
                continue
            audit["changes"].extend(sites[i] for i in range(lo - 1, hi))
    return dict(
        audit,
        status="masked" if audit["changes"] else "unchanged",
        masked=len(audit["changes"]),
        abstentions=dict(skipped),
    )


def _write_copy_mask(post, policy):
    """Write a coordinate-preserving selection pair and bind it to the primary FASTAs."""
    files = {kind: post.with_suffix(f".{kind}.fa") for kind in ("nt", "aa")}
    headers = {}
    data = {}
    for kind, path in files.items():
        records = list(_unique_fasta(path))
        headers[kind] = {h.split()[0]: h for h, _ in records}
        data[kind] = {h.split()[0]: s for h, s in records}
    nt, aa = data["nt"], data["aa"]
    if nt.keys() != aa.keys() or any(len(nt[n]) != 3 * len(aa[n]) for n in nt):
        raise TwigError("Selection mask needs matching NT and AA products")
    samples = {n: _sample_assembly(n, policy) for n in nt}
    audit = _screen(nt, samples, indels_only=policy.get("indels_only", False))
    masked = defaultdict(set)
    for item in audit["changes"]:
        masked[item["copy"]].add(item["codon"] - 1)
    audit.update(
        method="reverse-mafft-copy-mask-v1",
        samples=samples,
        coordinates="one-based phylogeny codons",
        source_sha256={k: digest_file(v) for k, v in files.items()},
        output_sha256={},
    )
    for kind, token in (("nt", "NNN"), ("aa", "X")):
        out = post.parent / f"selection.{kind}.fa"
        with out.open("x") as stream:
            for n, sequence in data[kind].items():
                seq = list(sequence)
                for i in masked[n]:
                    seq[i * len(token) : (i + 1) * len(token)] = token
                stream.write(f">{headers[kind][n]}\n{''.join(seq)}\n")
        audit["output_sha256"][kind] = digest_file(out)
    _atomic_json(post.parent / "selection.copy-mask.json", audit)
    return audit
