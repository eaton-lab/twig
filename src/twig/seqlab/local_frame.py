"""Opt-in local frame checks and fixed-backbone CDS placement."""

from collections import Counter, defaultdict
from statistics import median

import numpy as np

from twig.locus.annotation import _translate
from twig.seqlab.calibration_reuse import _cached_operation
from twig.utils import TwigError

# Traceback uses one byte per cell. Oversize and unanchored comparisons
# stay on MACSE instead of silently using an approximate band.
_MAX_CELLS = 32_000_000


def _words(protein):
    return {
        protein[i : i + 4]
        for i in range(len(protein) - 3)
        if len(set(protein[i : i + 4])) > 1 and not set(protein[i : i + 4]) & {"*", "X"}
    }


def _pair(anchor, dna, frames):
    """Align a query CDS to a protein, allowing partial codons and affine gaps."""
    # Columns end at a query nucleotide offset. Any complete triplet can
    # match an anchor residue, even between compensating frame changes.
    n = len(dna)
    total = ((n + 3) // 3) * 3
    aa = np.full(total, b"?", dtype="S1")
    for offset, seq in enumerate(frames):
        aa[3 + offset : n + 1 : 3] = np.frombuffer(seq.encode(), dtype="S1")
    scores = {}
    for residue in set(anchor):
        group = next(
            (g for g in ("ILVM", "FYWH", "KR", "DE", "NQ", "ST", "AG") if residue in g),
            residue,
        )
        sub = np.full(total, -3, dtype=np.int32)
        for x in group:
            sub[aa == x.encode()] = 1
        sub[aa == residue.encode()] = 5
        sub[aa == b"X"] = 0
        scores[residue] = sub

    # Terminal deletions from the anchor are free for partial transcripts.
    # Penalize every query base, including flanking insertions. The three
    # running maxima below compute affine insertion scores in each frame.
    off = np.arange(total, dtype=np.int32)
    steps = off // 3
    prev = -steps - 8 * (steps > 0) - 12 * (off % 3 != 0)
    prev = prev.astype(np.int32)
    deletion = np.full(total, -(10**8), dtype=np.int32)
    trace = np.zeros((len(anchor) + 1, total), dtype=np.uint8)
    options = np.full((4, total), -(10**8), dtype=np.int32)
    best = -(10**8)
    end = 0
    for i, residue in enumerate(anchor, 1):
        # Codes 0..3 consume an anchor residue. A high bit marks a
        # continuing deletion, allowing traceback through a suboptimal cell.
        extend = deletion - 1
        deletion = np.maximum(prev - 9, extend)
        options[0, 3:] = prev[:-3] + scores[residue][3:]
        options[1] = deletion
        options[2, 2:] = prev[:-2] - 12
        options[3, 1:] = prev[:-1] - 12
        base = np.maximum.reduce(options[:4])
        base[0] = 0
        # A one- or two-base insertion consumes no anchor residue.
        choice = trace[i]
        for k in (1, 2, 3):
            choice[options[k] == base] = k
        choice[options[0] == base] = 0
        base_choice = choice.copy()
        curr = base.copy()
        for k in (1, 2):
            v = base[:-k] - 12
            better = v > curr[k:]
            curr[k:][better] = v[better]
            choice[k:][better] = 3 + k
        # A partial insertion traces back to 'base', which can differ
        # from the winning path in that cell. Store both choices.
        choice |= base_choice << 3
        prefix = np.maximum.accumulate((curr + steps).reshape(-1, 3), axis=0).ravel()
        ins = prefix[:-3] - 8 - steps[3:]
        better = ins > curr[3:]
        choice[3:][better] = (choice[3:][better] & 0xF8) | 6
        choice[3:] |= (prefix[3:] > curr[3:] + steps[3:]).astype(np.uint8) << 6
        choice[extend > prev - 9] |= 128
        curr[3:] = np.maximum(curr[3:], ins)
        if curr[n] > best:
            best, end = int(curr[n]), i
        prev = curr

    i, j = end, n
    path = []
    state = "normal"
    while i and j:
        code = int(trace[i, j])
        if state == "insertion":
            # At the prefix maximum, recover the best non-whole-insertion
            # path, including a partial insertion ending at this offset.
            if code & 64:
                path.append((None, dna[j - 3 : j]))
                j -= 3
                continue
            state = "normal"
        op = code & 7
        if state == "base":
            op = (code >> 3) & 3
        if state == "deletion":
            op = 1
        state = "normal"
        if op == 1:
            if code & 128:
                state = "deletion"
            i -= 1
        elif op in (4, 5, 6):
            size = op - 3
            path.append((None, dna[j - size : j].ljust(3, "!")))
            j -= size
            state = "insertion" if op == 6 else "base"
        else:
            size = {0: 3, 2: 2, 3: 1}[op]
            path.append((i - 1, dna[j - size : j].ljust(3, "!")))
            j -= size
            i -= 1
    while j > 0:
        size = min(3, j)
        path.append((None, dna[j - size : j].ljust(3, "!")))
        j -= size
    path.reverse()
    if "".join(c for _, c in path).replace("!", "") != dna:
        raise TwigError("Invalid local frame traceback")
    return path


def _support(path, anchor):
    """Measure continuous local similarity without counting unaligned tails as matches."""
    match = [i is not None and _translate(codon) == anchor[i] for i, codon in path]
    window = min(len(match), 18)
    hits = sum(match[:window])
    minimum = hits
    for i in range(window, len(match)):
        hits += match[i] - match[i - window]
        minimum = min(minimum, hits)
    return dict(
        identity=sum(match) / len(match),
        minimum_window_identity=minimum / window,
        partial_codons=sum("!" in codon for _, codon in path),
        paired=sum(i is not None for i, _ in path),
    )


def _local_plan(msa, records, plan, method, *, traceback_mb=0, consensus_samples=None):
    """Use only the original unflagged backbone for both screening and placement."""
    cell_limit = traceback_mb * 1_000_000 if traceback_mb else _MAX_CELLS
    index = defaultdict(list)
    anchors = {}
    for n in sorted(msa):
        anchors[n] = _translate(records[n])
        for key in _words(anchors[n]):
            index[key].append(n)
    typical = median(map(len, anchors.values()))
    paths = {}
    for name, p in plan.items():
        if name in msa:
            continue
        dna = records[name]
        frames = [_translate(dna[k:]) for k in range(3)]
        votes = Counter()
        for word in set().union(*(_words(aa) for aa in frames)):
            votes.update(index.get(word, ()))
        if not votes or max(votes.values()) < 3:
            p.update(route="macse", local_reason="insufficient_anchor_words")
            continue
        if consensus_samples is not None:
            from twig.seqlab.anchor_consensus import _compare

            trial = p["anchor_comparison"] = {}
            consensus = _compare(
                msa,
                anchors,
                votes,
                dna,
                frames,
                consensus_samples,
                name,
                cell_limit,
                _pair,
                trial,
            )
            if consensus is None:
                p.update(route="macse", local_reason=trial["decision"])
            else:
                p.update(route="independent", local_reason="anchor_consensus")
                # An ordered tuple identifies the original backbone columns
                # even if MACSE inserts additional columns before this merge.
                paths[name] = (tuple(msa), consensus)
            continue
        key = min(votes, key=lambda k: (-votes[k], k))
        anchor = anchors[key]
        p["anchor"] = key
        if (len(anchor) + 1) * (len(dna) + 3) > cell_limit:
            p.update(route="macse", local_reason="traceback_limit")
            continue
        path = _cached_operation(
            "local_frame", (anchor, dna), lambda: _pair(anchor, dna, frames)
        )
        evidence = _support(path, anchor)
        p["local_frame"] = evidence
        short = len(dna) < 0.6 * 3 * typical
        if method == "independent-local" and evidence["paired"] < min(
            12, len(dna) // 3
        ):
            p.update(route="macse", local_reason="insufficient_pairs")
        elif method == "independent-local":
            p.update(route="independent", local_reason="fixed_anchor")
            paths[name] = (key, path)
        elif p["route"] == "macse":
            p["local_reason"] = "protected_or_strong_shift"
        elif evidence["partial_codons"]:
            p.update(route="macse", local_reason="partial_codons")
        elif (
            evidence["paired"] < 25
            or evidence["identity"] < 0.70
            or evidence["minimum_window_identity"] < 0.5
        ):
            p.update(route="macse", local_reason="weak_local_support")
        elif method == "guarded" and short:
            p.update(route="macse", local_reason="short_fragment")
        else:
            p["local_reason"] = "continuous"
    return paths


def _clusters(variants):
    """Group candidates conservatively, without chaining through weak matches."""
    groups = []
    for seq in sorted(variants, key=lambda s: (-len(s), s)):
        # Short, interrupted or ambiguous inserts keep their original block.
        aa = _translate(seq) if len(seq) >= 24 and set(seq) <= set("ACGT") else ""
        words = _words(aa) if "*" not in aa else set()
        if len(words) >= 3:
            for representative, group in groups:
                if len(seq) * 2 < len(group[0]):
                    continue
                shared = len(words & representative)
                if shared >= max(3, 0.35 * len(words)):
                    group.append(seq)
                    break
            else:
                groups.append((words, [seq]))
        else:
            yield [seq]
    for _, group in groups:
        yield group


def _local_blocks(group, work):
    """Project validated local homology through the original codons."""
    from twig.seqlab.protein_alignment import _project, _protein_msa

    proteins = {s: _translate(s) for s in group}
    msa = (
        proteins
        if len(set(proteins.values())) == 1
        else _protein_msa(proteins, work, fast=True)
    )
    # Vet overlap against the same central sequence that selected the group.
    # Revert a weak cluster as a unit to avoid ambiguous all-gap columns.
    anchor = msa[group[0]]
    for seq in group[1:]:
        paired = identical = 0
        for a, b in zip(anchor, msa[seq], strict=True):
            if a != "-" and b != "-":
                paired += 1
                identical += a == b
        if paired < 0.8 * len(proteins[seq]) or identical < 0.70 * paired:
            return None
    return _project({s: s for s in group}, msa)


def _slots(inserts, work, report):
    """Yield blocks at their original boundaries, in deterministic order."""
    for pos, variants in sorted(inserts.items()):
        if work is None or len(variants) == 1:
            for seq in sorted(variants):
                yield 3 * pos, len(seq), dict.fromkeys(variants[seq], seq)
            continue
        slots = {}
        for group in _clusters(variants):
            if len(group) > 1:
                blocks = _local_blocks(group, work)
                width = len(blocks[group[0]]) if blocks else None
                if report is not None:
                    report.append(
                        dict(
                            boundary_nt=3 * pos,
                            variants=len(group),
                            copies=sorted(n for s in group for n in variants[s]),
                            separate_nt=sum(map(len, group)),
                            aligned_nt=width,
                            outcome="aligned"
                            if blocks
                            else "insufficient_overlap_or_identity",
                        )
                    )
                if blocks:
                    slots[min(group)] = (
                        width,
                        {n: blocks[s] for s in group for n in variants[s]},
                    )
                    continue
            for s in group:
                slots[s] = (len(s), dict.fromkeys(variants[s], s))
        # Preserve the old ordering for every unmerged block.
        for seq in sorted(slots):
            yield 3 * pos, *slots[seq]


def _check_paths(paths, plan, flags):
    """Defer conflicting or weak independent placements to the existing MACSE pass."""
    from twig.seqlab.frame_audit import _markers

    for name, (_, path) in list(paths.items()):
        item = plan[name]
        evidence = item["local_frame"]
        # Under the checked policy a one-anchor partial codon should not
        # overrule intact frame evidence or erase a strong competing frame.
        partial = evidence["partial_codons"] > 0
        competing = "alternative_frame_hit" in flags[name]
        if "user_designated_uncertain" in flags[name] or item["defects"]:
            reason = "protected_copy"
        elif (partial and not competing) or (
            competing and not item["weak_competition"] and not partial
        ):
            reason = "frame_conflict"
        elif evidence["paired"] * 2 < len(path) or evidence["identity"] < 0.40:
            reason = "weak_anchor"
        else:
            continue
        # Keep proposed disruptions on the input CDS axis before discarding
        # this path. A later placement may move or erase a partial codon.
        proposed = "".join(codon for _, codon in path)
        evidence["proposed_markers"] = [
            dict(offset=offset, missing=missing)
            for offset, missing in _markers(proposed)
        ]
        item.update(route="macse", local_reason=reason)
        del paths[name]


def _merge_paths(projected, paths, *, local_work=None, report=None, private=None):
    """Overlay independent paths, optionally realigning insertions at shared boundaries."""
    width = len(next(iter(projected.values()))) // 3
    inserts = defaultdict(lambda: defaultdict(set))
    placed = {}
    axes = {}
    for name, (key, path) in sorted(paths.items()):
        if key not in axes:
            ids = key if isinstance(key, tuple) else (key,)
            axes[key] = [
                i
                for i in range(width)
                if any(projected[k][3 * i : 3 * i + 3] != "---" for k in ids)
            ]
        positions = axes[key]
        codons = ["---"] * width
        # Insertions are attached to the next occupied anchor column.
        # Never infer homology by left-justifying unrelated insertion strings.
        pending = []
        previous = -1
        for i, codon in path:
            if i is None:
                pending.append(codon)
                continue
            if not 0 <= i < len(positions):
                raise TwigError("Local placement exceeds anchor length")
            pos = positions[i]
            if pos <= previous:
                raise TwigError("Out-of-order local placement")
            if pending:
                inserts[pos]["".join(pending)].add(name)
                pending = []
            codons[pos] = codon
            previous = pos
        if pending:
            inserts[previous + 1]["".join(pending)].add(name)
        placed[name] = "".join(codons)
    raw_slots = _slots(inserts, local_work, report)
    if private is not None:
        from twig.seqlab.private_insertions import _compact_slots

        raw_slots = _compact_slots(raw_slots, private)
    slots = list(raw_slots)
    if (3 * width + sum(size for _, size, _ in slots)) * (
        len(projected) + len(paths)
    ) > 250_000_000:
        raise TwigError(
            "Independent placement exceeds 250 million aligned bases. Retry with MACSE."
        )
    out = {}
    for n, seq in (projected | placed).items():
        cursor = 0
        chunks = []
        for pos, size, rows in slots:
            chunks.extend([seq[cursor:pos], rows[n] if n in rows else "-" * size])
            cursor = pos
        out[n] = "".join(chunks) + seq[cursor:]
    return out
