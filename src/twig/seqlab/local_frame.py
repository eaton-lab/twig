"""Opt-in local frame checks and fixed-backbone CDS placement."""

from collections import Counter, defaultdict
from statistics import median

import numpy as np

from twig.locus.annotation import _translate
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


def _local_plan(msa, records, plan, method, *, traceback_mb=0):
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
        key = min(votes, key=lambda k: (-votes[k], k))
        anchor = anchors[key]
        p["anchor"] = key
        if (len(anchor) + 1) * (len(dna) + 3) > cell_limit:
            p.update(route="macse", local_reason="traceback_limit")
            continue
        path = _pair(anchor, dna, frames)
        evidence = _support(path, anchor)
        p["local_frame"] = evidence
        short = len(dna) < 0.6 * 3 * typical
        if method == "independent" and evidence["paired"] < min(12, len(dna) // 3):
            p.update(route="macse", local_reason="insufficient_pairs")
        elif method == "independent":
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


def _merge_paths(projected, paths):
    """Overlay independent paths and share only identical insertions at the same boundary."""
    width = len(next(iter(projected.values()))) // 3
    inserts = defaultdict(lambda: defaultdict(set))
    placed = {}
    for name, (key, path) in sorted(paths.items()):
        row = projected[key]
        positions = [i for i in range(width) if row[3 * i : 3 * i + 3] != "---"]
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
    slots = [
        (3 * i, s, ids)
        for i in sorted(inserts)
        for s, ids in sorted(inserts[i].items())
    ]
    if (3 * width + sum(len(s) for _, s, _ in slots)) * (
        len(projected) + len(paths)
    ) > 250_000_000:
        raise TwigError(
            "Independent placement exceeds 250 million aligned bases. Retry with MACSE."
        )
    out = {}
    for n, seq in (projected | placed).items():
        cursor = 0
        chunks = []
        for pos, s, ids in slots:
            chunks.extend([seq[cursor:pos], s if n in ids else "-" * len(s)])
            cursor = pos
        out[n] = "".join(chunks) + seq[cursor:]
    return out
