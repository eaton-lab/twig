"""Competitive, local RNA evidence for a change in transcript copy affinity."""

import gzip
import hashlib
import subprocess
from collections import Counter, defaultdict
from contextlib import contextmanager
from itertools import zip_longest

from twig.locus.rna_mask import _candidate, _span
from twig.utils import TwigError
from twig.utils.legacy import DictReader

_SEED = 13
# These thresholds flag gross disagreement at a seed-derived offset. They are
# deliberately separate from the four diagnostic bases used to call a path.
_PHRED = 20
_MAX_WEAK_MIXED = 1
_FLANK = 40
_MIN_CONTEXT = 16
_MIN_MISMATCHES = 4
_MIN_IDENTITY = 0.90
_RC = bytes.maketrans(b"ACGT", b"TGCA")


def _context_policy():
    """Record the flank thresholds alongside each completed RNA run."""
    return dict(
        flank_bp=_FLANK,
        minimum_compared=_MIN_CONTEXT,
        minimum_mismatches=_MIN_MISMATCHES,
        minimum_identity=_MIN_IDENTITY,
        minimum_phred=_PHRED,
        max_weak_mixed=_MAX_WEAK_MIXED,
    )


def _libraries(path, samples):
    """Resolve paths once. Reject reused mates, including symlinks and hard links."""
    result = defaultdict(dict)
    seen = set()
    with path.open(newline="") as stream:
        rows = DictReader(stream, delimiter="\t")
        fields = ["assembly", "library", "r1", "r2"]
        if sorted(rows.fieldnames or []) != sorted(fields):
            raise TwigError("RNA libraries require assembly, library, r1, r2 columns")
        for row in rows:
            if None in row or not all(
                row[k] and row[k] == row[k].strip() for k in fields
            ):
                raise TwigError(f"Invalid RNA library row {rows.line_num}")
            assembly, name = row["assembly"], row["library"]
            if assembly not in samples or name in result[assembly]:
                raise TwigError(
                    f"Unknown sample or repeated RNA library: {assembly} {name}"
                )
            mates = []
            for k in ("r1", "r2"):
                mate = (path.parent / row[k]).resolve()
                if not mate.is_file():
                    raise TwigError(f"Missing RNA FASTQ: {mate}")
                stat = mate.stat()
                identity = (stat.st_dev, stat.st_ino)
                if identity in seen:
                    raise TwigError(f"Reused RNA FASTQ: {mate}")
                seen.add(identity)
                mates.append(mate)
            result[assembly][name] = mates
    if not result:
        raise TwigError("Empty RNA library manifest")
    return dict(result)


def _align_panel(seqs, timeout):
    """Map diagnostic sites in the intact parent independently of either child."""
    # Use ordinal identifiers to avoid truncation, normalization or name collisions.
    fasta = "".join(f">{i}\n{seq}\n" for i, seq in enumerate(seqs.values()))
    try:
        proc = subprocess.run(
            ["mafft", "--quiet", "--thread", "1", "--retree", "1", "-"],
            input=fasta,
            text=True,
            capture_output=True,
            check=True,
            timeout=timeout,
        )
    except (OSError, subprocess.SubprocessError) as exc:
        raise TwigError(
            f"RNA marker alignment failed. Check MAFFT and --timeout. {exc}"
        ) from exc
    records = {}
    for block in proc.stdout.split(">")[1:]:
        name, *lines = block.splitlines()
        records[name] = "".join(lines).upper()
    panel = {pid: records.get(str(i), "") for i, pid in enumerate(seqs)}
    if len(set(map(len, panel.values()))) != 1 or any(
        s.replace("-", "") != seqs[p].upper() for p, s in panel.items()
    ):
        raise TwigError("RNA marker alignment changed the parent sequence roster")
    return panel


def _consensus(panel, voters, col):
    """Each sample contributes at most one unambiguous vote per copy."""
    votes = Counter()
    for ids in voters.values():
        bases = {panel[p][col] for p in ids} - {"-", "N"}
        if len(bases) == 1:
            votes[bases.pop()] += 1
    for base, count in votes.items():
        if base in "ACGT" and count >= 3 and count >= 0.8 * sum(votes.values()):
            return base
    return None


def _collapse_alternatives(panel, pid, windows):
    """Count an identical full CDS once while retaining its eligible aliases."""
    groups = defaultdict(list)
    for p in sorted(windows.keys() - {pid}):
        cds = panel[p].replace("-", "")
        # Identical masked bases need not represent the same underlying allele.
        if not set(cds) - set("ACGT"):
            groups[cds].append(p)
    aliases = {}
    for ids in groups.values():
        if len(ids) > 1:
            aliases[ids[0]] = ids[1:]
            for p in ids[1:]:
                del windows[p]
    return aliases


def _flanks(panel, coords, sites):
    """Build contiguous reference contexts outward from each inner marker."""
    result = []
    for anchor, step in ((sites[1], -1), (sites[2], 1)):
        templates = set()
        col = coords[anchor]
        for seq in panel.values():
            if seq[col] not in "ACGT":
                continue
            # Ungap each homolog independently. A panel indel must not turn
            # into a run of mismatches in a correctly placed read.
            flank = seq[:col][::-1] if step < 0 else seq[col + 1 :]
            templates.add(flank.replace("-", "")[:_FLANK].encode())
        result.append((anchor, step, sorted(templates)))
    return result


def _case(panel, labels, samples, pid, finding, alternatives, *, mask=False):
    """Identify flanking markers and project local competing paths onto query bases."""
    query = panel[pid]
    coords = [i for i, c in enumerate(query) if c != "-"]
    left, right = finding["left"], finding["right"]
    center = (left["end"] + right["start"] - 1) // 2
    voters = {side["copy"]: defaultdict(list) for side in (left, right)}
    for p, label in labels.items():
        if label in voters and samples[p] != samples[pid]:
            voters[label][samples[p]].append(p)
    # Bound the search around the proposed switch. Positions are in ungapped
    # query coordinates even when another transcript is partial or has indels.
    diagnostics = []
    hits = [[], []]
    for i in range(max(0, center - 110), min(len(coords), center + 110)):
        col = coords[i]
        bases = tuple(_consensus(panel, group, col) for group in voters.values())
        if None in bases or bases[0] == bases[1]:
            continue
        if mask:
            diagnostics.append((i, bases))
        side = int(i >= center)
        if query[col] == bases[side]:
            hits[side].append((i, bases))
    if min(map(len, hits)) < 2:
        return None
    markers = hits[0][-2:] + hits[1][:2]
    sites = tuple(i for i, b in markers)
    alleles = [bytes("".join(b[j] for i, b in markers), "ascii") for j in range(2)]
    # A third copy sharing a control haplotype makes the apparent control
    # ambiguous. Exclude those tests rather than crediting either assignment.
    competitors = {
        *alleles,
        alleles[0][:2] + alleles[1][2:],
        alleles[1][:2] + alleles[0][2:],
    }
    for p, label in labels.items():
        if (
            label
            and label not in voters
            and bytes("".join(panel[p][coords[i]] for i in sites), "ascii")
            in competitors
        ):
            return None
    # Exact evidence must extend through the local junction, even when
    # diagnostics cluster within a few adjacent bases.
    start, stop = max(0, sites[0] - 8), min(len(coords), sites[-1] + 9)
    windows = {}
    own = alleles[int(labels[pid] == right["copy"])]
    for p in [pid, *alternatives]:
        span = panel[p][coords[start] : coords[stop - 1] + 1].replace("-", "")
        if (
            len(span) != stop - start
            or set(span) - set("ACGT")
            or any(panel[p][c] == "-" for c in coords[start:stop])
        ):
            continue
        if (
            p == pid
            or bytes("".join(panel[p][coords[i]] for i in sites), "ascii") == own
        ):
            windows[p] = span.encode()
    if pid not in windows:
        return None
    # Index actual peer sequences, including partial competitors and variants.
    # Repetitive seeds with multiple offsets cannot anchor a read.
    seeds = {}
    for s in set(panel.values()):
        for i in range(max(0, start - 85), min(len(coords) - _SEED + 1, stop + 85)):
            a, b = coords[i], coords[i + _SEED - 1]
            word = s[a : b + 1].replace("-", "")
            if len(word) != _SEED or "N" in word or len(set(word)) < 3:
                continue
            key = word.encode()
            if seeds.setdefault(key, i) != i:
                seeds[key] = None
    aliases = _collapse_alternatives(panel, pid, windows)
    candidate = None
    if mask:
        assigned = int(labels[pid] == right["copy"])
        candidate = _candidate(
            query.replace("-", ""), diagnostics, assigned, (right, left)[assigned]
        )
    return dict(
        mask=candidate,
        sites=sites,
        start=start,
        alleles=alleles,
        windows=windows,
        equivalent_alternatives=aliases,
        flanks=_flanks(panel, coords, sites),
        seeds={w: i for w, i in seeds.items() if i is not None},
    )


class _DigestReader:
    """Hash bytes as consumed so that compressed archives need only one read."""

    def __init__(self, stream):
        self.stream = stream
        self.digest = hashlib.sha256()

    def read(self, n=-1):
        data = self.stream.read(n)
        self.digest.update(data)
        return data

    def readline(self):
        data = self.stream.readline()
        self.digest.update(data)
        return data


@contextmanager
def _fastq(path):
    with path.open("rb") as stream:
        raw = _DigestReader(stream)
        if stream.peek(2)[:2] == b"\x1f\x8b":
            with gzip.GzipFile(fileobj=raw, mode="rb") as reader:
                yield reader, raw.digest
        else:
            yield raw, raw.digest


def _reads(stream, mate):
    """Require ordinary four-line Phred+33 FASTQ in synchronized mate order."""
    while header := stream.readline():
        parts = header.rstrip().split()
        seq = stream.readline().rstrip(b"\r\n").upper()
        plus = stream.readline()
        qual = stream.readline().rstrip(b"\r\n")
        if (
            not header.startswith(b"@")
            or not seq
            or not plus.startswith(b"+")
            or len(seq) != len(qual)
            or min(qual) < 33
            or max(qual) > 126
            or seq.strip(b"ACGTN")
        ):
            raise TwigError("Malformed or truncated RNA FASTQ record")
        key = parts[0][1:]
        if key.endswith((b"/1", b"/2")):
            if key[-1:] != mate:
                raise TwigError("RNA FASTQ mate order disagrees with read name")
            key = key[:-2]
        if not key or (
            len(parts) > 1
            and parts[1].startswith((b"1:", b"2:"))
            and parts[1][:1] != mate
        ):
            raise TwigError("Missing or incorrect RNA FASTQ mate identifier")
        yield key, seq, qual


def _map_pair(pair, index):
    """Vote for unique ungapped offsets with spaced seeds, in both orientations."""
    hits = defaultdict(Counter)
    for m, (_, seq, qual) in enumerate(pair):
        for strand, read in ((1, seq), (-1, seq.translate(_RC)[::-1])):
            for i in range(0, len(seq) - _SEED + 1, 8):
                for pid, pos in index.get(read[i : i + _SEED], ()):
                    hits[pid][m, strand, pos - i] += 1
    for pid, votes in hits.items():
        mapped = []
        for m, (_, seq, qual) in enumerate(pair):
            best = Counter(
                {(d, x): v for (mate, d, x), v in votes.items() if mate == m}
            ).most_common(2)
            if not best or best[0][1] < 3:
                continue
            if len(best) > 1 and best[0][1] == best[1][1]:
                break
            (strand, start), _ = best[0]
            if strand < 0:
                seq, qual = seq.translate(_RC)[::-1], qual[::-1]
            mapped.append((strand, start, seq, qual))
        else:
            if len(mapped) == 2:
                (d, a, _, _), (e, b, s, _) = sorted(mapped, reverse=True)
                if d != 1 or e != -1 or not 50 <= b + len(s) - a <= 750:
                    continue
            if mapped:
                yield pid, mapped


def _observe(case, mapped):
    """Phase two high-quality diagnostic bases per arm on the same fragment."""
    sites = case["sites"]
    calls = []
    for i in sites:
        bases = {
            s[i - x]
            for _, x, s, q in mapped
            if 0 <= i - x < len(s) and q[i - x] >= 33 + _PHRED and s[i - x] != 78
        }
        if len(bases) != 1:
            return []
        calls.append(bases.pop())
    labels = ""
    for start in (0, 2):
        for name, allele in zip("LR", case["alleles"]):
            if bytes(calls[start : start + 2]) == allele[start : start + 2]:
                labels += name
    if len(labels) != 2:
        return []
    supported = [labels]
    for p, word in case["windows"].items():
        if any(
            0 <= case["start"] - x
            and s[case["start"] - x : case["start"] - x + len(word)] == word
            and all(q[i - x] >= 33 + _PHRED for i in sites)
            for _, x, s, q in mapped
        ):
            supported.append(p)
    return supported


def _weak_context(case, mapped):
    """Flag a marker-bearing mate that fits no homolog at the proposed offset.

    Both arms can choose their best homolog independently so a real switch
    need not already exist in the transcript panel. Sparse flanks are neutral.
    """
    for anchor, step, templates in case["flanks"]:
        for _, offset, seq, qual in mapped:
            i = anchor - offset
            if not 0 <= i < len(seq) or qual[i] < 33 + _PHRED or seq[i] == 78:
                continue
            bases = []
            for j in range(_FLANK):
                x = i + step * (j + 1)
                if not 0 <= x < len(seq):
                    break
                if (
                    offset + x not in case["sites"]
                    and qual[x] >= 33 + _PHRED
                    and seq[x] != 78
                ):
                    bases.append((j, seq[x]))
            if len(bases) < _MIN_CONTEXT:
                continue
            comparable = False
            for template in templates:
                n = bad = 0
                for j, base in bases:
                    if j < len(template) and template[j] in b"ACGT":
                        n += 1
                        bad += template[j] != base
                if n < _MIN_CONTEXT:
                    continue
                comparable = True
                if bad < _MIN_MISMATCHES or (n - bad) / n >= _MIN_IDENTITY:
                    break
            else:
                if comparable:
                    return True
    return False


def _scan(task):
    """Stream each pair once against all nominated junctions for one sample."""
    assembly, libraries, cases = task
    index = defaultdict(list)
    for pid, case in cases.items():
        for word, i in case["seeds"].items():
            index[word].append((pid, i))
    output = []
    for library, (r1, r2) in libraries.items():
        counts = Counter()
        weak = Counter()
        starts = defaultdict(set)
        spans = Counter()
        span_starts = defaultdict(lambda: defaultdict(set))
        n = 0
        try:
            with _fastq(r1) as (one, d1), _fastq(r2) as (two, d2):
                for n, pair in enumerate(
                    zip_longest(_reads(one, b"1"), _reads(two, b"2")), 1
                ):
                    if None in pair or pair[0][0] != pair[1][0]:
                        raise TwigError(f"Unpaired RNA reads in {library} at pair {n}")
                    for pid, mapped in _map_pair(pair, index):
                        observed = _observe(cases[pid], mapped)
                        if not observed:
                            continue
                        # Apply the same test to controls and mixed paths. A
                        # continuous exact window is direct junction evidence.
                        if len(observed) == 1 and _weak_context(cases[pid], mapped):
                            weak[pid, observed[0]] += 1
                            continue
                        fragment = tuple(sorted((d, x) for d, x, _, _ in mapped))
                        for key in observed:
                            counts[pid, key] += 1
                            starts[pid, key].add(fragment)
                        # Do not let masking evidence alter the original
                        # linkage test, weak-context veto or isoform ranking.
                        mask = cases[pid].get("mask")
                        if mask and mask.get("path") == observed[0]:
                            hap = _span(mask, mapped, _PHRED)
                            if hap:
                                spans[pid] += 1
                                span_starts[pid][hap].add(fragment)
        except (OSError, EOFError) as exc:
            raise TwigError(
                f"Cannot read RNA library {assembly}/{library}: {exc}"
            ) from exc
        if not n:
            raise TwigError(f"Empty RNA library {assembly}/{library}")
        for pid, case in cases.items():
            values = {
                key: counts[pid, key]
                for key in ("LL", "RR", "LR", "RL", *case["windows"])
            }
            output.append(
                dict(
                    assembly=assembly,
                    library=library,
                    protein_id=pid,
                    pairs=n,
                    r1=str(r1),
                    r2=str(r2),
                    r1_sha256=d1.hexdigest(),
                    r2_sha256=d2.hexdigest(),
                    counts=values,
                    mask_spans=spans[pid],
                    mask_starts=len(set().union(*span_starts[pid].values())),
                    mask_haplotypes={h: len(v) for h, v in span_starts[pid].items()},
                    weak_links={
                        path: weak[pid, path] for path in ("LL", "RR", "LR", "RL")
                    },
                    starts={key: len(starts[pid, key]) for key in values},
                )
            )
    return output
