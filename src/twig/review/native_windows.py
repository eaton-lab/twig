"""Collect oriented focal flanks and neighboring coding models for cross-contig ties."""

import gzip
from collections import defaultdict
from pathlib import Path

from twig.hgt.neighborhood import _genes
from twig.locus.annotation import _open, _translate
from twig.seqlab.isoform_map import _attributes

from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

COMP = str.maketrans("ACGTRYMKSWBDHVN", "TGCAYRKMSWVHDBN")


def _orient(seq, strand):
    return seq if strand == "+" else seq.translate(COMP)[::-1]


def _windows(path, windows):
    # Clip at real contig ends; seek no offsets in compressed source FASTAs.
    intervals = defaultdict(list)
    for key, (contig, lo, hi) in windows.items():
        intervals[contig].append((key, lo, hi))
    chunks = defaultdict(list)
    lengths = {}
    with path.open("rb") as handle:
        zipped = handle.read(2) == b"\x1f\x8b"
    with gzip.open(path, "rb") if zipped else path.open("rb") as stream:
        contig = None
        pos = 0
        active = []
        for line in stream:
            if line.startswith(b">"):
                if active:
                    lengths[contig] = pos
                contig = line[1:].split(None, 1)[0].decode()
                active = intervals.get(contig, [])
                pos = 0
            elif active:
                seq = line.strip()
                end = pos + len(seq)
                for key, lo, hi in active:
                    if lo < end and hi > pos:
                        chunks[key].append(seq[max(0, lo - pos) : hi - pos])
                pos = end
        if active:
            lengths[contig] = pos
    if intervals.keys() - lengths.keys():
        raise TwigError(
            f"Native FASTA lacks contigs: {sorted(intervals.keys()-lengths.keys())}"
        )
    result = {k: b"".join(chunks[k]).decode().upper() for k in windows}
    for k, (c, s, e) in windows.items():
        if len(result[k]) != max(0, min(e, lengths[c]) - max(0, s)):
            raise TwigError(f"Incomplete native window for {k}")
    return result, lengths


def _collect(pins, pairs):
    """Extract all requested neighborhoods in one pass through this sample FASTA."""
    files = {k: Path(pins[k]["path"]) for k in ("genome", "gff")}
    for k, p in files.items():
        if digest_file(p) != pins[k]["sha256"]:
            raise TwigError(f"Native {k} differs from prepare receipt: {p}")
    genes = _genes(files["gff"])
    neighborhoods = {}
    chosen = {}
    for row in pairs:
        for side in ("a", "b"):
            key = (row["contig_" + side], row["gene_" + side])
            if key in neighborhoods:
                continue
            ordered = sorted(genes[key[0]])
            matches = [i for i, g in enumerate(ordered) if g.id == key[1]]
            if len(matches) != 1:
                continue
            i = matches[0]
            focal = ordered[i]
            if focal.strand not in ("+", "-"):
                continue
            direction = 1 if focal.strand == "+" else -1
            neighborhood = {}
            for offset in range(-3, 4):
                j = i + direction * offset
                if 0 <= j < len(ordered):
                    g = ordered[j]
                    neighborhood[offset] = g
                    chosen[g.contig, g.id] = g
            neighborhoods[key] = neighborhood
    tx = defaultdict(set)
    cds = defaultdict(list)
    notes = {}
    chromosomes = {}
    wanted = {c for c, g in chosen}
    with _open(files["gff"]) as stream:
        for line in stream:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            f = line.rstrip().split("\t", 8)
            if len(f) != 9 or f[0] not in wanted:
                continue
            attr = _attributes(f[8])
            t = f[2].lower()
            if t in ("region", "chromosome") and attr.get("chromosome"):
                chromosomes[f[0]] = attr["chromosome"]
            if t in ("region", "chromosome") and attr.get("Note", attr.get("note")):
                notes[f[0]] = attr.get("Note", attr.get("note"))
            parents = attr.get("Parent", "").split(",")
            if "rna" in t or t == "transcript":
                for gene in parents:
                    if (f[0], gene) in chosen:
                        tx[f[0], gene].add(attr.get("ID", ""))
            elif t == "cds":
                for model in parents:
                    cds[f[0], model].append((int(f[3]) - 1, int(f[4]), f[6], f[7]))
    windows = {
        key: (
            g.contig,
            g.start - 1 - (20000 if key in neighborhoods else 0),
            g.end + (20000 if key in neighborhoods else 0),
        )
        for key, g in chosen.items()
    }
    seqs, lens = _windows(files["genome"], windows)
    data = {}
    for k, g in chosen.items():
        seq = seqs[k]
        lo = max(0, windows[k][1])
        off = g.start - 1 - lo
        if g.end > lens[g.contig]:
            raise TwigError(f"GFF feature outside native FASTA: {k}")
        records = []
        for t in sorted(tx[k]):
            exons = sorted(set(cds[g.contig, t]))
            if not exons or any(
                s < g.start - 1
                or e > g.end
                or st != g.strand
                or ph not in ("0", "1", "2")
                for s, e, st, ph in exons
            ):
                continue
            nt = _orient(
                "".join(seq[s - lo : e - lo] for s, e, st, ph in exons), g.strand
            )
            phase = int((exons[0] if g.strand == "+" else exons[-1])[3])
            aa = _translate(nt[phase:]).rstrip("*")
            if len(aa) >= 30 and "*" not in aa:
                records.append((len(aa), t, aa))
        best = max(records, default=(0, "", ""))
        data[k] = dict(
            gene=g.id,
            contig=g.contig,
            start=g.start,
            end=g.end,
            strand=g.strand,
            model=best[1],
            aa=best[2],
        )
        if k in neighborhoods:
            flanks = [seq[:off], seq[g.end - lo :]]
            if g.strand == "-":
                flanks = flanks[::-1]
            data[k].update(
                up=_orient(flanks[0], g.strand),
                down=_orient(flanks[1], g.strand),
                contig_len=lens[g.contig],
                chromosome=chromosomes.get(g.contig, ""),
                contig_note=notes.get(g.contig, ""),
            )
    return {
        key: {off: data[(g.contig, g.id)] for off, g in nearby.items()}
        for key, nearby in neighborhoods.items()
    }
