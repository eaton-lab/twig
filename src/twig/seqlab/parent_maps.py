"""Check isoform parent maps for transcriptome samples in twig ingest.

A transcriptome assembly usually keeps several isoforms per gene. Twig needs
a parent map (for example from Corset clusters) to know which predicted
proteins are alternative isoforms of one locus. Ingest:

* validates an ``assembler_parent_map`` (protein_id, parent_id TSV) or a
  Corset ``corset_clusters`` file (transcript, cluster; no header), and turns
  the latter into a parent map in ``derived/``;
* warns when a transcriptome without a map appears to keep isoforms, using
  assembler naming rules or, when names say nothing, near-identical proteins.
"""

from __future__ import annotations

import csv
import hashlib
import re
from collections import Counter, defaultdict
from pathlib import Path

from twig.locus.annotation import _annotation, _fasta, _open
from twig.utils.exceptions import TwigError
from twig.utils.legacy import DictReader

# Built-in transcript naming rules. Each captures the assembler gene.
NAMING_RULES = {
    "Trinity": re.compile(r"(?P<gene>TRINITY_[A-Za-z0-9]+_c\d+_g\d+)_i\d+"),
    "rnaSPAdes": re.compile(r"NODE_\d+_length_\d+_cov_[\d.]+_(?P<gene>g\d+)_i\d+"),
    "Oases": re.compile(r"(?P<gene>Locus_\d+)_Transcript_\d+(?:/\d+.*)?"),
    "EvidentialGene": re.compile(r"(?P<gene>[A-Za-z][A-Za-z0-9_]*EVm\d+)t\d+"),
}
# ORF suffixes added by TransDecoder and similar predictors.
_ORF_SUFFIX = re.compile(r"\.p\d+$|\|m\.\d+$|_orf\d+$")
# Share of assembler genes, or of proteins, above which isoforms look retained.
WARN_FRACTION = 0.05
# Ends compared by the name-free check, in residues.
_END = 30
# A rule must explain this share of transcripts before ingest trusts it.
_RULE_COVERAGE = 0.5
# Below this share of known transcripts in a clusters file, it is the wrong file.
_CLUSTER_OVERLAP = 0.5

REPORT_FIELDS = (
    "assembly",
    "map_source",
    "proteins",
    "with_parent",
    "without_parent",
    "parents",
    "naming_rule",
    "assembler_genes",
    "genes_with_isoforms",
    "genes_split_by_parent",
    "near_copy_proteins",
    "status",
)


def _proteins(pep: Path) -> dict:
    """Read protein IDs and sequences."""
    return {header.split()[0]: sequence for header, sequence in _fasta(pep, True)}


def _transcripts_of(proteins, gff: Path | None) -> dict:
    """Map each protein to its source transcript.

    A transcript-coordinate GFF places each ORF on its transcript, so the
    model's seqid is the transcript. Without a GFF, drop the ORF suffix.
    """
    source = {}
    if gff:
        for model_id, model in _annotation(gff).items():
            if not model["features"]:
                continue
            contig = model["features"][0]["contig"]
            for alias in {
                model_id,
                *(model["attributes"].get(k, "") for k in ("ID", "Name")),
            }:  # noqa: E501
                if alias in proteins:
                    source[alias] = contig
    for protein in proteins:
        source.setdefault(protein, _ORF_SUFFIX.sub("", protein))
    return source


def _genes(transcripts, pattern=None):
    """Pick the naming rule that explains most transcripts and group by gene."""
    rules = {"custom": pattern} if pattern else NAMING_RULES
    best, best_hits = None, {}
    for name, rule in rules.items():
        hits = {}
        for transcript in set(transcripts):
            if match := rule.fullmatch(transcript):
                hits[transcript] = match["gene"]
        if len(hits) > len(best_hits):
            best, best_hits = name, hits
    if not transcripts or len(best_hits) < _RULE_COVERAGE * len(set(transcripts)):
        return None, {}
    return best, best_hits


def _near_copies(proteins) -> int:
    """Count proteins identical to, or sharing a full start or end with, another.

    Alternative isoforms of one gene usually share an exact N- or C-terminal
    stretch; unrelated proteins almost never share 30 identical residues at
    the same end. Hashing ends keeps this linear in the number of proteins.
    """
    keys = defaultdict(set)
    for protein, sequence in proteins.items():
        sequence = sequence.upper().rstrip("*")
        keys["seq", hashlib.sha1(sequence.encode()).digest()].add(protein)
        if len(sequence) >= 2 * _END:
            keys["head", sequence[:_END]].add(protein)
            keys["tail", sequence[-_END:]].add(protein)
    return len({p for members in keys.values() if len(members) > 1 for p in members})


def _read_corset(path: Path) -> dict:
    """Read Corset clusters.txt: transcript, cluster, no header."""
    clusters = {}
    with _open(path) as stream:
        for number, line in enumerate(stream, 1):
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 2 or not fields[0] or not fields[1].strip():
                raise TwigError(
                    f"{path}:{number}: expected a transcript and a cluster ID"
                )
            transcript, cluster = fields
            if transcript in clusters:
                raise TwigError(
                    f"{path}:{number}: transcript {transcript} listed twice"
                )
            clusters[transcript] = cluster
    if not clusters:
        raise TwigError(f"{path}: no Corset clusters")
    return clusters


def _read_parent_map(path: Path, proteins) -> dict:
    """Read a protein_id, parent_id TSV and check it against the proteins."""
    parents = {}
    with _open(path) as stream:
        reader = DictReader(stream, delimiter="\t")
        if not {"protein_id", "parent_id"} <= set(reader.fieldnames or ()):
            raise TwigError(f"{path}: needs protein_id and parent_id columns")
        for row in reader:
            protein, parent = row["protein_id"], row["parent_id"]
            where = f"{path}:{reader.line_num}"
            if None in row or not parent or parent != parent.strip():
                raise TwigError(f"{where}: blank or padded parent_id")
            if protein not in proteins:
                raise TwigError(
                    f"{where}: {protein} is not a protein of this sample "
                    "(is this another sample's map?)"
                )
            if protein in parents:
                raise TwigError(f"{where}: {protein} listed twice")
            parents[protein] = parent
    return parents


def check_sample(
    name: str, row: dict, paths: dict, folder: Path
) -> tuple[dict, Path | None]:  # noqa: E501
    """Validate or build a sample's parent map and report isoform evidence.

    Parameters
    ----------
    name : str
        Assembly label.
    row : dict
        The sample's sheet row, for ``source_kind``, ``isoforms`` and
        ``isoform_pattern``.
    paths : dict
        Resolved file paths for the row, after any filtering.
    folder : pathlib.Path
        ``derived/`` folder for a parent map built from Corset clusters.

    Returns
    -------
    tuple
        The report row (``REPORT_FIELDS``) and the path of a parent map
        written to ``folder``, or None.

    Raises
    ------
    TwigError
        For malformed maps, duplicate or unknown IDs, a clusters file that
        does not match the sample, or both map columns at once.
    """
    report = dict.fromkeys(REPORT_FIELDS, "")
    report["assembly"] = name
    if "pep" not in paths:
        report["status"] = "no_proteins"
        return report, None
    if "assembler_parent_map" in paths and "corset_clusters" in paths:
        raise TwigError(
            f"{name}: give assembler_parent_map or corset_clusters, not both"
        )
    proteins = _proteins(paths["pep"])
    report["proteins"] = len(proteins)
    gff = paths.get("gff") or paths.get("annotation")
    source = _transcripts_of(proteins, gff)
    pattern = None
    if row.get("isoform_pattern"):
        try:
            pattern = re.compile(row["isoform_pattern"])
        except re.error as exc:
            raise TwigError(f"{name}: isoform_pattern: {exc}") from exc
        if "gene" not in pattern.groupindex:
            raise TwigError(f"{name}: isoform_pattern needs a (?P<gene>...) group")
    rule, genes = _genes(list(source.values()), pattern)
    report["naming_rule"] = rule or ""
    isoforms = defaultdict(set)
    for protein, transcript in source.items():
        if transcript in genes:
            isoforms[genes[transcript]].add(transcript)
    if rule:
        report["assembler_genes"] = len(isoforms)
        report["genes_with_isoforms"] = sum(len(t) > 1 for t in isoforms.values())

    written, parents = None, None
    if "corset_clusters" in paths:
        clusters = _read_corset(paths["corset_clusters"])
        known = set(source.values())
        if "transcripts" in paths:
            names = {h.split()[0] for h, _ in _fasta(paths["transcripts"])}
            if unknown := sorted(set(clusters) - names):
                raise TwigError(
                    f"{name}: {len(unknown):,} Corset transcripts are not in the "
                    f"sample's transcripts FASTA, for example {unknown[0]}"
                )
        if len(known & clusters.keys()) < _CLUSTER_OVERLAP * len(known):
            raise TwigError(
                f"{name}: only {len(known & clusters.keys()):,} of {len(known):,} "
                "protein source transcripts appear in the Corset clusters. "
                "Check that the file belongs to this sample."
            )
        parents = {
            protein: clusters[transcript]
            for protein, transcript in source.items()
            if transcript in clusters
        }
        written = folder / f"{name}.parents.tsv"
        with written.open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(("protein_id", "parent_id"))
            writer.writerows(sorted(parents.items()))
        report["map_source"] = "corset_clusters"
    elif "assembler_parent_map" in paths:
        parents = _read_parent_map(paths["assembler_parent_map"], proteins)
        report["map_source"] = "assembler_parent_map"

    if parents is not None:
        report["with_parent"] = len(parents)
        report["without_parent"] = len(proteins) - len(parents)
        report["parents"] = len(set(parents.values()))
        if rule:
            spread = defaultdict(set)
            for protein, parent in parents.items():
                if (gene := genes.get(source[protein])) is not None:
                    spread[gene].add(parent)
            report["genes_split_by_parent"] = sum(len(p) > 1 for p in spread.values())
        report["status"] = "checked"
        return report, written

    # No map: decide whether this sample looks like it kept isoforms.
    if row.get("source_kind") != "transcriptome":
        report["status"] = "not_transcriptome"
        return report, None
    if row.get("isoforms") == "collapsed":
        report["status"] = "collapsed_by_user"
        return report, None
    if rule:
        share = report["genes_with_isoforms"] / max(1, report["assembler_genes"])
        report["status"] = (
            "isoforms_retained" if share > WARN_FRACTION else "no_isoforms"
        )
    else:
        copies = _near_copies(proteins)
        report["near_copy_proteins"] = copies
        share = copies / max(1, len(proteins))
        report["status"] = "near_copies" if share > WARN_FRACTION else "no_signal"
    return report, None


def warning(report: dict) -> str | None:
    """Return the missing-map warning for a report row, if it needs one."""
    if report["status"] == "isoforms_retained":
        evidence = (
            f"{report['naming_rule']} names: {report['genes_with_isoforms']:,} of "
            f"{report['assembler_genes']:,} genes keep 2 or more isoforms"
        )
    elif report["status"] == "near_copies":
        evidence = (
            f"no recognized naming; {report['near_copy_proteins']:,} of "
            f"{report['proteins']:,} proteins are near-copies of another protein "
            "in this sample"
        )
    else:
        return None
    return (
        f"{report['assembly']}: this transcriptome appears to keep alternative "
        f"isoforms ({evidence}) but has no parent map. Add Corset clusters "
        "(corset_clusters column) or an assembler_parent_map so Twig can tell "
        "isoforms of one gene from paralogs. If the assembly is already one "
        "transcript per gene, set isoforms=collapsed for this sample."
    )


def write_report(path: Path, rows) -> None:
    """Write ``review/parent-maps.tsv``.

    Parameters
    ----------
    path : pathlib.Path
        Output TSV.
    rows : iterable of dict
        Report rows from ``check_sample``.
    """
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, REPORT_FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def summarize(rows) -> Counter:
    """Count report statuses, for the log."""
    return Counter(row["status"] for row in rows)
