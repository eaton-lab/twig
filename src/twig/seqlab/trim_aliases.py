"""Experimental within-parent exact CDS reuse for MACSE fragment trimming."""

import csv
from pathlib import Path

from twig.locus.annotation import _unique_fasta
from twig.seqlab.isoform_naming import _read_parent_map
from twig.utils import TwigError
from twig.utils.provenance import capture_artifact, record_event
from twig.utils.legacy import DictReader


def _alias_input(source, parents_file, work):
    parents = _read_parent_map(parents_file)
    aliases, representatives, seen = {}, {}, {}
    for header, seq in _unique_fasta(source):
        parent = parents.get(header.split()[0])
        # Unknown parents remain independent even for byte-identical sequences.
        key = (parent, seq) if parent and parent[2] else (header, seq)
        rep = seen.setdefault(key, header)
        aliases[header] = rep
        if rep == header:
            representatives[header] = seq
    record_event("macse_exact_aliases", "aliases", originals_to_representatives=aliases)
    if len(aliases) == len(representatives):
        return source, {}
    path = work / "unique.fa"
    with path.open("w") as stream:
        for name, seq in representatives.items():
            stream.write(f">{name}\n{seq}\n")
    return path, aliases


def _expand_aliases(prefix, aliases, work):
    reps = set(aliases.values())
    expanded = []
    for suffix in (
        ".tmp.trimmed.nt.fa",
        ".tmp.trimmed.aa.fa",
        ".tmp.trimmed.mask",
        ".trim_info",
    ):
        path = Path(f"{prefix}{suffix}")
        dest = work / ("expanded" + suffix)
        with dest.open("w", newline="") as out:
            if suffix == ".trim_info":
                with path.open(newline="") as stream:
                    reader = DictReader(stream, delimiter=";")
                    scores = {}
                    for row in reader:
                        name = row["seqName"]
                        if name in scores:
                            raise TwigError(f"Repeated MACSE trim result: {name}")
                        scores[name] = row
                    if scores.keys() != reps:
                        raise TwigError(
                            "MACSE scores disagree with searched representatives"
                        )
                    writer = csv.DictWriter(
                        out, reader.fieldnames, delimiter=";", lineterminator="\n"
                    )
                    writer.writeheader()
                    for name, rep in aliases.items():
                        writer.writerow({**scores[rep], "seqName": name})
            else:
                records = dict(_unique_fasta(path))
                if records.keys() - reps:
                    raise TwigError("MACSE FASTA has unknown representative IDs")
                for name, rep in aliases.items():
                    if rep in records:
                        out.write(f">{name}\n{records[rep]}\n")
        expanded.append((dest, path, suffix))
    for dest, path, suffix in expanded:
        dest.replace(path)
        capture_artifact(path, "expanded_alias" + suffix)
