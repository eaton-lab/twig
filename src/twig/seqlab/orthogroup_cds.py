"""Export verified group memberships to per-group CDS and parent maps."""

import csv
import gzip
import hashlib
import json
import re
import shutil
from collections import Counter, defaultdict
from contextlib import ExitStack
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
from twig.utils.legacy import DictReader

MAP = ["assembly", "protein_id", "cds_id"]
# Header of protein-to-cds.tsv written before assemblies were named.
OLD_MAP = ["species", "protein_id", "cds_id"]
AUDIT_PARENT_COLUMNS = ["protein_id", "source_protein_id", "contig", "source_gene_id"]
PARENT_MAP_COLUMNS = ["protein_id", "assembly", "contig", "gene_id"]
GROUP_ID = re.compile(r"OG[0-9]+")
GROUP_LABEL = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
SAMPLE_ID = re.compile(r"[A-Za-z0-9]+(?:_[A-Za-z0-9]+)*")


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _roster(handoff):
    pins = {}
    for line in (handoff / "SHA256SUMS").read_text().splitlines():
        digest, filename = line.split("  ", 1)
        _require(filename not in pins, f"Duplicate checksum path {filename}")
        pins[filename] = digest
    inventory = handoff / "inventory.tsv"
    _require(_sha256(inventory) == pins["inventory.tsv"], "Inventory checksum failed")
    with inventory.open(newline="") as stream:
        rows = list(DictReader(stream, delimiter="\t"))
    roster_samples = {}
    for row in rows:
        assembly = row["assembly"]
        path = f"cds/{assembly}.fa"
        _require(
            SAMPLE_ID.fullmatch(assembly)
            and assembly not in roster_samples
            and row["cds"] == path,
            f"Malformed or duplicate assembly {assembly}",
        )
        roster_samples[assembly] = (path, int(row["proteins"]), pins[path])
    _require(roster_samples, "The frozen inventory has no samples")
    return roster_samples, pins


def _membership(table, assignments, groups, unassigned=False, aliases=None):
    """Bind the assembly and exact protein token to one OrthoFinder membership row."""
    hasher = hashlib.sha256()
    with table.open("rb") as raw:

        def _lines():
            for line in raw:
                hasher.update(line)
                yield line.decode()

        reader = csv.reader(_lines(), delimiter="\t")
        header = next(reader, [])
        columns = header[1:]
        _require(
            header
            and header[0] == "Orthogroup"
            and len(columns) == len(assignments)
            and set(columns) == assignments.keys(),
            f"Unexpected assembly roster or non-MCL format in {table}",
        )
        seen = set()
        for row in reader:
            _require(len(row) == len(header), f"{table}:{reader.line_num}: short row")
            group = row[0]
            _require(
                GROUP_ID.fullmatch(group) and group not in seen, f"Invalid OG {group}"
            )
            seen.add(group)
            members, occupancy = 0, 0
            for assembly, field in zip(columns, row[1:], strict=True):
                if not field.strip():
                    continue
                ids = [item.strip() for item in field.split(",")]
                occupancy += 1
                members += len(ids)
                for protein in ids:
                    if aliases is not None:
                        if protein not in aliases[assembly]:
                            raise ValueError(
                                f"{table}:{reader.line_num}: {group} protein {protein!r} "
                                f"is absent from the {assembly} inventory. Check the exact "
                                "PEP release and submitted identifiers. If OrthoFinder "
                                "rewrote punctuation, reconcile the searched FASTA IDs "
                                "before exporting this family."
                            )
                        protein = aliases[assembly][protein]
                    _require(
                        protein.startswith(assembly + "__")
                        and not any(char.isspace() for char in protein)
                        and protein not in assignments[assembly],
                        f"{group}: duplicate or mismatched protein {assembly}/{protein}",
                    )
                    assignments[assembly][protein] = None if unassigned else group
            _require(members, f"{table}: empty row {group}")
            if not unassigned:
                groups[group] = (members, occupancy)
    return hasher.hexdigest()


def _join_map(path, roster_samples, pin, memberships, infer_unassigned=False):
    """Resolve grouped proteins to source CDS IDs using the locked map."""
    mapped = defaultdict(dict)
    rows, unassigned, seen_cds = Counter(), [], defaultdict(set)
    actual = hashlib.sha256()
    with path.open("rb") as raw:

        def _lines():
            for line in raw:
                actual.update(line)
                yield line.decode()

        reader = csv.reader(_lines(), delimiter="\t")
        _require(
            next(reader, []) in (MAP, OLD_MAP), "Unexpected protein-to-CDS map header"
        )
        for assembly, protein, cds in reader:
            _require(
                assembly in roster_samples
                and protein.startswith(assembly + "__")
                and cds,
                f"Unexpected mapping key {assembly}/{protein}",
            )
            rows[assembly] += 1
            matched = memberships[assembly]
            reported = protein in matched
            _require(
                reported or infer_unassigned,
                f"Mapped protein absent from group tables: {protein}",
            )
            group = matched.pop(protein, None)
            _require(
                cds not in seen_cds[assembly], f"Repeated CDS for {assembly}/{cds}"
            )
            seen_cds[assembly].add(cds)
            if group is None:
                status = (
                    "reported_unassigned" if reported else "absent_from_group_table"
                )
                unassigned.append((assembly, protein, cds, status))
                continue
            mapped[assembly][cds] = group, protein
    _require(actual.hexdigest() == pin, "Protein-to-CDS checksum failed")
    for assembly, (_, expected, _) in roster_samples.items():
        _require(
            expected is None or rows[assembly] == expected,
            f"Incomplete map for {assembly}",
        )
        _require(not memberships[assembly], f"Unmapped group IDs for {assembly}")
    return mapped, sum(rows.values()), unassigned


def _read_parents(path, wanted, assembly, parent_type="gff"):
    """Join a assembly's audited parent assignments to its grouped protein IDs."""
    selected = {}
    with gzip.open(path, "rt", newline="") as stream:
        records = csv.reader(stream, delimiter="\t")
        _require(next(records, None) == AUDIT_PARENT_COLUMNS, f"Bad header in {path}")
        for protein, source, contig, gene in records:
            if protein in wanted:
                _require(
                    protein not in selected
                    and protein.startswith(f"{assembly}__")
                    and (
                        not contig
                        if parent_type == "assembler"
                        else bool(contig) == bool(gene)
                    ),
                    f"Invalid or repeated parent entry in {path}: {protein}",
                )
                selected[protein] = (contig.encode(), gene.encode(), source.encode())
    missing = wanted - selected.keys()
    _require(not missing, f"Missing parent entries in {path}: {sorted(missing)[:5]}")
    return selected


def _scan_cds(path, wanted, pin, assembly, assignments, buckets, parents=None):
    """Read each original FASTA once and distribute grouped records to disk buckets."""
    hasher = hashlib.sha256()
    previous = None
    fragments = []
    emitted = set()

    def _emit():
        if previous is None:
            return
        group, protein = wanted.pop(previous)
        sequence = b"".join(fragments)
        _require(sequence, f"Empty CDS {assembly}/{previous}")
        index = assignments[group]
        fields = [
            group.encode(),
            assembly.encode(),
            protein.encode(),
            previous.encode(),
        ]
        if parents is not None:
            fields.extend(parents[protein])
        buckets[index].write(b"\t".join([*fields, sequence]) + b"\n")

    compressed = path.suffix == ".gz"
    with (gzip.open if compressed else open)(path, "rb") as stream:
        for line in stream:
            if not compressed:
                hasher.update(line)
            if line.startswith(b">"):
                _emit()
                identifier = line[1:].split()[0].decode()
                _require(
                    identifier not in emitted, f"Duplicate CDS {assembly}/{identifier}"
                )
                emitted.add(identifier)
                previous = identifier if identifier in wanted else None
                fragments.clear()
            elif previous is not None:
                fragments.append(b"".join(line.split()))
    _emit()
    _require(
        (_sha256(path) if compressed else hasher.hexdigest()) == pin,
        f"CDS checksum failed for {assembly}",
    )
    _require(not wanted, f"Missing source CDS for {assembly}: {list(wanted)[:5]}")


def _write_bucket(
    index, bucket, groups, *, root, with_parents, parent_types=None, assembly_map=None
):
    """Write the disjoint set of groups owned by one export batch."""
    manifest = []
    with bucket.with_suffix(".members").open(
        "x", encoding="utf-8", newline=""
    ) as membership:
        member_writer = csv.writer(membership, delimiter="\t", lineterminator="\n")
        records = defaultdict(list)
        with bucket.open("rb") as stream:
            for line in stream:
                group, *row = line.rstrip(b"\n").split(b"\t")
                records[group.decode()].append(row)
        for group, rows in sorted(records.items()):
            # FASTA and manifest order carry no biological meaning. Stable input
            # order also makes guide-tree and isoform tie breaking reproducible.
            rows.sort(key=lambda row: (row[0], row[1]))
            members, occupancy = groups[group]
            _require(
                len(rows) == members
                and len({row[0] for row in rows}) == occupancy
                and len({row[1] for row in rows}) == members,
                f"Group count or uniqueness mismatch for {group}",
            )
            directory = root / group
            directory.mkdir()
            fasta = directory / "input.cds.fa"
            digest = hashlib.sha256()
            with fasta.open("xb") as write:
                for assembly, protein, cds, *parent, sequence in rows:
                    entry = b">" + protein + b"\n" + sequence + b"\n"
                    write.write(entry)
                    digest.update(entry)
                    member_writer.writerow(
                        [
                            group,
                            *(
                                value.decode()
                                for value in (
                                    assembly,
                                    protein,
                                    cds,
                                    *(parent or [b"", b"", b""]),
                                )
                            ),
                        ]
                    )
            parent_columns = []
            if with_parents:
                parent_path = directory / "isoform-parents.tsv"
                with parent_path.open("x", newline="") as stream:
                    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
                    typed = any(kind != "gff" for kind in (parent_types or {}).values())
                    writer.writerow(
                        [*PARENT_MAP_COLUMNS, *(["parent_type"] if typed else [])]
                    )
                    for assembly, protein, _, contig, gene, _, _ in rows:
                        writer.writerow(
                            [
                                protein.decode(),
                                assembly.decode(),
                                contig.decode(),
                                gene.decode(),
                                *([parent_types[assembly.decode()]] if typed else []),
                            ]
                        )
                parent_columns = [
                    str(parent_path.relative_to(root)),
                    _sha256(parent_path),
                ]
            if assembly_map:
                occupancy = len({assembly_map[row[0].decode()] for row in rows})
            sizes = [len(row[-1]) for row in rows]
            manifest.append(
                [
                    group,
                    index,
                    occupancy,
                    members,
                    sum(sizes),
                    max(sizes),
                    str(fasta.relative_to(root)),
                    digest.hexdigest(),
                    *parent_columns,
                ]
            )
    _require(len(manifest) == len(groups), f"Incomplete orthogroup batch {index}")
    return manifest


def _write_groups(
    root,
    buckets,
    groups,
    assignments,
    with_parents=False,
    *,
    execute=map,
    parent_types=None,
    assembly_map=None,
):
    """Write the verified FASTAs and reversible member and work manifests."""
    grouped_batches = [{} for _ in buckets]
    for group, batch in assignments.items():
        grouped_batches[batch][group] = groups[group]

    write_bucket = partial(
        _write_bucket,
        assembly_map=assembly_map,
        root=root,
        with_parents=with_parents,
        parent_types=parent_types,
    )
    batches = execute(write_bucket, range(len(buckets)), buckets, grouped_batches)
    manifest = []
    with (root / "members.tsv").open("x", encoding="utf-8", newline="") as membership:
        member_writer = csv.writer(membership, delimiter="\t", lineterminator="\n")
        member_writer.writerow(
            [
                "orthogroup",
                "assembly",
                "protein_id",
                "source_cds_id",
                "contig",
                "source_gene_id",
                "source_protein_id",
            ]
        )
        # Membership rows keep their original batch order, regardless of scheduling.
        for bucket, exported in zip(buckets, batches, strict=True):
            manifest.extend(exported)
            with bucket.with_suffix(".members").open(
                encoding="utf-8", newline=""
            ) as shard:
                shutil.copyfileobj(shard, membership)
    _require(len(manifest) == len(groups), "Orthogroup export is incomplete")
    with (root / "manifest.tsv").open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "orthogroup",
                "batch",
                "samples",
                "members",
                "cds_bases",
                "max_cds_bases",
                "path",
                "sha256",
                *(
                    ["isoform_parent_map", "isoform_parent_map_sha256"]
                    if with_parents
                    else []
                ),
            ]
        )
        writer.writerows(sorted(manifest))


def _membership_tables(results):
    """Return the matching grouped and unassigned tables from one MCL layout."""
    directory = results / "Orthogroups"
    mcl = (
        directory / "MCL_Orthogroups.tsv",
        directory / "MCL_Orthogroups_UnassignedGenes.tsv",
    )
    legacy = (
        directory / "Orthogroups.tsv",
        directory / "Orthogroups_UnassignedGenes.tsv",
    )
    # In 3.2, the legacy names can be occupied by post-HOG tables.
    # The presence of either MCL file requires a complete 3.2 pair.
    tables = mcl if any(path.exists() or path.is_symlink() for path in mcl) else legacy
    missing = [str(path) for path in tables if not path.is_file()]
    _require(
        not missing, f"Incomplete OrthoFinder MCL tables. Missing: {', '.join(missing)}"
    )
    return tables


def _coverage_rules(path, roster_samples):
    """Validate named sample sets and lock the exact coverage rules."""
    before = _sha256(path)
    roster_samples = set(roster_samples)
    requested, named = {}, set()
    with path.open(newline="") as stream:
        rows = DictReader(stream, delimiter="\t")
        header = rows.fieldnames or []
        # Maps written before the rename use min_taxa and taxa.
        old = {"group", "min_taxa", "taxa"}
        _require(
            set(header) in ({"group", "min_samples", "samples"}, old)
            and len(header) == 3,
            f"{path}: expected group, min_samples and samples columns",
        )
        if set(header) == old:
            rows.fieldnames = [
                {"min_taxa": "min_samples", "taxa": "samples"}.get(c, c) for c in header
            ]
        for row in rows:
            name = row["group"]
            tokens = [sample.strip() for sample in (row["samples"] or "").split(",")]
            samples = set(tokens)
            _require(
                None not in row
                and name
                and name not in requested
                and len(samples) == len(tokens)
                and (samples == {"@others"} or samples <= roster_samples),
                f"{path}:{rows.line_num}: expected a unique group and known samples or @others alone",
            )
            try:
                minimum = int(row["min_samples"])
            except (TypeError, ValueError) as error:
                raise ValueError(
                    f"{path}:{rows.line_num}: min_samples must be an integer"
                ) from error
            requested[name] = (minimum, samples, rows.line_num)
            if samples != {"@others"}:
                named.update(samples)
    # Expand against the whole roster after reading the entire map, so the
    # complement is identical wherever the @others row is placed.
    others = roster_samples - named
    rules = {}
    for name, (minimum, samples, line) in requested.items():
        expanded = others if samples == {"@others"} else samples
        _require(
            1 <= minimum <= len(expanded),
            f"{path}:{line}: min_samples must fit the expanded sample set",
        )
        rules[name] = (minimum, expanded)
    _require(
        rules and _sha256(path) == before, f"Coverage map is empty or changed: {path}"
    )
    return rules, before


def _coverage_counts(present, rules):
    """Count distinct represented samples and identify unmet coverage groups."""
    observed = {name: len(present & samples) for name, (_, samples) in rules.items()}
    failed = [name for name, (minimum, _) in rules.items() if observed[name] < minimum]
    return observed, failed


def _write_selection(
    root, min_samples, roster_samples, min_samples_map=None, assembly_map=None
):
    """Partition the verified work manifest by distinct-assembly coverage."""
    target = root / "selection"
    target.mkdir()
    counts = {"eligible": 0, "below_min_samples": 0}
    source = root / "manifest.tsv"
    sample_sets, policy = {}, {"min_samples": min_samples}
    present = defaultdict(set)
    if min_samples_map is not None:
        sample_sets, pin = _coverage_rules(
            min_samples_map,
            set(assembly_map.values()) if assembly_map else roster_samples,
        )
        with (root / "members.tsv").open(newline="") as stream:
            for member in DictReader(stream, delimiter="\t"):
                present[member["orthogroup"]].add(
                    assembly_map[member["assembly"]]
                    if assembly_map
                    else member["assembly"]
                )
        policy = {
            "min_samples_map": str(min_samples_map),
            "min_samples_map_sha256": pin,
            "coverage_groups": {
                name: {"min_samples": minimum, "samples": sorted(samples)}
                for name, (minimum, samples) in sample_sets.items()
            },
        }
    with (
        source.open(newline="") as manifest,
        (target / "eligible.tsv").open("x", newline="") as include,
        (target / "below-min-samples.tsv").open("x", newline="") as exclude,
    ):
        reader = DictReader(manifest, delimiter="\t")
        coverage_field = "failed_coverage_groups" if sample_sets else "min_samples"
        fields = [*reader.fieldnames, "occupancy_status", coverage_field]
        keep = csv.DictWriter(include, fields, delimiter="\t", lineterminator="\n")
        hold = csv.DictWriter(exclude, fields, delimiter="\t", lineterminator="\n")
        keep.writeheader()
        hold.writeheader()
        for row in reader:
            if sample_sets:
                _, failed = _coverage_counts(present[row["orthogroup"]], sample_sets)
                passes, detail = not failed, json.dumps(failed)
            else:
                passes, detail = int(row["samples"]) >= min_samples, min_samples
            state = "eligible" if passes else "below_min_samples"
            counts[state] += 1
            (keep if passes else hold).writerow(
                {**row, "occupancy_status": state, coverage_field: detail}
            )
    receipt = {
        **policy,
        **({"assembly_map": assembly_map} if assembly_map else {}),
        "manifest_sha256": _sha256(source),
        "eligible_sha256": _sha256(target / "eligible.tsv"),
        **counts,
    }
    (target / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    return receipt


def _build(handoff, results, output, num_buckets, parent_dir=None, min_samples=None):
    """Exercise the frozen input layout used by the original exporter."""
    roster_samples, pins = _roster(handoff)
    roster_samples = {
        assembly: (handoff / path, count, pin)
        for assembly, (path, count, pin) in roster_samples.items()
    }
    return _export(
        roster_samples,
        results,
        handoff / "protein_to_cds_mapping.tsv",
        pins["protein_to_cds_mapping.tsv"],
        output,
        num_buckets,
        {assembly: parent_dir / f"{assembly}.tsv.gz" for assembly in roster_samples}
        if parent_dir
        else {},
        min_samples,
    )


def _native_membership(path, assignments, aliases=None):
    """Read source-neutral memberships, including rows with blank group IDs."""
    by_group = defaultdict(Counter)
    with path.open(newline="") as stream:
        rows = DictReader(stream, delimiter="\t")
        # families wrote a taxon column before samples and assemblies were named.
        if rows.fieldnames == ["orthogroup", "taxon", "protein_id"]:
            rows.fieldnames = ["orthogroup", "assembly", "protein_id"]
        _require(
            rows.fieldnames == ["orthogroup", "assembly", "protein_id"],
            f"{path}: expected orthogroup, assembly, protein_id columns",
        )
        for row in rows:
            group, assembly, protein = (row.get(field) for field in rows.fieldnames)
            if aliases is not None:
                protein = aliases.get(assembly, {}).get(protein, "")
            _require(
                None not in row
                and group is not None
                and (not group or GROUP_LABEL.fullmatch(group))
                and group
                not in {
                    "selection",
                    "orthofinder_results",
                    "members.tsv",
                    "manifest.tsv",
                    "receipt.json",
                    "unassigned.tsv",
                }
                and assembly in assignments
                and protein
                and protein.startswith(assembly + "__")
                and not any(char.isspace() for char in protein)
                and protein not in assignments[assembly],
                f"{path}:{rows.line_num}: invalid or duplicate membership",
            )
            assignments[assembly][protein] = group or None
            if group:
                by_group[group][assembly] += 1
    return {
        group: (sum(counts.values()), len(counts)) for group, counts in by_group.items()
    }


def _read_groups(results, members, unassigned_path, infer_unassigned, aliases=None):
    """Read an explicit table or an existing results layout through the same join."""
    if results.is_dir():
        _require(
            not unassigned_path and not infer_unassigned,
            "Use an explicit grouped MCL TSV with --unassigned or --infer-unassigned",
        )
        table, unassigned_table = _membership_tables(results)
        provenance = {
            "orthogroups_table": str(table.relative_to(results)),
            "unassigned_table": str(unassigned_table.relative_to(results)),
        }
    else:
        with results.open(newline="") as stream:
            header = next(csv.reader(stream, delimiter="\t"), [])
        if not header or header[0] != "Orthogroup":
            _require(
                not unassigned_path and not infer_unassigned,
                "Provide a grouped MCL TSV to use --unassigned or --infer-unassigned",
            )
            pin = _sha256(results)
            groups = _native_membership(results, members, aliases)
            _require(_sha256(results) == pin, f"Membership table changed: {results}")
            return groups, {"group_source": "membership_tsv", "orthogroups_sha256": pin}
        table, unassigned_table = results, unassigned_path
        provenance = {"orthogroups_table": str(table)}
        if unassigned_table is not None:
            provenance["unassigned_table"] = str(unassigned_table)
    groups = {}
    provenance.update(
        {
            "group_source": "orthofinder_mcl",
            "orthogroups_sha256": _membership(table, members, groups, aliases=aliases),
        }
    )
    if unassigned_table is not None:
        provenance["unassigned_sha256"] = _membership(
            unassigned_table, members, groups, unassigned=True, aliases=aliases
        )
    return groups, provenance


def _export(
    roster_samples,
    results,
    mapping,
    mapping_pin,
    output,
    num_buckets,
    parent_paths,
    min_samples,
    *,
    unassigned_path=None,
    infer_unassigned=False,
    min_samples_map=None,
    execute=map,
    source_links=None,
    parent_types=None,
    assembly_map=None,
):
    """Build stable alignment inputs from explicit source paths."""
    _require(
        not output.exists() and not output.is_symlink(), f"Will not overwrite {output}"
    )
    _require(
        min_samples is None
        or 1
        <= min_samples
        <= (len(set(assembly_map.values())) if assembly_map else len(roster_samples)),
        "Choose a minimum between 1 and the number of samples in the run",
    )
    members = {assembly: {} for assembly in roster_samples}
    aliases = None
    if source_links is not None:
        aliases = {assembly: {} for assembly in roster_samples}
        for assembly, links in source_links.items():
            for scoped, (source, _) in links.items():
                for token in (scoped, source):
                    if aliases[assembly].setdefault(token, scoped) != scoped:
                        raise ValueError(
                            f"Ambiguous submitted protein {assembly}/{token}"
                        )
    groups, receipt = _read_groups(
        results, members, unassigned_path, infer_unassigned, aliases
    )
    _require(
        groups
        or (receipt["group_source"] == "membership_tsv" and any(members.values())),
        f"No protein dispositions in {results}",
    )
    wanted, mapped, unassigned = _join_map(
        mapping, roster_samples, mapping_pin, members, infer_unassigned
    )
    grouped = sum(size for size, _ in groups.values())
    _require(
        grouped + len(unassigned) == mapped,
        "Grouped and unassigned counts do not reconcile",
    )
    _require(
        output.parent.is_dir(),
        f"Create the analysis project folder first: {output.parent}",
    )

    # Round-robin groups by size for the export batches. Slurm scheduling can
    # rebalance these using pilot timings without changing any OG paths.
    num_buckets = min(num_buckets, max(1, len(groups)))
    assignments = {
        name: index % num_buckets
        for index, name in enumerate(sorted(groups, key=lambda g: (-groups[g][0], g)))
    }
    parent_pins = {}
    with TemporaryDirectory(prefix=".group-cds-", dir=output.parent) as temporary:
        tmp = Path(temporary)
        root = tmp / "orthogroups"
        root.mkdir(mode=0o755)
        paths = [tmp / f"bucket-{i}.tsv" for i in range(num_buckets)]
        with ExitStack() as stack:
            buckets = [stack.enter_context(path.open("xb")) for path in paths]
            for assembly, (cds, _, pin) in roster_samples.items():
                parents = None
                if assembly in parent_paths:
                    parent_path = parent_paths[assembly]
                    parent_pins[assembly] = _sha256(parent_path)
                    parents = _read_parents(
                        parent_path,
                        {protein for _, protein in wanted[assembly].values()},
                        assembly,
                        (parent_types or {}).get(assembly, "gff"),
                    )
                    _require(
                        parent_pins[assembly] == _sha256(parent_path),
                        f"Parent map changed: {parent_path}",
                    )
                elif parent_paths or source_links is not None:
                    parents = {
                        protein: (b"", b"", b"")
                        for _, protein in wanted[assembly].values()
                    }
                _scan_cds(
                    cds,
                    wanted[assembly],
                    pin,
                    assembly,
                    assignments,
                    buckets,
                    parents,
                )
        _write_groups(
            root,
            paths,
            groups,
            assignments,
            bool(parent_paths) or source_links is not None,
            execute=execute,
            parent_types=parent_types,
            assembly_map=assembly_map,
        )
        if results.is_dir():
            (root / "orthofinder_results").symlink_to(results, target_is_directory=True)
        with (root / "unassigned.tsv").open("x", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(
                ("assembly", "protein_id", "source_cds_id", "assignment_status")
            )
            writer.writerows(unassigned)
        receipt.update(
            {
                "groups_input": str(results),
                "protein_to_cds_mapping_sha256": mapping_pin,
                "manifest_sha256": _sha256(root / "manifest.tsv"),
                "members_sha256": _sha256(root / "members.tsv"),
                "unassigned_records_sha256": _sha256(root / "unassigned.tsv"),
                "groups": len(groups),
                "samples": len(set(assembly_map.values()))
                if assembly_map
                else len(roster_samples),
                "grouped_proteins": grouped,
                "unassigned_proteins": len(unassigned),
                "inferred_unassigned_proteins": sum(
                    row[-1] == "absent_from_group_table" for row in unassigned
                ),
                "export_batches": num_buckets,
            }
        )
        if parent_paths:
            receipt["isoform_parent_source_sha256"] = parent_pins
        if min_samples is not None or min_samples_map is not None:
            receipt["selection"] = _write_selection(
                root, min_samples, roster_samples, min_samples_map, assembly_map
            )
        (root / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
        _require(not output.exists(), f"Will not overwrite {output}")
        root.rename(output)
    return receipt
