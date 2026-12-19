"""Discover missing family members in selected genomes and replay the saved alignment."""

from loguru import logger
import json
import shutil
import time
from argparse import Namespace
from collections import defaultdict
from pathlib import Path

from twig.locus.annotation import _annotation, _extract, _strip_stop, _translate
from twig.locus.cache import _cached_stage
from twig.locus.context import _union
from twig.locus.fusion import _cds_bins, _fusion_check
from twig.locus.homolog_recover import _command
from twig.locus.locus_summary import _write_table
from twig.locus.locus_revise import _trace_post
from twig.locus.miniprot import _parse_miniprot
from twig.locus.transcript_review import _fasta, _rows, _save_fasta
from twig.seqlab.align import run_align
from twig.seqlab.family_workflow import _load_panel, _locked_path
from twig.seqlab.protein_identity import _encode, _sample_rows
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, digest_file
from twig.utils.legacy import renamed, upgrade_receipt


def _log(message):
    logger.info(f"{message}")


def _targets(args, groups, samples):
    if args.targets:
        if args.groups or args.rescue_assemblies:
            raise TwigError("Choose --targets or --groups with --rescue-assemblies")
        rows = list(_rows(args.targets))
        pairs = [(r.get("family"), r.get("assembly")) for r in rows]
    else:
        pairs = [
            (g, t) for g in args.groups or [] for t in args.rescue_assemblies or []
        ]
    if not pairs or len(set(pairs)) != len(pairs):
        raise TwigError("Supply one or more distinct family/assembly rescue requests")
    for g, t in pairs:
        if g not in groups or t not in samples:
            raise TwigError(f"Unknown alignment family or sample: {g}, {t}")
    return pairs


def _models(hits, annotations, unlinked=()):
    """Rank independent exon chains by assembly support and retain every query origin."""
    chains = defaultdict(list)
    for h in hits:
        loc = h["location"]
        key = (
            loc["contig"],
            loc["strand"],
            tuple((f["start"], f["end"]) for f in h["features"]),
        )
        chains[key].append(h)
    rows = []
    index = _cds_bins(annotations, unlinked)
    for (contig, strand, exons), evidence in chains.items():
        overlaps, check = _fusion_check(contig, strand, exons, index)
        queries = sorted({h["query_id"] for h in evidence})
        rows.append(
            dict(
                contig=contig,
                strand=strand,
                exons=exons,
                overlaps=overlaps,
                native_fusion=check,
                queries=queries,
                query_samples=len({q.split("__", 1)[0] for q in queries}),
                best_coverage=max(h["query_coverage"] for h in evidence),
            )
        )
    return sorted(
        rows,
        key=lambda r: (
            -r["query_samples"],
            -r["best_coverage"],
            r["contig"],
            r["exons"],
        ),
    )


def _selected_ranks(chains, limit, one_per_locus):
    """Return original, one-based chain ranks for the targeted projection budget."""
    leading = list(range(1, min(limit, len(chains)) + 1))
    if not one_per_locus or len(leading) < 2:
        return leading
    # Targeted rescue has at most two slots. Compare to the fixed first
    # representative, so a bridging chain cannot merge two nearby genes.
    first = chains[0]
    first_len = _union(first["exons"])
    for rank, chain in enumerate(chains[1:], 2):
        if (first["contig"], first["strand"]) != (chain["contig"], chain["strand"]):
            return [1, rank]
        # Inclusion-exclusion counts coding bases once, even for overlapping
        # exons or opposite exon orders. Introns never contribute to overlap.
        length = _union(chain["exons"])
        overlap = first_len + length - _union([*first["exons"], *chain["exons"]])
        if 2 * overlap < min(first_len, length):
            return [1, rank]
    return leading


def _discover(work, inputs, executable, args, cache, queries):
    genome_pin = inputs["genome"]
    genome = _locked_path(Path(genome_pin["path"]), genome_pin["sha256"])
    backend = digest_file(Path(executable))

    def index(workdir):
        _command(
            [
                executable,
                "-t",
                str(args.threads),
                "-d",
                str(workdir / "index.mpi"),
                str(genome),
            ],
            workdir,
            "stdout.log",
            args.timeout,
        )
        if not (workdir / "index.mpi").stat().st_size:
            raise TwigError("Empty miniprot genome index")

    directory, cached = _cached_stage(
        work / "private-cache" if args.cache_mode == "off" else cache,
        "target-genome-index",
        dict(genome=genome_pin["sha256"], miniprot=backend),
        ["index.mpi", "command.json", "stderr.log", "stdout.log"],
        index,
        str(work),
        args.cache_mode,
    )
    _atomic_json(work / "index.json", dict(path=str(directory), **cached))
    _command(
        [
            executable,
            "--gff",
            "-t",
            str(args.threads),
            str(directory / "index.mpi"),
            str(work / "queries.fa"),
        ],
        work,
        "hits.gff",
        args.timeout,
    )
    hits = _parse_miniprot(
        work / "hits.gff", {q: {"sequence": s} for q, s in queries.items()}
    )
    if not hits:
        return [], []
    gff = inputs.get("gff")
    unlinked = []
    annotations = (
        _annotation(
            _locked_path(Path(gff["path"]), gff["sha256"]), unlinked_cds=unlinked
        )
        if gff
        else {}
    )
    chains = _models(hits, annotations, unlinked)
    if not gff:
        for chain in chains:
            chain["native_fusion"]["reason"] = "no_native_gff"
    ranks = _selected_ranks(
        chains, args.max_genomic_candidates, getattr(args, "one_per_locus", False)
    )
    for rank, chain in enumerate(chains, 1):
        chain["selected"] = rank in ranks
    _atomic_json(work / "chains.json", chains)
    models = {}
    for i in ranks:
        r = chains[i - 1]
        models["projected", i] = dict(
            features=[
                dict(contig=r["contig"], strand=r["strand"], start=a, end=b)
                for a, b in r["exons"]
            ],
            stop_features=[],
            issues=[],
        )
        for mid in r["overlaps"]:
            models["released", mid] = annotations[mid]
    _extract(genome, models)
    candidates = []
    for (kind, key), m in models.items():
        chain = (
            next(chains[i - 1] for i in ranks if key in chains[i - 1]["overlaps"])
            if kind == "released"
            else chains[key - 1]
        )
        mid = (
            key
            if kind == "released"
            else chain["overlaps"][0]
            if len(chain["overlaps"]) == 1
            else None
        )
        source = (
            annotations[mid]["attributes"].get("Name", mid)
            if mid
            else f"projection.{key}"
        )
        phase = m["features"][0].get("phase") or 0
        issues = list(m["issues"])
        if kind == "released" and phase:
            issues.append("partial_initial_codon")
        sequence = "" if issues else "".join(f["sequence"] for f in m["features"])
        candidates.append(
            dict(
                kind=kind,
                source=source,
                model=key,
                contig=chain["contig"],
                strand=chain["strand"],
                exons=[(f["start"], f["end"]) for f in m["features"]],
                sequence=sequence,
                native_fusion=chain["native_fusion"] if kind == "projected" else None,
                issues=issues,
                overlapping_transcript=mid,
                parent_gene=annotations[mid]["attributes"].get("Parent", mid)
                if mid
                else None,
            )
        )
    return chains, candidates


def _trial_prepared(work, prepared, prep, group, records, parents, candidate, assembly):
    """Write a one-family alignment work list, binding its unchanged study context."""
    root = work / "prepared"
    folder = root / "orthogroups" / group
    folder.mkdir(parents=True)
    pid = f"{assembly}__{_encode(candidate['source'])}"
    if pid in records:
        raise TwigError(f"Candidate collides with submitted copy: {pid}")
    sequences = {**records, pid: candidate["sequence"]}
    # Match sorted prepare exports while preserving the relative order of
    # existing copies for studies whose input uses a different ordering.
    if list(records) == sorted(records):
        sequences = dict(sorted(sequences.items()))
    cds = folder / "input.cds.fa"
    _save_fasta(cds, sequences)
    parent = folder / "isoform-parents.tsv"
    if parents:
        rows = list(_rows(parents))
        rows.append(
            dict(
                protein_id=pid,
                assembly=assembly,
                contig=candidate["contig"],
                gene_id=candidate["parent_gene"] or pid,
            )
        )
        _write_table(parent, rows, ["protein_id", "assembly", "contig", "gene_id"])
    selection = root / "orthogroups/selection/eligible.tsv"
    selection.parent.mkdir()
    row = dict(
        orthogroup=group,
        members=len(sequences),
        max_cds_bases=max(map(len, sequences.values())),
        sha256=digest_file(cds),
        isoform_parent_map=parent.name if parents else "",
        isoform_parent_map_sha256=digest_file(parent) if parents else "",
    )
    _write_table(selection, [row], row)
    policy = renamed(dict(prep["orthogroups"]["selection"]))
    policy.update(eligible_sha256=digest_file(selection))
    receipt = {
        k: prep[k]
        for k in (
            "sample_manifest",
            "sample_manifest_sha256",
            "assemblies",
            "source_kind",
            "coverage_files",
            "external_reference",
            "validated_coordinates",
        )
        if k in prep
    }
    # Coordinate and coverage pins continue to refer to the original prepared products.
    refs = list(receipt.get("coverage_files", {}).values())
    if coords := receipt.get("validated_coordinates"):
        refs.append(coords["path"])
    for rel in refs:
        dest = root / rel
        if Path(rel).is_absolute() or not dest.resolve().is_relative_to(root):
            raise TwigError(f"Unsafe prepared metadata path: {rel}")
        dest.parent.mkdir(exist_ok=True, parents=True)
        dest.symlink_to(prepared / rel)
    receipt.update(orthogroups={"selection": policy}, revision_source=str(prepared))
    _atomic_json(root / "prepare.json", receipt)
    return root, pid


def _align(prepared, group, settings, work, timeout, warn):
    run_align(
        Namespace(
            prepared=prepared,
            groups=[group],
            settings=settings,
            output=work,
            workers=1,
            timeout=timeout,
            resume=False,
            shared_core_warning=warn,
        )
    )
    return json.loads((work / "twig-post" / group / "family.json").read_text())


def _case(
    args,
    root,
    baseline,
    signature,
    prepared,
    prep,
    panel,
    group,
    assembly,
    executable,
    cache,
):
    work = root / group / assembly
    work.mkdir(parents=True)
    cds, parents = panel[group]
    records = _fasta(cds)
    frozen = json.loads((baseline / "twig-post" / group / "family.json").read_text())
    if frozen["inputs"]["cds_sha256"] != digest_file(cds) or frozen["inputs"][
        "parent_sha256"
    ] != (digest_file(parents) if parents else None):
        raise TwigError(f"{group}: prepared inputs differ from the baseline")
    common = dict(family=group, assembly=assembly)
    if frozen["family"][1:3] != ["completed", "eligible"]:
        return [
            dict(
                **common,
                status="not_assessable",
                reason="baseline not completed and eligible",
            )
        ]
    if any(p.split("__", 1)[0] == assembly for p in records):
        return [
            dict(
                **common,
                status="already_submitted",
                reason="inspect the baseline copies.tsv",
            )
        ]
    retained = _fasta(_locked_path(baseline / frozen["family"][5], frozen["family"][6]))
    queries = {p: _strip_stop(_translate(records[p].upper())) for p in retained}
    queries = {p: s for p, s in queries.items() if len(s) >= 30 and "*" not in s}
    if (
        not queries
        or "genome" not in prep["assemblies"][assembly]
        or prep.get("source_kind", {}).get(assembly) == "transcriptome"
    ):
        return [
            dict(
                **common,
                status="not_assessable",
                reason="missing eligible query or target genome",
            )
        ]
    _save_fasta(work / "queries.fa", queries)
    _log(
        f"{group} / {assembly}: searching the target genome with {len(queries)} retained family proteins."
    )
    chains, candidates = _discover(
        work, prep["assemblies"][assembly], executable, args, cache, queries
    )
    _atomic_json(work / "candidates.json", candidates)
    if not chains:
        return [dict(**common, status="no_hit", reason="no protein-to-genome hit")]
    _log(
        f"{group} / {assembly}: {len(chains)} distinct projected exon chains; "
        f"testing {len(candidates)} projected and annotated models. Replaying the original family."
    )
    if getattr(args, "one_per_locus", False):
        ranks = ", ".join(
            str(c["model"]) for c in candidates if c["kind"] == "projected"
        )
        _log(
            f"{group} / {assembly}: --one-per-locus selected original chain ranks {ranks}."
        )
    flagged = [
        chain
        for chain in chains
        if chain["native_fusion"]["status"] == "possible_fusion"
    ]
    if flagged:
        _log(
            f"{group} / {assembly}: possible native gene fusion in {len(flagged)} projected chains, including {sum(c['selected'] for c in flagged)} selected for replay. Inspect chains.json."
        )
    settings = root / "profile.json"
    warn = signature.get("shared_core_warning", False)
    control = work / "baseline"
    before = _align(prepared, group, settings, control, args.timeout, warn)
    if before["family"][6] != frozen["family"][6]:
        raise TwigError(f"{group}: baseline replay differs from archived NT alignment")
    aa = f"twig-post/{group}/filtered.aa.fa"
    if before["files"].get(aa) != digest_file(
        _locked_path(baseline / aa, frozen["files"][aa])
    ):
        raise TwigError(f"{group}: baseline replay differs from archived AA alignment")
    rows = [
        dict(
            **common,
            kind="baseline",
            status="reproduced",
            coverage=before["family"][2],
            tips=len(retained),
            codon_columns=len(next(iter(retained.values()))) // 3,
            alignment=str(control),
        )
    ]
    counts = defaultdict(int)
    for c in candidates:
        kind = c["kind"]
        counts[kind] += 1
        trial = work / f"{kind}-{counts[kind]:02d}"
        row = dict(
            **common,
            kind=kind,
            model=c["model"],
            native_fusion=c["native_fusion"]["status"] if c["native_fusion"] else "",
            status="unresolved",
            reason=",".join(c["issues"]),
        )
        rows.append(row)
        if not c["sequence"]:
            _log(
                f"{group} / {assembly}: leaving {kind} model {c['model']} unresolved ({row['reason']})."
            )
            continue
        trial.mkdir()
        derived, pid = _trial_prepared(
            trial, prepared, prep, group, records, parents, c, assembly
        )
        arm = trial / "aligned"
        _log(
            f"{group} / {assembly}: realigning with {kind} CDS {c['source']} ({len(c['sequence'])} nt)."
        )
        result = _align(derived, group, settings, arm, args.timeout, warn)
        family = result["family"]
        row.update(
            status=family[1],
            coverage=family[2],
            tips=family[4],
            alignment=str(arm),
            protein_id=pid,
        )
        if family[1] == "completed":
            seqs = _fasta(arm / "twig-post" / group / "filtered.nt.fa")
            row["retained"] = pid in seqs
            row["codon_columns"] = len(next(iter(seqs.values()))) // 3
            row["shared_codons"] = _shared(seqs, pid)
            row["original_copies_lost"] = sorted(set(retained) - seqs.keys())
            row["other_copies_gained"] = sorted(seqs.keys() - retained.keys() - {pid})
            raw = _fasta(arm / "twig-align" / group / "aligned.nt.fa")
            row["shared_in_source_frame"] = _source_frame(raw, seqs, pid, c["sequence"])
            _log(
                f"{group} / {assembly}: {kind} trial retained {row['tips']} copies, "
                f"{row['shared_codons']} shared candidate codons; coverage {row['coverage']}."
            )
    return rows


def _shared_columns(seqs, pid):
    """Yield base offsets callable in the candidate and at least two other samples."""

    def called(c):
        return len(c) == 3 and set(c) <= set("ACGT") and c not in {"TAA", "TAG", "TGA"}

    seq = seqs.get(pid, "")
    return [
        i
        for i in range(0, len(seq), 3)
        if called(seq[i : i + 3])
        and len(
            {
                p.split("__", 1)[0]
                for p, s in seqs.items()
                if p.split("__", 1)[0] != pid.split("__", 1)[0] and called(s[i : i + 3])
            }
        )
        >= 2
    ]


def _shared(seqs, pid):
    return len(_shared_columns(seqs, pid))


def _source_frame(raw, final, pid, sequence):
    # Only assign a frame when both the original bases and the retained columns
    # map exactly. Ambiguous mappings remain visible as unassessed.
    runs = [
        {
            "snapshots": [
                {"stage": "alignment", "records": raw},
                {"stage": "final_export", "records": final},
            ]
        }
    ]
    trace = _trace_post(runs, pid, sequence, None)
    if trace is None:
        return "unassessed"
    original = {col: offset for offset, col in trace[0].items()}
    return sum(original[i] % 3 == 0 for i in _shared_columns(final, pid))


def _run(args):
    if (
        args.threads < 1
        or args.timeout <= 0
        or args.max_genomic_candidates not in (1, 2)
    ):
        raise TwigError(
            "Targeted rescue requires positive threads and timeout, and a candidate limit of 1 or 2"
        )
    baseline = args.aligned.resolve()
    signature = json.loads((baseline / "run.json").read_text())["signature"]
    prepared = Path(signature["prepared"])
    prep = upgrade_receipt(json.loads((prepared / "prepare.json").read_text()))
    if pin := signature["code_and_tools"].get("reference_context"):
        _locked_path(prepared / "prepare.json", pin)
    pairs = _targets(args, signature["groups"], prep["assemblies"])
    roster = _locked_path(Path(prep["sample_manifest"]), prep["sample_manifest_sha256"])
    if any((r.get("genetic_code") or "1") != "1" for r in _sample_rows(roster, set())):
        raise TwigError("Targeted rescue currently supports nuclear genetic code 1")
    panel, policy, _, pin = _load_panel(
        Namespace(prepared=prepared, groups=list(dict.fromkeys(g for g, t in pairs)))
    )
    if policy != signature["coverage"] or pin != signature["selection_sha256"]:
        raise TwigError(
            "Prepared selection or coverage policy differs from the baseline"
        )
    executable = shutil.which(str(args.miniprot or "miniprot"))
    if not executable:
        raise TwigError("Install miniprot or supply its path with --miniprot")
    root = args.outdir.resolve()
    root.mkdir(parents=True, exist_ok=False)
    cache = (args.cache_dir or root / "cache").resolve()
    _atomic_json(
        root / "profile.json", dict(schema_version=1, stages=signature["settings"])
    )
    report = dict(
        baseline=str(baseline),
        baseline_sha256=digest_file(baseline / "run.json"),
        prepared_sha256=digest_file(prepared / "prepare.json"),
        profile_sha256=digest_file(root / "profile.json"),
        miniprot=executable,
        miniprot_sha256=digest_file(Path(executable)),
        max_genomic_candidates=args.max_genomic_candidates,
        one_per_locus=getattr(args, "one_per_locus", False),
        targets=pairs,
        chain_reports=[],
        status="running",
    )
    _atomic_json(root / "rescue.json", report)
    started = time.monotonic()
    rows = []
    try:
        from twig.seqlab.frame_table import _baseline_frames, _export_baseline

        report["baseline_frames"] = {}
        for group, assembly in pairs:
            family = json.loads(
                (baseline / "twig-post" / group / "family.json").read_text()
            )
            if pin := _baseline_frames(baseline, group, family):
                report["baseline_frames"][group] = pin
            result = _case(
                args,
                root,
                baseline,
                signature,
                prepared,
                prep,
                panel,
                group,
                assembly,
                executable,
                cache,
            )
            if len(result) == 1 and "kind" not in result[0]:
                _log(
                    f"{group} / {assembly}: {result[0]['status']} ({result[0]['reason']})."
                )
            chains_file = root / group / assembly / "chains.json"
            if chains_file.is_file():
                report["chain_reports"].append(
                    dict(
                        family=group,
                        assembly=assembly,
                        path=str(chains_file.relative_to(root)),
                        sha256=digest_file(chains_file),
                        candidates_sha256=digest_file(
                            chains_file.with_name("candidates.json")
                        ),
                        genome_sha256=prep["assemblies"][assembly]["genome"]["sha256"],
                        family_sha256=digest_file(
                            baseline / "twig-post" / group / "family.json"
                        ),
                    )
                )
            rows.extend(result)
            _write_table(
                root / "comparison.tsv",
                rows,
                "family assembly kind model native_fusion status reason tips coverage retained codon_columns shared_codons shared_in_source_frame original_copies_lost other_copies_gained protein_id alignment".split(),
            )
        report["baseline_frames_sha256"] = _export_baseline(
            root, report["baseline_frames"]
        )
        report["comparison_sha256"] = digest_file(root / "comparison.tsv")
        report["status"] = "completed"
    except Exception as exc:
        report.update(status="failed", error=str(exc))
        raise
    finally:
        report["seconds"] = round(time.monotonic() - started, 2)
        _atomic_json(root / "rescue.json", report)
    _log(
        f"Review {root/'comparison.tsv'}. Pass a selected eligible alignment directory to twig infer-gtrees."
    )
    return root
