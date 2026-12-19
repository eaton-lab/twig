#!/usr/bin/env python

"""Trim and filter sequences for macse alignment.

Command
-------
$ twig macse-prep -i CDS -o OUT/ID.nt.fa

Output
------
- OUT/ID.trim.nt.fa
- OUT/ID.trim.nt.fa.info.tsv
"""

import csv
import json
import re
import subprocess
import sys
from dataclasses import asdict, dataclass
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import List

import numpy as np
from loguru import logger

from twig.locus.annotation import _unique_fasta
from twig.seqlab.alignment_products import _start_stage
from twig.seqlab.enrichment_options import _validate_trim
from twig.seqlab.isoform_naming import groups_from_naming_rules, groups_from_parent_map
from twig.utils.exceptions import TwigError
from twig.utils.logger_setup import set_log_level
from twig.utils.provenance import (
    capture_artifact,
    provenance_workflow,
    record_event,
    record_stage,
    run_command,
)
from twig.utils.provenance_schema import _atomic_json, digest_file

BIN = Path(sys.prefix) / "bin"
BIN_MACSE = str(BIN / "macse")


def parse_bool(value: str) -> bool:
    """Parse 'true'/'false' tokens from MACSE trim_info output."""
    norm = str(value).strip().lower()
    if norm == "true":
        return True
    if norm == "false":
        return False
    raise ValueError(f"expected 'true' or 'false', got: {value!r}")


@dataclass
class TrimInfo:
    name: str
    initial_length: int
    bp_kept: int
    bp_trim: int
    bp_trim_informative: int
    homology_total: float
    homology_internal: float
    passed: bool

    @property
    def informative_bp(self) -> int:
        return max(0, self.initial_length - self.bp_trim_informative)

    @property
    def effective_informative_homolog_bp(self) -> float:
        # primary score (bigger is better)
        return self.informative_bp * float(self.homology_internal)


def get_scores(
    fasta_path: Path,
    use_trim_info: bool = True,
    warn_on_existing_trim_info: bool = False,
    score_source: str = "macse",
):
    """Read scoring evidence for selection within each isoform parent.

    Args
    ----
    fasta_path : Path
        FASTA with optional adjacent trim_info table.
    use_trim_info : bool
        Use existing trim information when available.
    warn_on_existing_trim_info : bool
        Log reuse of scores when a trimming step was skipped.
    score_source : str
        Provenance label when the score table has no method column.

    Returns
    -------
    dict
        Full FASTA headers mapped to trimming and homology metrics.

    Raises
    ------
    OSError
        If the input cannot be read.
    ValueError
        If a metric has an invalid value.
    """
    info_file = None
    if use_trim_info:
        info_file = fasta_path.with_suffix(fasta_path.suffix + ".trim_info")
        # MACSE trim writes {outpath}.trim_info while sequences are read from
        # {outpath}.tmp.trimmed.nt.fa. Detect this naming pattern and resolve it.
        if not info_file.exists() and fasta_path.name.endswith(".tmp.trimmed.nt.fa"):
            base_name = fasta_path.name[: -len(".tmp.trimmed.nt.fa")]
            candidate = fasta_path.parent / f"{base_name}.trim_info"
            if candidate.exists():
                info_file = candidate
    scores = {}
    if info_file and info_file.exists():
        if warn_on_existing_trim_info:
            logger.warning(
                f"using existing trim info file without running trimming: {info_file}"
            )
        capture_artifact(info_file, "trim_scores")
        with open(info_file, "r") as datain:
            for score in csv.reader(datain, delimiter=";"):
                if score:
                    # skip header
                    if score[0] == "seqName":
                        continue
                    if len(score) > 8 and score[8] == "homolog-blocks":
                        score_source = score[8]
                    info = TrimInfo(
                        name=str(score[0]),
                        initial_length=int(score[1]),
                        bp_kept=int(score[2]),
                        bp_trim=int(score[3]),
                        bp_trim_informative=int(score[4]),
                        homology_internal=float(score[5]),
                        homology_total=float(score[6]),
                        passed=parse_bool(score[7]),
                    )
                    scores[str(info.name)] = info
    else:
        logger.warning(
            "no info file detected, falling back to selecting the longest length isoforms"
        )
        seqs = parse_fasta(fasta_path)
        for name, seq in seqs.items():
            length = len(seq.replace("-", ""))  # in case it is aligned
            scores[name] = TrimInfo(
                name=name,
                initial_length=length,
                bp_kept=length,
                bp_trim=0,
                bp_trim_informative=0,
                homology_total=1.0,
                homology_internal=1.0,
                passed=True,
            )
    record_event(
        "trim_scores",
        "metrics",
        scores={name: asdict(value) for name, value in scores.items()},
        source=score_source if info_file and info_file.exists() else "length_fallback",
    )
    return scores


def get_patterns_dict_from_split(
    split: str, split_file: Path, imap: dict[str, list[str]]
):
    """Return dict mapping {group-name: regex-pattern} for each imap group."""
    patterns = {}
    if split_file:
        if split_file.is_file() and split_file.exists():
            with open(split_file, "r") as datain:
                for line in datain.readlines():
                    if line:
                        # it should be fine if header is present, just a key with no matches...

                        # parse regex file line
                        name, delim, *x = line.strip().split()
                        delim = delim.strip("'").strip('"')
                        idx = int(x[0]) if x else 1

                        # store the {name: (regex, key)}
                        patterns[str(name)] = (delim, idx)

            # if using split_file then a pattern must be present for every sequence
            if len(imap) > 1:
                diff = set(imap) - set(patterns)
                if any(diff):
                    raise TwigError(
                        f"split-file tsv does not contain the following (-d) delimited names from the input: [{diff}]"
                    )
            else:
                diff = set(imap["ALL-SEQUENCES"]) - set(patterns)
                if any(diff):
                    raise TwigError(
                        f"split-file tsv does not contain the following sequence names from the input: [{diff}]"
                    )
        else:
            raise TwigError(f"split file is malformed: {split_file}")
    else:
        if split:
            patterns = {i: (str(split[0]), int(split[1])) for i in imap}
        else:
            patterns = {i: ("", 0) for i in imap}
    return patterns


def get_groups_from_split(
    split: list[str, int], split_file: Path, imap: dict[str, list[str]]
):
    # get patterns dict {str: re.compile} of {group: regex}
    patterns = get_patterns_dict_from_split(split, split_file, imap)

    # iterate over (assembly-group, regular expression) tuples
    observed = set()
    groups = {}
    for assembly_group, (delim, idx) in patterns.items():
        # select only the sequences in this assembly_group
        subgroup = imap.get(assembly_group)
        # logger.warning((assembly_group, delim, idx, subgroup))

        # skip if this locus does not contain this subgroup
        if not subgroup:
            continue

        # apply this groups specific regular expression to find isoforms
        for sname in subgroup:
            # sanity check
            if sname in observed:
                raise ValueError(
                    f"{sname} matched to more than one group. Check your delim pattern."
                )
            observed.add(sname)

            # get the group key (up one group)
            group_key = None
            if delim:
                parts = sname.split(delim)
                parts_left_of_nth = parts[:idx]
                group_key = delim.join(parts_left_of_nth)

            # if no key split from name then use full name (no collapse)
            if not group_key:
                group_key = sname

            # store group results
            if group_key in groups:
                groups[group_key].append(sname)
            else:
                groups[group_key] = [sname]
    return groups


def parse_fasta(inpath: Path, *, require_unique_ids: bool = False) -> dict[str, str]:
    """Read CDS records keyed by their full FASTA headers.

    Args
    ----
    inpath : Path
        Input FASTA path.
    require_unique_ids : bool
        Retained for compatibility. All inputs require unique first tokens.

    Returns
    -------
    dict of str to str
        Nucleotide sequence for each full header.

    Raises
    ------
    TwigError
        If strict ID validation encounters a missing or repeated ID.
    OSError
        If the input cannot be read.
    """
    return dict(_unique_fasta(inpath))


def filter_by_selection(
    nt_fa: Path,
    outpath: Path,
    subsample: list[str],
    exclude: list[str],
    *,
    require_unique_ids: bool = False,
) -> tuple[Path, list[str]]:
    """Subsample or remove sequences before trimming.

    Args
    ----
    nt_fa : Path
        Input nucleotide FASTA.
    outpath : Path
        Output path used to name the intermediate FASTA.
    subsample : list of str or None
        Patterns identifying the records to keep.
    exclude : list of str or None
        Patterns identifying the records to exclude.
    require_unique_ids : bool
        Require unique first tokens in the original FASTA headers.

    Returns
    -------
    tuple of Path and list of str
        Selected FASTA path and excluded headers.

    Raises
    ------
    TwigError
        If strict ID validation encounters a missing or repeated ID.
    OSError
        If the input or intermediate FASTA cannot be accessed.
    re.error
        If a selection pattern is malformed.
    """
    # parse trimmed fasta file
    handle = outpath.with_suffix(outpath.suffix + ".tmp")
    filtered = []
    seqs = parse_fasta(nt_fa, require_unique_ids=require_unique_ids)

    # expand exclude list of names/globs to select all name matches
    matched = []
    names = list(seqs)
    if exclude:
        patterns = [re.compile(p) for p in exclude]
        matched = [s for s in names if any(r.search(s) for r in patterns)]
    if subsample:
        patterns = [re.compile(p) for p in subsample]
        matched = [s for s in names if any(r.search(s) for r in patterns)]
        matched = list(set(names) - set(matched))

    # exclude if user-excluded
    if matched:
        with open(handle, "w") as hout:
            for name in sorted(seqs):
                if name in matched:
                    logger.debug(f"{name} excluded by user args")
                    filtered.append(name)
                else:
                    hout.write(f">{name}\n{seqs[name]}\n")
        return handle, filtered
    return nt_fa, filtered


def parse_imap(
    seqs: dict[str, str], delim: str, delim_idxs: list[int], delim_join: str
) -> dict[str, list[str]]:
    if delim is None:
        imap = {i: [i] for i in sorted(seqs)}
        # imap = {"ALL-SEQUENCES": sorted(seqs)}
    else:
        imap = {}
        for name in seqs:
            parts = name.split(delim)
            new_name = delim.join([parts[i] for i in delim_idxs])
            if new_name not in imap:
                imap[new_name] = [name]
            else:
                imap[new_name].append(name)
    # logger.debug(f"imap = {imap}")
    return imap


def call_macse_trim_non_homologous_fragments(
    cds_fasta: Path,
    min_homology_to_keep_seq: float,
    min_internal_homology_to_keep_seq: float,
    min_cov: int,
    min_trim_ext: int,
    min_trim_in: int,
    min_mem_length: int,
    outpath: str,
    verbose: bool,
    # kwargs: ...,
):
    """Run macse 'trimNonHomologousFragments' on a CDS fasta.

    Parameters
    ----------
    ...

    Command
    -------
    >>> macse -prog trim... -seq CDS.fa ... -out_NT CDS.trim.fa
    """
    cmd = [
        BIN_MACSE,
        "-prog",
        "trimNonHomologousFragments",
        "-seq",
        str(cds_fasta),
        "-min_homology_to_keep_seq",
        str(min_homology_to_keep_seq),
        "-min_internal_homology_to_keep_seq",
        str(min_internal_homology_to_keep_seq),
        "-min_cov",
        str(min_cov),
        "-min_trim_ext",
        str(min_trim_ext),
        "-min_trim_in",
        str(min_trim_in),
        "-min_MEM_length",
        str(min_mem_length),
        "-out_NT",
        f"{outpath}.tmp.trimmed.nt.fa",
        "-out_AA",
        f"{outpath}.tmp.trimmed.aa.fa",
        "-out_trim_info",
        f"{outpath}.trim_info",
        "-out_mask_detail",
        f"{outpath}.tmp.trimmed.mask",
    ]
    logger.info(f"trimming {cds_fasta}")
    logger.debug(" ".join(cmd))
    if verbose:
        proc = run_command(cmd, stderr=sys.stderr)
    else:
        proc = run_command(
            cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
        )
    if proc.returncode:
        raise TwigError(
            f"MACSE trim exited with code {proc.returncode}: {proc.stderr or 'see command diagnostics'}"
        )
    return outpath.with_suffix(outpath.suffix + ".tmp.trimmed.nt.fa")


def filter_sequences(
    nt_fa: Path,
    outpath: Path,
    delim: str,
    delim_idxs: List[int],
    delim_join: str,
    split: tuple[str, int],
    split_file: Path,
    min_length: int,
    min_count: int,
    pre_filtered_count: int = 0,
    use_trim_info: bool = True,
    warn_on_existing_trim_info: bool = False,
    naming_rules: Path | None = None,
    parent_map: Path | None = None,
    homolog_ranking: dict | None = None,
    clear_rejected_output: bool = False,
    locus_records: dict | None = None,
) -> None:
    """Write retained sequences using the existing homology-based ranking.

    Args
    ----
    nt_fa : Path
        Input CDS FASTA, typically after trimming.
    outpath : Path
        Destination for retained CDS records.
    delim : str
        Delimiter used to scope legacy rules by assembly.
    delim_idxs : list of int
        Indices that identify the assembly in the legacy header split.
    delim_join : str
        Separator for joining those assembly tokens.
    split : tuple of str and int
        Legacy global isoform delimiter and index.
    split_file : Path
        Optional legacy file of per-assembly delimiter rules.
    min_length : int
        Minimum nucleotide length of a retained CDS.
    min_count : int
        Minimum number of CDS records required to write an output.
    pre_filtered_count : int
        Number of records previously removed by user selection.
    use_trim_info : bool
        Read MACSE homology and trimming scores when available.
    warn_on_existing_trim_info : bool
        Warn when reusing an existing trim score file.
    naming_rules : Path, optional
        Reviewed assembly-specific regex rules for namespaced inputs.
    parent_map : Path, optional
        Explicit sample, contig and parent gene assignments by protein ID.
    homolog_ranking : dict, optional
        Independent-assembly and external-reference supported bases for the experimental method.
    clear_rejected_output : bool
        Archive and clear an older output if a forced run rejects the family.
    locus_records : dict, optional
        Verified copy-level rankings and within-parent protection decisions.

    Returns
    -------
    None

    Raises
    ------
    TwigError
        If grouping rules are invalid.
    OSError
        If an input or output cannot be accessed.
    """
    # keep track of sequences filtered-by
    f = {
        "copy_switch": 0,
        "homology": 0,
        "min_length": 0,
        "isoform": 0,
        "user": pre_filtered_count,
    }

    # -----------------------------------------------------------
    # parse input sequence fasta to dict
    # {assemblyA-gene1: AAA..., assemblyA-gene2: AAA..., ...}
    seqs = parse_fasta(nt_fa, require_unique_ids=parent_map is not None)

    # -----------------------------------------------------------
    # assign sequences to subgroups to either split/regex globally or to each assembly
    # parse assembly-gene names to dict {}
    # orig = [assemblyA-gene1, assemblyA-gene2, assemblyB-gene1, assemblyB-gene2]
    # imap = {assemblyA: [assemblyA-gene1, assemblyA-gene2], assemblyB: [...], ...}
    explicit_groups = naming_rules is not None or parent_map is not None
    if not explicit_groups:
        imap = parse_imap(seqs, delim, delim_idxs, delim_join)

    # -----------------------------------------------------------
    # parse sequence info (e.g., homology) if present, else use seq length
    # scores = {assemblyA-gene1: 0.9, assemblyA-gene2: 0.8, ...}
    scores = get_scores(
        nt_fa,
        use_trim_info=use_trim_info,
        warn_on_existing_trim_info=warn_on_existing_trim_info,
        score_source="homolog-blocks" if homolog_ranking is not None else "macse",
    )

    # -----------------------------------------------------------
    # build dict mapping {name: regex} for every name in imap
    if parent_map is not None:
        groups, evidence = groups_from_parent_map(list(seqs), parent_map)
        capture_artifact(parent_map, "isoform_parent_map")
        record_event(
            "isoform_grouping", "metrics", parent_evidence=evidence, groups=groups
        )
    elif naming_rules is not None:
        groups, evidence = groups_from_naming_rules(list(seqs), naming_rules)
        capture_artifact(naming_rules, "isoform_naming_rules")
        record_event(
            "isoform_grouping", "metrics", naming_evidence=evidence, groups=groups
        )
    else:
        groups = get_groups_from_split(split, split_file, imap)

    if locus_records:
        # Subdivide each existing group independently. A shared reference hit
        # cannot merge records from different native or assembler parents.
        protected = {}
        for key, members in groups.items():
            for name in members:
                row = locus_records[name.split()[0]]
                part = json.dumps([key, row["protect"]]) if row["protect"] else key
                protected.setdefault(part, []).append(name)
                record_event(
                    "locus_evidence",
                    "metrics",
                    sequence_id=name,
                    support=row["support"],
                    candidate_copy=row["copy"],
                    flags=row["flags"],
                    protected=bool(row["protect"]),
                    rank=row["rank"],
                )
        groups = protected
    assigned = {name for members in groups.values() for name in members}
    for name in seqs.keys() - assigned:
        record_event(
            "isoform_grouping",
            "exclude",
            sequence_id=name,
            reason="not_assigned_to_group",
        )

    # select a single best in each isoform group
    collapsed = {}
    for group_key, members in groups.items():
        # get scores for group members
        sgroup = [scores[i] for i in members]

        # sort by these keys in this order where higher is better for all
        best_iso = max(
            sgroup,
            key=lambda x: (
                x.passed,
                len(seqs[x.name]) >= min_length if locus_records else True,
                # RNA trials can change the representative within a protected
                # group only after the normal length and homology gates.
                bool(
                    locus_records
                    and locus_records[x.name.split()[0]].get("rna_preferred")
                ),
                locus_records[x.name.split()[0]]["rank"] if locus_records else 0,
                homolog_ranking[x.name] if homolog_ranking is not None else (),
                x.effective_informative_homolog_bp,
                x.homology_internal,
                x.informative_bp,
                x.bp_kept,
                x.name,
            ),
        )

        # report if iso's were collapsed ---------------------------
        kept = best_iso.name if explicit_groups else best_iso.name[len(group_key) :]
        pruned = [i for i in members if i != best_iso.name]

        for removed in pruned:
            record_event(
                "isoform",
                "exclude",
                sequence_id=removed,
                selected=best_iso.name,
                group=group_key,
                scores=asdict(scores[removed]),
                selected_scores=asdict(best_iso),
            )

        # get the leftover parts of names
        rests = pruned if explicit_groups else [p[len(group_key) :] for p in pruned]

        # shorten rests if very long
        if len(rests) > 5:
            rests = rests[:5] + ["..."]

        # report
        if len(members) > 1:
            logger.info(
                f"pruned {len(members) - 1} isoforms: group='{group_key}', kept='{kept}', pruned={rests}"
            )
        else:
            logger.debug(
                f"pruned {len(members) - 1} isoforms: group='{group_key}', kept='{kept}', pruned={rests}"
            )
        # -----------------------------------------------------------
        f["isoform"] += len(members) - 1

        name = best_iso.name
        seq = seqs[name]

        # min length filter
        if len(seq) < min_length:
            logger.info(f"{name} excluded by min_length ({len(seq)})")
            record_event(
                "min_length",
                "exclude",
                sequence_id=name,
                observed=len(seq),
                threshold=min_length,
            )
            f["min_length"] += 1
            continue

        # min homology filter
        if not scores[name].passed:
            logger.info(
                f"{name} excluded by min_homology ({(scores[name].homology_total, scores[name].homology_internal)})"
            )
            record_event(
                "homology", "exclude", sequence_id=name, scores=asdict(scores[name])
            )
            f["homology"] += 1
            continue

        # Hold the selected representative without promoting another
        # potentially chimeric path from the same assembler graph.
        if (
            locus_records
            and locus_records[name.split()[0]].get("copy_switch", {}).get("action")
            == "hold"
        ):
            f["copy_switch"] += 1
            record_event(
                "copy_switch",
                "exclude",
                sequence_id=name,
                reason="conflicting_copy_affinity",
                alternatives=pruned,
            )
            logger.info("Withholding {} for copy-switch review", name)
            continue
        # store passed result for this group
        collapsed[name] = seq

    # filter locus by min count
    if len(collapsed) < min_count:
        if clear_rejected_output and outpath.is_file():
            capture_artifact(outpath, "superseded_output")
            outpath.unlink()
        record_event(
            "min_count",
            "reject_locus",
            observed=len(collapsed),
            threshold=min_count,
            remaining_ids=list(collapsed),
        )
        logger.info(
            f"{len(seqs)} seqs -> {len(collapsed)} seqs, filtered by [min_homology={f['homology']}, min_length={f['min_length']}, isoform-prune={f['isoform']}, copy-switch={f['copy_switch']}, user={f['user']}])"
        )
        logger.warning(
            f"locus has fewer than min_count sequences ({len(collapsed)}). No result written."
        )
        return

    # if not filtered:
    with open(outpath, "w") as hout:
        for uname in sorted(collapsed):
            hout.write(f">{uname}\n{seqs[uname]}\n")

    record_stage(outpath, "sequence_filters")

    # report filtering stats
    mean_length = np.mean([scores[i].bp_kept for i in collapsed])
    mean_trimmed = np.mean([scores[i].bp_trim for i in collapsed])
    mean_homology = np.mean([scores[i].homology_internal for i in collapsed])
    logger.info(
        f"{len(seqs)} seqs -> {len(collapsed)} seqs, filtered by [min_homology={f['homology']}, min_length={f['min_length']}, isoform-prune={f['isoform']}, copy-switch={f['copy_switch']}, user={f['user']}])"
    )
    logger.info(
        f"stats of retained sequences: mean_nt_length={mean_length:.2f}; mean_nt_trimmed={mean_trimmed:.2f}; mean_internal_homology={mean_homology:.2f}"
    )
    # if filtered:
    #     logger.info(f"[{outpath.name}] locus did not pass 'min-count' filter ({len(passed)} < {min_count})")
    #     outpath.unlink()  # keep zero size file?


@provenance_workflow
def run_align_pre(args):
    """Run align-pre while retaining per-run sequence evidence.

    Args
    ----
    args : argparse.Namespace
        Parsed CLI arguments defining inputs, outputs, and filtering thresholds.

    Returns
    -------
    None

    Raises
    ------
    OSError
        If input files cannot be read or results/evidence cannot be written.
    TwigError
        If validation, alignment processing, or locus filtering fails.
    ValueError
        If mutually exclusive options or malformed data are supplied.
    """
    set_log_level(args.log_level)  # , args.log_file)

    method = getattr(args, "trim_method", "macse") or (
        "macse" if args.skip_macse_trim else "homolog-blocks"
    )
    args.trim_method = method
    if getattr(args, "fragment_policy", None) is None:
        args.fragment_policy = "reviewed" if method == "homolog-blocks" else "original"
    dedup = getattr(args, "reuse_identical_cds", False)
    _validate_trim(
        {k.replace("_", "-"): v for k, v in vars(args).items()},
        parents=bool(getattr(args, "isoform_parent_map", None)),
    )
    if method != "homolog-blocks" and getattr(args, "hit_cache", None):
        raise TwigError("--hit-cache requires homolog-blocks")
    if method == "macse" and not args.skip_macse_trim and not Path(BIN_MACSE).is_file():
        raise TwigError(f"MACSE executable missing: {BIN_MACSE}")
    if method != "homolog-blocks" and (
        getattr(args, "prepared", None) or getattr(args, "reference_cache", None)
    ):
        raise TwigError(
            "--prepared and --reference-cache require --trim-method homolog-blocks"
        )

    # check for infile
    if not (args.input.exists() and args.input.is_file()):
        raise IOError(f"{args.input} not found")

    # check mutually exclusive args
    if args.exclude and args.subsample:
        raise ValueError("choose one of --exclude or --subample, but not both")
    naming_rules = getattr(args, "isoform_naming_rules", None)
    parent_map = getattr(args, "isoform_parent_map", None)
    if (
        sum(
            bool(rule)
            for rule in (
                args.isoform_group_split,
                args.isoform_group_rules,
                naming_rules,
                parent_map,
            )
        )
        > 1
    ):
        raise TwigError(
            "choose one of --isoform-group-split, --isoform-group-rules, "
            "--isoform-naming-rules, or --isoform-parent-map"
        )

    # check for outpath outpath and pdir exists
    if args.outpath.is_dir():
        raise IOError("outpath should be a file path not dir")
    if args.outpath.resolve() == args.input.resolve():
        raise TwigError("Input and output CDS files must have distinct paths")
    args.outpath.parent.mkdir(exist_ok=True, parents=True)

    alias_receipt = Path(f"{args.outpath}.trim-aliases.json")
    complete = _start_stage(args, "pre")
    if complete is None:
        return
    # filter sequences by user selection
    nt_fa, f_user = filter_by_selection(
        args.input,
        args.outpath,
        args.subsample,
        args.exclude,
        require_unique_ids=parent_map is not None,
    )

    record_stage(nt_fa, "user_selection")
    locus_records = None
    if path := getattr(args, "locus_evidence", None):
        locus_records = json.loads(path.read_text())["records"]
        if {h.split()[0] for h, _ in _unique_fasta(args.input)} != locus_records.keys():
            raise TwigError("Locus decisions do not match align-pre inputs")
        capture_artifact(path, "locus_evidence")

    # trim sequences
    ranking = None
    if method == "homolog-blocks":
        from twig.seqlab.homolog_blocks import trim_homolog_blocks

        nt_fa, ranking = trim_homolog_blocks(nt_fa, args)
    elif not args.skip_macse_trim:
        from twig.seqlab.trim_aliases import _alias_input, _expand_aliases

        with TemporaryDirectory(dir=args.outpath.parent) as work:
            source, aliases = (
                _alias_input(nt_fa, parent_map, Path(work)) if dedup else (nt_fa, {})
            )
            nt_fa = call_macse_trim_non_homologous_fragments(
                source,
                args.min_homology_full,
                args.min_homology_internal,
                args.min_homology_coverage,
                args.min_trim_length_homology_external,
                args.min_trim_length_homology_internal,
                args.mem_length,
                args.outpath,
                args.verbose,
            )
            if aliases:
                _expand_aliases(args.outpath, aliases, Path(work))

    record_stage(
        nt_fa, f"{method}_trim" if not args.skip_macse_trim else "trim_skipped"
    )

    # filter sequences by prune isoforms, min homology, min length, min cov
    if args.force and method != "homolog-blocks":
        old_blocks = Path(f"{args.outpath}.homolog-blocks.json")
        if old_blocks.is_file():
            capture_artifact(old_blocks, "superseded_homolog_blocks")
            old_blocks.unlink()
        old_review = Path(f"{args.outpath}.fragment-review.tsv")
        if old_review.is_file():
            capture_artifact(old_review, "superseded_fragment_review")
            old_review.unlink()
    filter_sequences(
        nt_fa,
        args.outpath,
        args.assembly_delim,
        args.assembly_delim_idxs,
        args.assembly_delim_join,
        args.isoform_group_split,
        args.isoform_group_rules,
        args.min_retained_nt_length,
        args.min_retained_seqs,
        len(f_user),
        use_trim_info=True,
        warn_on_existing_trim_info=args.skip_macse_trim,
        naming_rules=naming_rules,
        parent_map=parent_map,
        homolog_ranking=ranking,
        locus_records=locus_records,
        clear_rejected_output=args.force,
    )

    if dedup and args.outpath.is_file():
        _atomic_json(
            alias_receipt,
            dict(
                input_sha256=digest_file(args.input),
                parent_map_sha256=digest_file(parent_map),
                output_sha256=digest_file(args.outpath),
                aliases=aliases,
            ),
        )
        capture_artifact(alias_receipt, "macse_alias_crosswalk")
    elif args.force and alias_receipt.is_file():
        capture_artifact(alias_receipt, "superseded_macse_alias_crosswalk")
        alias_receipt.unlink()

    # clean up tmp files
    suffices = [".tmp", ".tmp.trimmed.nt.fa", ".tmp.trimmed.aa.fa", ".tmp.trimmed.mask"]
    if not args.keep:
        for suffix in suffices:
            path = args.outpath.parent / (args.outpath.name + f"{suffix}")
            if path.exists():
                path.unlink()
    logger.info(f"trimmed/filtered sequences written to {args.outpath}")

    complete()


def main():
    from twig.cli.subcommands import get_parser_align_pre

    parser = get_parser_align_pre()
    args = parser.parse_args()
    run_align_pre(args)


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        logger.warning("interrupted by user")
    except Exception as exc:
        logger.error(exc)
