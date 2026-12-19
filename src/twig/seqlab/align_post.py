#!/usr/bin/env python

"""Post-trimming actions

1. optionally subselect samples to keep/exclude
2. convert to AA
3. trim AA columns by gaps, and rows by min overlap, convert back to NT
X. optionally refine alignment
4. mask FS/STOP and write to NT & AA
5. write log

"""

from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import toytree
from loguru import logger

from twig.locus.annotation import _unique_fasta
from twig.seqlab.alignment_products import _start_stage
from twig.seqlab.orthogroup_cds import _coverage_counts, _coverage_rules, _sha256
from twig.utils import TwigError, set_log_level
from twig.utils.provenance import (
    capture_artifact,
    provenance_workflow,
    record_event,
    record_stage,
    run_command,
)

BIN = Path(sys.prefix) / "bin"
BIN_MACSE = str(BIN / "macse")
BIN_TRIMAL = str(BIN / "trimal")
MISSING = set(["-", "N", "n", "?", "."])


def parse_fasta_to_dict(path: str) -> Dict[str, str]:
    """Read full headers and reject ambiguous first-token identifiers."""
    return dict(_unique_fasta(path))


def write_fasta_from_dict(path: Path, seqs: Dict[str, str]) -> None:
    """Write a FASTA dict to file."""
    with open(path, "w") as hout:
        for name, seq in seqs.items():
            hout.write(f">{name}\n{seq}\n")


def build_trimal_id_maps(names: List[str]) -> Tuple[Dict[str, str], Dict[str, str]]:
    """Return {original->temp} and {temp->original} ID maps for trimal-safe headers."""
    orig_to_tmp: Dict[str, str] = {}
    tmp_to_orig: Dict[str, str] = {}
    for idx, name in enumerate(names, start=1):
        tid = f"TRIMAL_{idx:06d}"
        orig_to_tmp[name] = tid
        tmp_to_orig[tid] = name
    return orig_to_tmp, tmp_to_orig


def write_renamed_fasta(src: Path, dst: Path, name_map: Dict[str, str]) -> None:
    """Write FASTA with headers replaced using name_map {old_name: new_name}."""
    seqs = parse_fasta_to_dict(src)
    out: Dict[str, str] = {}
    for name, seq in seqs.items():
        if name not in name_map:
            raise TwigError(f"missing header in remap table: {name}")
        out[name_map[name]] = seq
    write_fasta_from_dict(dst, out)


def restore_trimal_headers(
    seqs: Dict[str, str], tmp_to_orig: Dict[str, str]
) -> Dict[str, str]:
    """Return sequence dict with temporary trimal IDs replaced by original headers."""
    restored: Dict[str, str] = {}
    for tname, seq in seqs.items():
        if tname not in tmp_to_orig:
            raise TwigError(f"unexpected trimal ID not found in mapping table: {tname}")
        oname = tmp_to_orig[tname]
        if oname in restored:
            raise TwigError(f"duplicate restored header after trimal remap: {oname}")
        restored[oname] = seq
    return restored


def get_alignment_stats(seqs: Dict[str, str], stage: str) -> Tuple[int, int]:
    """Return (nseqs, seqlen) for aligned fasta-like dict, else raise TwigError."""
    if not seqs:
        raise TwigError(f"no sequences remain after {stage}")
    lengths = {len(s) for s in seqs.values()}
    if len(lengths) != 1:
        raise TwigError(f"sequences are not aligned after {stage} (variable lengths)")
    return len(seqs), lengths.pop()


def get_stage_removed(
    prev_names: List[str], next_names: List[str], stage: str
) -> List[str]:
    """
    Return names removed between adjacent pipeline stages, preserving prev_names order.

    Enforces pipeline monotonicity: the next stage cannot introduce new sequence IDs.
    """
    prev_set = set(prev_names)
    next_set = set(next_names)
    added = next_set - prev_set
    if added:
        preview = sorted(added)[:5]
        raise TwigError(f"{stage} introduced unexpected sequence IDs: {preview}")
    return [name for name in prev_names if name not in next_set]


def run_checked(cmd: List[str], step: str):
    """Run subprocess command and raise TwigError with stderr/stdout on failure."""
    proc = run_command(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if proc.returncode:
        msg = (proc.stderr or proc.stdout or "unknown error").strip()
        raise TwigError(f"{step} failed: {msg}")
    return proc


# def call_macse_refine_alignment(data: Path, outprefix: str, max_iter: int, verbose: bool):
#     """Run Alignment step with default settings"""
#     cmd = [
#         BIN_MACSE, "-prog", "refineAlignment",
#         "-align", str(data),
#         "-out_NT", f"{outprefix}.tmp.rmsa.nt.fa",
#         "-out_AA", f"{outprefix}.tmp.rmsa.aa.fa",
#         "-max_refine_iter", str(max_iter),
#     ]
#     logger.info("refining alignment")
#     logger.debug(f"[{data.name}] " + " ".join(cmd))
#     if verbose:
#         proc = run_command(cmd, stderr=sys.stderr, check=True)
#     else:
#         proc = run_command(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
#     if proc.returncode:
#         raise Exception(proc.stderr)
#     return outprefix.with_suffix(outprefix.suffix + ".tmp.rmsa.nt.fa")


def filter_by_selection(
    fasta: Path,
    outprefix: Path,
    exclude: List[str],
    subsample: List[str],
    subsample_tree: Path,
) -> Tuple[Path, List[str]]:
    """Optionally filter aligned sequences by regex include/exclude or tree tips."""
    seqs = parse_fasta_to_dict(fasta)

    # raise an exception if not aligned
    lengths = [len(i) for i in seqs.values()]
    if not len(set(lengths)) == 1:
        raise TwigError("input contains sequences of variable lengths (not aligned)")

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
    if subsample_tree:
        tree_tips = set(toytree.tree(subsample_tree).get_tip_labels())
        tips_missing_in_fasta = sorted(tree_tips - set(names))
        for tip in tips_missing_in_fasta:
            logger.warning(f"{tip} present in --subsample-tree but missing in fasta")
        matched = list(set(names) - tree_tips)
        for name in sorted(matched):
            logger.info(f"{name} excluded because absent from --subsample-tree tips")

    # keep only sequences that match the selection
    filtered = []
    keep = {}
    for name, seq in seqs.items():
        if name in matched:
            logger.debug(f"{name} excluded by user include/exclude args")
            filtered.append(name)
        else:
            keep[name] = seq

    # write output
    out = outprefix.with_suffix(outprefix.suffix + ".post")
    with open(out, "w") as hout:
        for uname in keep:
            hout.write(f">{uname}\n{keep[uname]}\n")
    record_stage(out, "user_selection")
    return out, filtered


def _codon_bounds(rows, half, fraction):
    """Find outer supported codons without moving any internal columns."""
    widths = {len(row) for row in rows.values()}
    if len(widths) != 1 or not 0 <= fraction <= 1 or half < 0:
        raise TwigError("Invalid alignment or edge parameters")
    width = widths.pop()
    if not width or width % 3:
        raise TwigError("Edge fallback requires a rectangular codon alignment")
    # Count complete called codons, keeping MACSE markers and ambiguous
    # bases unchanged in the returned interval. Only outer flanks may go.
    counts = np.zeros(width // 3, dtype=np.int64)
    for row in rows.values():
        bases = np.frombuffer(row.upper().encode("ascii"), dtype="S1")
        counts += np.isin(bases, [b"A", b"C", b"G", b"T"]).reshape(-1, 3).all(axis=1)
    sums = np.r_[0, np.cumsum(counts)]
    ix = np.arange(len(counts))
    left = np.maximum(0, ix - half)
    right = np.minimum(len(counts), ix + half + 1)
    good = np.flatnonzero(
        (counts > 0)
        & ((sums[right] - sums[left]) >= fraction * len(rows) * (right - left))
    )
    if not len(good):
        best = float(np.max((sums[right] - sums[left]) / (len(rows) * (right - left))))
        record_event(
            "edge_trim",
            "reject_locus",
            reason="no_supported_codon_window",
            peak_window_coverage=best,
            required=fraction,
            half_window=half,
        )
        raise TwigError(
            f"No supported terminal codon window (best {best:.3%}, required {fraction:.3%}); inspect the alignment"
        )
    return int(3 * good[0]), int(3 * (good[-1] + 1))


def _trim_edges(path, rows, args):
    try:
        return call_macse_trim_alignment(
            path, args.edge_window_size, args.edge_min_coverage
        )
    except TwigError as error:
        if not getattr(
            args, "edge_index_fallback", False
        ) or "java.lang.StringIndexOutOfBoundsException" not in str(error):
            raise
        start, end = _codon_bounds(rows, args.edge_window_size, args.edge_min_coverage)
        out = path.with_suffix(path.suffix + ".codon-edges")
        with out.open("w") as stream:
            for name, row in rows.items():
                stream.write(f">{name}\n{row[start:end]}\n")
        logger.warning(
            "MACSE edge indexing failed; using input NT columns {}–{}", start + 1, end
        )
        record_event(
            "edge_trim",
            "codon_bounds",
            start_nt=start + 1,
            end_nt=end,
            error=str(error),
        )
        record_stage(out, "edge_trim")
        return out


def call_macse_trim_alignment(
    msa_nt: Path, edge_trim_window_size: int, edge_trim_min_coverage: float
):
    """..."""
    out_nt = msa_nt.with_suffix(msa_nt.suffix + ".edge_trimmed")
    out_info = msa_nt.with_suffix(msa_nt.suffix + ".edge_trimmed.info")
    cmd = [
        BIN_MACSE,
        "-prog",
        "trimAlignment",
        "-align",
        str(msa_nt),
        "-respect_first_RF_ON",
        "-half_window_size",
        str(edge_trim_window_size),
        "-min_percent_NT_at_ends",
        str(edge_trim_min_coverage),
        "-out_trim_info",
        str(out_info),
        "-out_NT",
        str(out_nt),
    ]
    logger.debug(" ".join(cmd))
    run_checked(cmd, "MACSE trimAlignment")
    record_stage(out_nt, "edge_trim")
    return out_nt


def call_macse_export_pre(msa_nt: Path):
    """Export paired, aligned NT and AA before trimAl masking.

    Args
    ----
    msa_nt : Path
        Edge-trimmed MACSE alignment.

    Returns
    -------
    tuple[Path, Path]
        Original AA and NT exports in the same codon-column coordinate system.

    Raises
    ------
    TwigError
        If MACSE cannot export the alignment.
    """
    out_nt = msa_nt.with_suffix(msa_nt.suffix + ".null")
    out_aa = msa_nt.with_suffix(msa_nt.suffix + ".translated")
    cmd = [
        BIN_MACSE,
        "-prog",
        "exportAlignment",
        "-align",
        str(msa_nt),
        "-out_NT",
        str(out_nt),
        "-out_AA",
        str(out_aa),
    ]

    # write the NT and AA files
    run_checked(cmd, "MACSE exportAlignment (pre-trimal)")

    return out_aa, out_nt


def _mask_trimal_row(name, aa, nt, source):
    """Mask whole codons before degapping and record their original coordinates."""
    if len(nt) != 3 * len(aa):
        raise TwigError(f"{name}: MACSE AA and NT exports have inconsistent widths")
    sites = [
        i
        for i, residue in enumerate(aa)
        if residue in "*!" or any(c in "*!" for c in nt[3 * i : 3 * i + 3])
    ]
    if not sites:
        return aa, nt.replace("-", "")

    codons = [nt[i : i + 3] for i in range(0, len(nt), 3)]
    retained = [i for i, codon in enumerate(codons) if codon != "---"]
    offsets = {i: rank for rank, i in enumerate(retained)}
    # Edge trimming can remove whole alignment columns AND different terminal
    # bases per sequence. Match intact codon tokens, never a guessed global offset.
    columns = [i for i in range(0, len(source), 3) if source[i : i + 3] != "---"]
    old = "".join(source[i : i + 3] for i in columns).upper()
    new = "".join(codons[i] for i in retained).upper()
    starts = []
    pos = old.find(new) if new else -1
    while pos >= 0:
        if pos % 3 == 0:
            starts.append(pos // 3)
        pos = old.find(new, pos + 1)
    residues = list(aa)
    masks = []
    for i in sites:
        candidates = [
            columns[start + offsets[i]] + 1 for start in starts if i in offsets
        ]
        masks.append(
            dict(
                edge_nt_start_1based=3 * i + 1,
                original_codon=codons[i],
                original_aa=residues[i],
                input_nt_starts_1based=candidates,
            )
        )
        residues[i], codons[i] = "X", "NNN"
    # Multiple/empty candidate positions are explicit for repetitive or
    # unmappable rows. The original aligned input and both exports are archived.
    record_event(
        "trimal",
        "mask_codons",
        sequence_id=name,
        masks=masks,
        replacement_aa="X",
        replacement_nt="NNN",
        coordinate_system="1-based nucleotide columns of align-post input and edge export",
    )
    return "".join(residues), "".join(codons).replace("-", "")


def call_trimal(
    msa_aa: Path,
    iso_nt: Path,
    trimal_resoverlap: float,
    trimal_seqoverlap: float,
    trimal_algorithm: str,
    *,
    source_alignment: Dict[str, str],
):
    """Run trimAl with codon-synchronized working copies and restore original IDs.

    Args
    ----
    msa_aa, iso_nt : Path
        Paired MACSE AA and aligned NT exports.
    trimal_resoverlap, trimal_seqoverlap : float
        Residue and sequence overlap thresholds.
    trimal_algorithm : str
        Column trimming algorithm.
    source_alignment : dict[str, str]
        Aligned NT input to align-post, before any edge trimming.

    Returns
    -------
    tuple[Path, list[str], int]
        Trimmed NT path, excluded IDs and retained nucleotide width.

    Raises
    ------
    TwigError
        If exports disagree, trimAl fails, or filtering leaves no sequences.
    """
    # trimal can truncate headers at ':' / ',' / whitespace; remap to temporary IDs first.
    aa_seqs = parse_fasta_to_dict(msa_aa)
    nt_seqs = parse_fasta_to_dict(iso_nt)
    aa_names = list(aa_seqs.keys())
    nt_names = list(nt_seqs.keys())
    aa_set = set(aa_names)
    nt_set = set(nt_names)
    if aa_set != nt_set:
        only_aa = sorted(aa_set - nt_set)
        only_nt = sorted(nt_set - aa_set)
        raise TwigError(
            "AA/NT headers differ before trimal remap: "
            f"AA-only={only_aa[:5]} NT-only={only_nt[:5]}"
        )

    orig_to_tmp, tmp_to_orig = build_trimal_id_maps(aa_names)
    record_event("trimal", "id_mapping", original_to_temporary=orig_to_tmp)
    safe_aa = msa_aa.with_suffix(msa_aa.suffix + ".safe")
    safe_nt = iso_nt.with_suffix(iso_nt.suffix + ".safe")
    with safe_aa.open("w") as aa_out, safe_nt.open("w") as nt_out:
        for name, temp in orig_to_tmp.items():
            aa, nt = _mask_trimal_row(
                name, aa_seqs[name], nt_seqs[name], source_alignment[name]
            )
            aa_out.write(f">{temp}\n{aa}\n")
            nt_out.write(f">{temp}\n{nt}\n")
    logger.debug(
        f"remapped {len(orig_to_tmp)} sequence headers to temporary trimal-safe IDs"
    )

    out_nt = msa_aa.with_suffix(msa_aa.suffix + ".in_trimmed.backtranslated")
    cmd = [
        BIN_TRIMAL,
        "-in",
        str(safe_aa),
        "-out",
        str(out_nt),
        "-backtrans",
        str(safe_nt),
        "-fasta",
        "-ignorestopcodon",
        "-resoverlap",
        str(trimal_resoverlap),
        "-seqoverlap",
        str(
            int(100 * trimal_seqoverlap)
        ),  # trimal wants this as an int for some reason
    ]
    if trimal_algorithm:
        cmd += [f"-{trimal_algorithm}"]
    logger.debug(" ".join(cmd))
    # Some trimAl versions return success without writing a FASTA when every
    # row was removed. An old working file must not survive such a retry.
    out_nt.unlink(missing_ok=True)
    result = run_checked(cmd, "trimal backtranslation")
    if not out_nt.exists():
        removed = set(
            re.findall(
                r"Removing sequence '([^']+)' composed only by gaps",
                result.stderr or "",
            )
        )
        if not tmp_to_orig or removed != tmp_to_orig.keys():
            raise TwigError("trimAl returned success without the expected output FASTA")
        out_nt.touch()

    # restore original headers and report filtered names using original IDs.
    post_tmp = parse_fasta_to_dict(out_nt)
    if not post_tmp:
        record_stage(out_nt, "trimal")
        record_event("trimal", "reject_locus", reason="no_sequences_remain")
        raise TwigError("no sequences remain after trimal trimming")
    post_tmp_ids = set(post_tmp.keys())
    filtered_tmp = [tid for tid in orig_to_tmp.values() if tid not in post_tmp_ids]
    filtered = [tmp_to_orig[tid] for tid in filtered_tmp]

    restored = restore_trimal_headers(post_tmp, tmp_to_orig)
    write_fasta_from_dict(out_nt, restored)
    record_stage(out_nt, "trimal")
    trim_len = len(list(restored.values())[0])
    return out_nt, filtered, trim_len


def call_macse_export_alignment_final(
    msa_nt: Path, outprefix: str
):  # , codon_efs, codon_ifs, codon_fst, codon_ist):
    """..."""
    out_nt = outprefix.with_suffix(outprefix.suffix + ".nt.fa")
    out_aa = outprefix.with_suffix(outprefix.suffix + ".aa.fa")
    cmd = [
        BIN_MACSE,
        "-prog",
        "exportAlignment",
        "-align",
        str(msa_nt),
        "-codonForExternalFS",
        "NNN",  # str(codon_efs),
        "-codonForInternalFS",
        "NNN",  # str(codon_ifs),
        "-codonForFinalStop",
        "NNN",  # str(codon_fst),
        "-codonForInternalStop",
        "NNN",  # str(codon_ist),
        "-out_NT",
        str(out_nt),
        "-out_AA",
        str(out_aa),
    ]
    logger.debug(" ".join(cmd))
    run_checked(cmd, "MACSE exportAlignment (final)")
    record_stage(out_nt, "final_export")
    return out_nt, out_aa


###############################################################################
###############################################################################
###############################################################################


def present_matrix(
    seqs: Dict[str, str], missing=MISSING
) -> Tuple[List[str], np.ndarray]:
    names = list(seqs.keys())
    L = len(seqs[names[0]])
    for n in names[1:]:
        if len(seqs[n]) != L:
            raise ValueError("All sequences must have the same alignment length.")
    arr = np.empty((len(names), L), dtype=np.bool_)
    for i, n in enumerate(names):
        s = seqs[n]
        arr[i] = np.fromiter((c not in missing for c in s), count=L, dtype=np.bool_)
    return names, arr


def overlap_matrix(present: np.ndarray) -> np.ndarray:
    # The maximum shared-site count is the alignment width.
    x = present.astype(np.min_scalar_type(present.shape[1]), copy=False)
    return x @ x.T  # (n,n), diagonal = present counts


def prune_to_pairwise_min_overlap(
    names: List[str],
    overlap: np.ndarray,
    min_ov: int,
    present_counts: np.ndarray | None = None,
    min_keep: int = 4,
) -> Tuple[List[str], List[Tuple[str, int, str]], bool]:
    """
    Keep a set S such that overlap(i,j) >= min_ov for EVERY i!=j in S.
    Drop one sample at a time until satisfied, or fail (kept < min_keep).

    Returns:
      kept_names,
      removed_log: (removed_name, min_overlap_at_removal, partner_name_at_that_min),
      success: bool
    """
    n = len(names)
    if overlap.shape != (n, n):
        raise ValueError("overlap must be (n,n) matching names length.")

    active = np.ones(n, dtype=bool)
    removed: List[Tuple[str, int, str]] = []

    while active.sum() >= min_keep:
        idx = np.flatnonzero(active)
        sub = overlap[np.ix_(idx, idx)].astype(int, copy=False)

        k = sub.shape[0]
        if k < 2:
            break

        offdiag = ~np.eye(k, dtype=bool)

        # global minimum overlap among remaining pairs (excluding diagonal)
        min_val = sub[offdiag].min()
        if min_val >= min_ov:
            return [names[i] for i in idx], removed, True

        # one worst pair (i,j) achieving min_val
        wi, wj = np.argwhere((sub == min_val) & offdiag)[0]
        gi, gj = int(idx[wi]), int(idx[wj])

        # decide which endpoint to drop:
        # drop the one with smaller mean overlap to others (tie-break: fewer present sites)
        row_sums = sub.sum(axis=1) - np.diag(sub)  # exclude self
        means = row_sums / (k - 1)

        drop_local = wi if means[wi] < means[wj] else wj

        if means[wi] == means[wj] and present_counts is not None:
            pci, pcj = present_counts[gi], present_counts[gj]
            drop_local = wi if pci <= pcj else wj

        drop_global = int(idx[drop_local])
        partner_global = gj if drop_global == gi else gi

        removed.append((names[drop_global], int(min_val), names[partner_global]))
        active[drop_global] = False

    kept = [names[i] for i in np.flatnonzero(active)]
    return kept, removed, False


def filter_by_min_overlap(fasta: Path, min_ov: int, min_samples: int):
    seqs = parse_fasta_to_dict(fasta)
    if not seqs:
        raise TwigError("no sequences remain before min-overlap filtering")
    names, arr = present_matrix(seqs)
    ovarr = overlap_matrix(arr)
    kept, filtered, _ = prune_to_pairwise_min_overlap(
        names, ovarr, min_ov, arr.sum(axis=1), min_samples
    )

    for name, overlap, partner in filtered:
        record_event(
            "min_overlap",
            "exclude",
            sequence_id=name,
            observed=overlap,
            partner=partner,
            threshold=min_ov,
        )

    # write to tmp file
    if filtered:
        out_nt = fasta.with_suffix(fasta.suffix + ".terrace.trimmed")
        with open(out_nt, "w") as hout:
            for uname in seqs:
                if uname in kept:
                    hout.write(f">{uname}\n{seqs[uname]}\n")
        record_stage(out_nt, "min_overlap")
        return out_nt, filtered, kept
    return fasta, filtered, kept


###############################################################################
###############################################################################
###############################################################################


def _retained_samples(names, roster):
    """Recover assembly labels from the sample-scoped IDs written by twig graft."""
    present = set()
    for name in names:
        fields = name.split(maxsplit=1)
        assembly, _, sequence = fields[0].partition("__") if fields else ("", "", "")
        if not sequence or assembly not in roster:
            raise TwigError(f"Coverage requires a sample-scoped Twig ID: {name!r}")
        present.add(roster[assembly] if isinstance(roster, dict) else assembly)
    return present


def _load_coverage(map_path, samples_path):
    """Read coverage with the full prepare roster so @others keeps its meaning."""
    from twig.seqlab.protein_identity import _sample_rows

    pin = _sha256(samples_path)
    roster = {
        r["assembly"]: r.get("sample", r["assembly"])
        for r in _sample_rows(samples_path, set())
    }
    if not roster or _sha256(samples_path) != pin:
        raise TwigError(f"Sample manifest is empty or changed: {samples_path}")
    try:
        rules, map_pin = _coverage_rules(map_path, set(roster.values()))
    except ValueError as error:
        raise TwigError(str(error)) from error
    return (
        roster,
        rules,
        {
            "samples": str(samples_path.resolve()),
            "samples_sha256": pin,
            "min_samples_map": str(map_path.resolve()),
            "min_samples_map_sha256": map_pin,
        },
    )


def _report_coverage(prefix, alignment, names, roster, rules, inputs):
    """Publish coverage separately from the alignment and retain it in provenance."""
    covered_samples = _retained_samples(names, roster)
    counts, failed = _coverage_counts(covered_samples, rules)
    report = {
        **inputs,
        "alignment": str(alignment.resolve()),
        "alignment_sha256": _sha256(alignment),
        "retained_sequences": len(names),
        "retained_samples": sorted(covered_samples),
        "coverage_status": "below_min_samples" if failed else "eligible",
        "failed_coverage_groups": failed,
        "coverage_groups": {
            name: {
                "min_samples": minimum,
                "samples": sorted(samples),
                "retained_samples": sorted(covered_samples & samples),
                "observed": counts[name],
            }
            for name, (minimum, samples) in rules.items()
        },
    }
    output = prefix.with_suffix(prefix.suffix + ".coverage.json")
    output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    capture_artifact(output, "final_assembly_coverage")
    record_event("final_assembly_coverage", "metrics", **report)
    if failed:
        logger.warning(f"Final assembly coverage below minimum for {', '.join(failed)}")
    logger.info(f"Final assembly coverage report written to {output}")


@provenance_workflow
def run_align_post(args, *, local_mask=None, assembly_map=None):
    """Run align-post while retaining per-run sequence evidence.

    Args
    ----
    args : argparse.Namespace
        Parsed CLI arguments defining inputs, outputs, filtering thresholds and
        optional final assembly coverage rules.
    local_mask : dict, optional
        Verified pre-overlap alignment digest, width and one-based inclusive codon
        intervals to remove in the adaptive local post-filter trial.
    assembly_map : dict, optional
        Samples for prepared sample identifiers in the local filter.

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

    # check tools
    if not Path(BIN_MACSE).exists():
        raise TwigError(f"macse binary not found. Checked: {BIN_MACSE}")
    local_post = getattr(args, "local_post", False)
    if local_post and (args.skip_trimal or local_mask is not None):
        raise TwigError("Use local-post alone, without skip-trimal or an adaptive mask")
    bypass = args.skip_trimal or local_post
    if (not bypass) and (not Path(BIN_TRIMAL).exists()):
        raise TwigError(f"trimal binary not found. Checked: {BIN_TRIMAL}")

    # check infiles
    if not (args.input.exists() and args.input.is_file()):
        raise TwigError(f"{args.input} not found")
    if args.subsample_tree and not (
        args.subsample_tree.exists() and args.subsample_tree.is_file()
    ):
        raise TwigError(f"{args.subsample_tree} not found")
    coverage_map = getattr(args, "min_samples_map", None)
    samples_path = getattr(args, "samples", None)
    if bool(coverage_map) != bool(samples_path):
        raise TwigError("Supply --min-samples-map and --samples together")

    # only one or the other allowed
    nargs = len([i for i in [args.exclude, args.subsample, args.subsample_tree] if i])
    if nargs > 1:
        raise TwigError("choose one of --exclude, --subsample, or --subsample-tree")

    # ensure outpath and pdir exists
    if args.out_prefix.is_dir():
        raise TwigError("out-prefix must be a file path prefix, not a directory")
    args.out_prefix.parent.mkdir(exist_ok=True, parents=True)

    complete = _start_stage(args, "post")
    if complete is None:
        return
    ####################################################################

    try:
        # record starting size
        seqs0 = parse_fasta_to_dict(args.input)
        n0, s0 = get_alignment_stats(seqs0, "input parsing")
        logger.debug((n0, s0))
        if coverage_map:
            try:
                roster, coverage_rules, coverage_inputs = _load_coverage(
                    coverage_map, samples_path
                )
            except OSError as error:
                raise TwigError(str(error)) from error
            _retained_samples(seqs0, roster)
            capture_artifact(coverage_map, "min_samples_map")
            capture_artifact(samples_path, "coverage_samples")

        # FILTER TO OPTIONALLY SUBSAMPLE -> tmp.msa.nt.fa
        msa_nt, f_user = filter_by_selection(
            args.input,
            args.out_prefix,
            args.exclude,
            args.subsample,
            args.subsample_tree,
        )
        for sample in f_user:
            logger.info(f"{sample} filtered by user include/exclude args")
        seqs_sel = parse_fasta_to_dict(msa_nt)
        n_sel, s_sel = get_alignment_stats(seqs_sel, "selection filtering")
        names0 = list(seqs0)
        names_sel = list(seqs_sel)
        f_user = get_stage_removed(names0, names_sel, "selection filtering")

        # TRIM TO MIN-GAP EDGES -> tmp.msa.nt.fa
        msa_nt = _trim_edges(msa_nt, seqs_sel, args)
        seqs_edge = parse_fasta_to_dict(msa_nt)
        n_edge, _ = get_alignment_stats(seqs_edge, "edge trimming")
        names_edge = list(seqs_edge)
        f_edge = get_stage_removed(names_sel, names_edge, "edge trimming")
        for sample in f_edge:
            logger.info(f"{sample} filtered by edge trimming")

        # POST TRIMMING/FILTERING OF THE AA ALIGNMENT IN TRIMAL
        if bypass:
            f_trim = []
            trim_len = s_sel
            seqsx = seqs_edge
            nx, sx = n_edge, len(next(iter(seqs_edge.values())))
        else:
            # export as AA for trimming and run trimal to get NT result
            msa_aa, iso_nt = call_macse_export_pre(msa_nt)
            msa_nt, _, trim_len = call_trimal(
                msa_aa,
                iso_nt,
                args.trimal_res_overlap,
                args.trimal_seq_overlap,
                args.trimal_algorithm,
                source_alignment=seqs0,
            )
            seqsx = parse_fasta_to_dict(msa_nt)
            nx, sx = get_alignment_stats(seqsx, "AA/trimal filtering")
            names_trim = list(seqsx)
            f_trim = get_stage_removed(names_edge, names_trim, "trimal filtering")
            for sample in f_trim:
                logger.info(f"{sample} filtered by trimal seqoverlap")
            if trim_len < args.min_retained_nt_length:
                record_event(
                    "min_length",
                    "reject_locus",
                    observed=trim_len,
                    threshold=args.min_retained_nt_length,
                )
                raise TwigError("trimmed length < min_retained_nt_length")
        if bypass:
            names_trim = names_edge
        if local_post:
            from twig.seqlab.local_post import _screen
            from twig.utils.provenance_schema import _atomic_json

            audit = _screen(seqs_edge, roster if coverage_map else assembly_map or {})
            audit.update(sha256=_sha256(msa_nt), input_sha256=_sha256(args.input))
            evidence = Path(str(args.out_prefix) + ".local-post.json")
            _atomic_json(evidence, audit)
            capture_artifact(evidence, "local_post")
            removed = sum(last - first + 1 for first, last in audit["intervals"])
            logger.info(
                "Local homology: {}. Removed {} of {} edge-trimmed codons. Evidence: {}",
                audit.get("reason", audit["status"]),
                removed,
                sx // 3,
                evidence,
            )
            if removed:
                local_mask = {
                    key: audit[key] for key in ("sha256", "width", "intervals")
                }

        if local_mask is not None:
            from twig.seqlab.local_homology import _masked_rows
            from twig.utils.provenance_schema import digest_file

            seqsx = _masked_rows(seqsx, local_mask, digest_file(msa_nt))
            msa_nt = msa_nt.with_suffix(msa_nt.suffix + ".local")
            write_fasta_from_dict(msa_nt, seqsx)
            sx = len(next(iter(seqsx.values())))
            record_stage(msa_nt, "local_homology")
            record_event("local_homology", "remove_codons", **local_mask)

        if sx < args.min_retained_nt_length:
            record_event(
                "min_length",
                "reject_locus",
                observed=sx,
                threshold=args.min_retained_nt_length,
            )
            raise TwigError("trimmed length < min_retained_nt_length")

        # APPLY MIN TERRACE OVERLAP
        msa_nt, f_terrace, kept = filter_by_min_overlap(
            msa_nt, args.min_pair_overlap, args.min_retained_seqs
        )
        if len(kept) < args.min_retained_seqs:
            record_event(
                "min_count",
                "reject_locus",
                observed=len(kept),
                threshold=args.min_retained_seqs,
                remaining_ids=kept,
            )
            raise TwigError(f"N passed samples ({len(kept)}) < min_retained_seqs")
        for sample in f_terrace:
            logger.info(f"{sample[0]} filtered by min overlap")
        names_terrace = kept
        f_terrace_names = [sample[0] for sample in f_terrace]

        # [OPTIONAL] REFINE ALIGNMENT if any sequences were removed
        # if args.refine_alignment and  or (args.refine_alignment_if and filtered):
        #     data = call_macse_refine_alignment(data, args.out_prefix, args.max_iter_refine_alignment, args.verbose)

        # MASK FS,STOP and translate
        out_nt, out_aa = call_macse_export_alignment_final(
            msa_nt, args.out_prefix
        )  # args.codon_int_fs, args.codon_ext_fs, args.codon_final_stop, args.codon_int_stop)
        seqs1 = parse_fasta_to_dict(out_nt)
        n1, s1 = get_alignment_stats(seqs1, "final export")
        names1 = list(seqs1)
        _ = get_stage_removed(names_terrace, names1, "final export")
        if coverage_map:
            _report_coverage(
                args.out_prefix, out_nt, names1, roster, coverage_rules, coverage_inputs
            )

        removed_user = len(f_user)
        removed_edge_trim = len(f_edge)
        removed_trimal = len(f_trim)
        removed_min_overlap = len(f_terrace_names)
        removed_total = len(get_stage_removed(names0, names1, "full pipeline"))
        logger.info(
            "sequence removals by stage: "
            f"user={removed_user}, edge_trim={removed_edge_trim}, trimal={removed_trimal}, min_overlap={removed_min_overlap}, total={removed_total}"
        )
        logger.info(
            f"sequence alignment trimmed from ({n0}, {s0} nt) to ({n1}, {s1} nt)"
        )
        logger.info(f"post-trimmed NT alignment written to {out_nt}")
        logger.info(f"post-trimmed AA alignment written to {out_aa}")

    # clean up tmp files
    finally:
        suffices = [
            ".post",
            ".post.edge_trimmed.translated.in_trimmed.backtranslated.local",
            ".post.edge_trimmed.translated.in_trimmed.backtranslated.local.terrace.trimmed",
            ".post.edge_trimmed.local",
            ".post.edge_trimmed.local.terrace.trimmed",
            ".post.codon-edges.local",
            ".post.codon-edges.local.terrace.trimmed",
            ".post.edge_trimmed",
            ".post.edge_trimmed.info",
            ".post.edge_trimmed.null",
            ".post.edge_trimmed.null.safe",
            ".post.edge_trimmed.translated",
            ".post.edge_trimmed.translated.safe",
            ".post.edge_trimmed.translated.in_trimmed.backtranslated",
            ".post.edge_trimmed.terrace.trimmed",
            ".post.edge_trimmed.translated.in_trimmed.backtranslated.terrace.trimmed",
        ]
        if not args.keep:
            for suffix in suffices:
                path = args.out_prefix.with_suffix(args.out_prefix.suffix + suffix)
                if path.exists():
                    path.unlink()

    complete()


def main():
    from ..cli.subcommands import get_parser_align_post

    parser = get_parser_align_post()
    args = parser.parse_args()
    run_align_post(args)


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        logger.warning("interrupted by user")
    except Exception as exc:
        logger.error(exc)
