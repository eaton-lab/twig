"""Test saved FastTree splits on independently inferred protein trees."""

import hashlib
import json
import math
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import toytree

from twig.hgt.hgt_evidence import _table
from twig.hgt.tree_drawing import _tips
from twig.locus.annotation import _unique_fasta
from twig.treelab.root_checks import _edges, _side
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

_FIELDS = (
    "query taxon gene tips taxa aligned_aa_columns split_tips shared_aa_columns "
    "FastTree_SH_like IQTREE_same_split IQTREE_SH_aLRT IQTREE_UFBoot"
)


def _checked_bytes(path, checks):
    data = path.read_bytes() if path.is_file() else None
    if data is None or hashlib.sha256(data).hexdigest() != checks.get(path.name):
        raise TwigError(f"Missing or changed IQ-TREE evidence: {path}")
    return data


def _read_cache(folder):
    try:
        data = (folder / "verification.json").read_bytes()
        receipt = json.loads(data)
        if (
            not isinstance(receipt["input_alignments"], dict)
            or not isinstance(receipt["checksums"], dict)
            or not receipt["version"]
        ):
            raise ValueError("missing alignments, checksums or version")
    except (OSError, ValueError, TypeError, KeyError) as exc:
        raise TwigError(f"Invalid IQ-TREE validation receipt at {folder}") from exc
    return receipt, hashlib.sha256(data).hexdigest()


def _replay(folder, receipt, q, alignment, tips_path):
    """Match the exact alignment before using a cached tree or reading its supports."""
    if receipt["input_alignments"][q] != digest_file(alignment):
        raise TwigError(f"{q}: saved IQ-TREE validation used a different alignment")
    if "tip_maps" in receipt and receipt["tip_maps"].get(q) != digest_file(tips_path):
        raise TwigError(f"{q}: saved IQ-TREE validation used a different tip map")
    data = _checked_bytes(folder / f"{q}.treefile", receipt["checksums"])
    if "methods" in receipt:
        method = receipt["methods"].get(q)
        if (
            not isinstance(method, dict)
            or not {"model", "ufboot", "sh_alrt", "seed", "threads"} <= method.keys()
        ):
            raise TwigError(f"{q}: missing IQ-TREE method in validation receipt")
        return data, method
    # Legacy pilot receipts stored the actual inference command in a checksummed log.
    log = _checked_bytes(folder / f"{q}.log", receipt["checksums"]).decode()
    command = next(
        (shlex.split(s[9:]) for s in log.splitlines() if s.startswith("Command: ")), []
    )
    try:
        return data, {
            key: command[command.index(flag) + 1]
            for key, flag in (
                ("model", "-m"),
                ("ufboot", "-B"),
                ("sh_alrt", "-alrt"),
                ("seed", "-seed"),
                ("threads", "-T"),
            )
        }
    except (ValueError, IndexError) as exc:
        raise TwigError(
            f"{q}: cannot establish the settings of the saved IQ-TREE test"
        ) from exc


def _binary(args):
    name = getattr(args, "iqtree", None) or "iqtree2"
    path = shutil.which(name)
    if not path:
        raise TwigError(
            f"IQ-TREE executable unavailable: {name}. Supply its path with --iqtree."
        )
    return str(Path(path).resolve())


def _infer(binary, q, alignment, threads):
    """Isolate intermediate IQ-TREE files from published outputs and source inputs."""
    with TemporaryDirectory(prefix="twig-iqtree-") as tmp:
        wd = Path(tmp)
        (wd / "aligned.fa").symlink_to(alignment.resolve())
        cmd = [
            binary,
            "-s",
            "aligned.fa",
            "-st",
            "AA",
            "-m",
            "LG+G4",
            "-B",
            "1000",
            "-alrt",
            "1000",
            "-seed",
            "12345",
            "-T",
            str(threads),
            "--prefix",
            q,
        ]
        # Keep IQ-TREE's potentially large search log off the Python heap.
        with (wd / "console.log").open("w") as stream:
            result = subprocess.run(
                cmd, cwd=wd, stdout=stream, stderr=subprocess.STDOUT
            )
        treefile = wd / f"{q}.treefile"
        if result.returncode or not treefile.is_file():
            with (wd / "console.log").open("rb") as log:
                log.seek(max(0, (wd / "console.log").stat().st_size - 1500))
                detail = log.read().decode(errors="replace")
            raise TwigError(
                f"IQ-TREE failed for {q} (exit {result.returncode}): {detail}"
            )
        return treefile.read_bytes(), dict(
            model="LG+G4",
            ufboot="1000",
            sh_alrt="1000",
            seed="12345",
            threads=str(threads),
            argv=[Path(binary).name, *cmd[1:]],
        )


def _comparison(root, row, treefile):
    """Compare identical undirected bipartitions on the complete original set of tips."""
    q = row["query"]
    wd = root / "trees" / q
    tips = _tips(wd)
    aa = {h.split()[0]: s.upper() for h, s in _unique_fasta(wd / "aligned.fa")}
    members = set(row["split_tips"].split(","))
    expected = _side(members, set(tips))
    fast_tips, fast_edges = _edges(
        toytree.tree(wd / "tree.nwk", internal_labels="name")
    )
    tested, edges = _edges(toytree.tree(treefile, internal_labels="name"))
    if (
        tested != set(tips)
        or tested != set(aa)
        or tested != fast_tips
        or len({len(s) for s in aa.values()}) != 1
    ):
        raise TwigError(f"{q}: tree, aligned sequences and tip map disagree")
    if not members <= tested or len(expected) < 2 or expected not in fast_edges:
        raise TwigError(f"{q}: saved split is absent from the FastTree tree")
    alrt, boot = "", ""
    if label := edges.get(expected):
        try:
            alrt, boot = map(float, label.split("/"))
            if not all(math.isfinite(v) and 0 <= v <= 100 for v in (alrt, boot)):
                raise ValueError
        except ValueError as exc:
            raise TwigError(
                f"{q}: invalid IQ-TREE dual-support label {label!r}"
            ) from exc
    shared = sum(
        all(c in "ACDEFGHIKLMNPQRSTVWY" for c in col)
        for col in zip(*(aa[k] for k in members))
    )
    return dict(
        query=q,
        taxon=row["taxon"],
        gene=row["gene"],
        tips=len(tips),
        taxa=len({r["taxon"] for r in tips.values()}),
        aligned_aa_columns=len(next(iter(aa.values()))),
        split_tips=",".join(sorted(members)),
        shared_aa_columns=shared,
        FastTree_SH_like=row["sh_local"],
        IQTREE_same_split=int(expected in edges),
        IQTREE_SH_aLRT=alrt,
        IQTREE_UFBoot=boot,
    )


def _validate(root, trees, args, saved=None):
    """Generate or replay selected validation trees and recompute their split evidence."""
    requested = getattr(args, "validate_iqtree", None)
    cache = getattr(args, "iqtree_results", None) or saved
    if not requested and not cache:
        return []
    binary = None
    receipt = {}
    provenance = {}
    if cache:
        receipt, digest = _read_cache(cache)
        provenance["source_receipt_sha256"] = digest
        version = receipt["version"]
        keys = list(receipt["input_alignments"])
    else:
        binary = _binary(args)
        version = subprocess.check_output(
            [binary, "--version"], text=True
        ).splitlines()[0]
        keys = requested
    index = {r["query"]: r for r in trees}
    if not keys or len(set(keys)) != len(keys):
        raise TwigError("Select one or more distinct IQ-TREE query IDs")
    for q in keys:
        row = index.get(q)
        if (
            not re.fullmatch(r"q[0-9]+", q)
            or not row
            or not row["tree"]
            or not row.get("split_tips")
        ):
            raise TwigError(
                f"{q}: choose a query with an inferred tree and a tested split in neighbor-trees.tsv"
            )
    out = root / "iqtree-validation"
    out.mkdir()
    methods, alignments, tip_maps, checks, rows = {}, {}, {}, {}, []
    for q in keys:
        alignment = root / "trees" / q / "aligned.fa"
        tips = alignment.with_name("tips.tsv")
        print(
            f"[hgt-evidence] {q}: {'checking saved' if cache else 'inferring'} IQ-TREE split",
            file=sys.stderr,
            flush=True,
        )
        if cache:
            data, methods[q] = _replay(cache, receipt, q, alignment, tips)
        else:
            data, methods[q] = _infer(
                binary, q, alignment, getattr(args, "iqtree_threads", None) or 1
            )
        path = out / f"{q}.treefile"
        path.write_bytes(data)
        checks[path.name] = digest_file(path)
        alignments[q] = digest_file(alignment)
        tip_maps[q] = digest_file(tips)
        rows.append(_comparison(root, index[q], path))
    _table(out / "split-comparison.tsv", _FIELDS, rows)
    checks["split-comparison.tsv"] = digest_file(out / "split-comparison.tsv")
    (out / "verification.json").write_text(
        json.dumps(
            dict(
                version=version,
                input_alignments=alignments,
                tip_maps=tip_maps,
                methods=methods,
                checksums=checks,
                **provenance,
            ),
            indent=2,
        )
        + "\n"
    )
    return rows
