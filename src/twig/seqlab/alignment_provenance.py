"""Fingerprint the Twig code used by family alignment and verify legacy receipts."""

import sys
import ast
import hashlib
import json
from importlib.util import resolve_name
from pathlib import Path

from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, digest_file

_STAGE_PARSERS = {
    "get_parser_align_pre",
    "get_parser_align_cds",
    "get_parser_align_post",
}
_STAGE_MODULES = (
    "twig.seqlab.align",
    "twig.seqlab.align_pre",
    "twig.seqlab.align_cds",
    "twig.seqlab.align_post",
)
_CHANGED = "The prior run used different inputs, settings or executables. Use a new output directory."
_CODE_CHANGED = "Alignment code differs from the prior run. Use a new output directory."


def _parser_code(tree):
    """Keep the worker parsers and the module-level names they use."""
    definitions = {}
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            definitions[node.name] = node
        elif isinstance(node, (ast.Import, ast.ImportFrom)):
            definitions.update(
                (alias.asname or alias.name.split(".")[0], node) for alias in node.names
            )
        elif isinstance(node, ast.Assign):
            definitions.update(
                (target.id, node)
                for target in node.targets
                if isinstance(target, ast.Name)
            )
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            definitions[node.target.id] = node
    selected = set()
    pending = [definitions[name] for name in _STAGE_PARSERS]
    while pending:
        node = pending.pop()
        if node in selected:
            continue
        selected.add(node)
        pending.extend(
            definitions[name.id]
            for name in ast.walk(node)
            if isinstance(name, ast.Name)
            and isinstance(name.ctx, ast.Load)
            and name.id in definitions
        )
    return ast.Module(
        body=[node for node in tree.body if node in selected], type_ignores=[]
    )


def _dependencies(tree, package):
    """Find first-party imports, including imports deferred inside functions."""
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            yield from (alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom):
            base = node.module or ""
            if node.level:
                base = resolve_name("." * node.level + base, package)
            yield base
            yield from (f"{base}.{alias.name}" for alias in node.names)


def _alignment_code(source):
    """Pin alignment modules and their local imports without hashing other workflows."""
    pending = list(_STAGE_MODULES)
    checked = set()
    pins = {}
    while pending:
        name = pending.pop()
        parts = name.split(".")
        if parts[0] != "twig" or name in checked:
            continue
        checked.add(name)
        base = source.joinpath(*parts[1:])
        path = base / "__init__.py"
        package = name
        if not path.is_file():
            path = base.with_suffix(".py")
            package = name.rpartition(".")[0]
        if not path.is_file():
            continue
        if len(parts) > 1:
            pending.append(name.rpartition(".")[0])
        content = path.read_bytes()
        tree = ast.parse(content, filename=str(path))
        if name == "twig.cli.subcommands":
            tree = _parser_code(tree)
            content = ast.dump(tree).encode()
        elif name == "twig.seqlab.align":
            # The CLI's resume gate is outside the worker, routing and publication code.
            tree.body = [
                node
                for node in tree.body
                if not (isinstance(node, ast.FunctionDef) and node.name == "run_align")
            ]
            content = ast.dump(tree).encode()
        pins[path.relative_to(source).as_posix()] = hashlib.sha256(content).hexdigest()
        pending.extend(_dependencies(tree, package))
    return pins


def _signature_digest(signature):
    return hashlib.sha256(json.dumps(signature, sort_keys=True).encode()).hexdigest()


def _legacy_code_proof(signature, source):
    """Authenticate the original package before deriving its scoped fingerprints."""
    expected = {
        name: digest
        for name, digest in signature["code_and_tools"].items()
        if name.endswith(".py")
    }
    observed = {
        path.relative_to(source).as_posix(): digest_file(path)
        for path in source.rglob("*.py")
    }
    if not expected or observed != expected:
        raise TwigError(
            f"Legacy resume source at {source} does not match the prior run's pinned Python files"
        )
    return {
        "legacy_signature_sha256": _signature_digest(signature),
        "alignment_code": _alignment_code(source),
    }


def _resume_signature(root, saved, current, legacy_source):
    """Validate compatibility while preserving the signature used by stage checkpoints."""
    if "alignment_code" in saved:
        if saved["alignment_code"] != current["alignment_code"]:
            raise TwigError(_CODE_CHANGED)
        if saved != current:
            raise TwigError(_CHANGED)
        return saved

    # Legacy runs used a package-wide fingerprint. Keep the original signature
    # in run.json so that verified checkpoints retain their original identity.
    scoped = {
        **saved,
        "code_and_tools": {
            k: v for k, v in saved["code_and_tools"].items() if not k.endswith(".py")
        },
    }
    if scoped != {k: v for k, v in current.items() if k != "alignment_code"}:
        raise TwigError(_CHANGED)
    proof_path = root / ".align-code.json"
    if proof_path.is_file():
        proof = json.loads(proof_path.read_text())
    elif legacy_source is not None:
        proof = _legacy_code_proof(saved, Path(legacy_source).resolve())
    else:
        raise TwigError(
            "This run predates scoped resume checks. Supply --resume-source with the original "
            "Twig package directory (src/twig/) to verify its alignment code."
        )
    if not isinstance(proof, dict) or proof.get(
        "legacy_signature_sha256"
    ) != _signature_digest(saved):
        raise TwigError(
            f"{proof_path}: verification record does not match the saved run"
        )
    if proof.get("alignment_code") != current["alignment_code"]:
        raise TwigError(_CODE_CHANGED)
    if not proof_path.is_file():
        _atomic_json(proof_path, proof)
    return saved


def _tool_pins(tools, mafft):
    pins = {}
    if mafft:
        pins["binary:mafft"] = digest_file(Path(mafft))
    for name in tools:
        tool = Path(sys.prefix) / "bin" / name
        if tool.is_file():
            pins["binary:" + name] = digest_file(tool)
    for jar in sorted((Path(sys.prefix) / "share").glob("macse*/*.jar")):
        pins["binary:macse/" + jar.name] = digest_file(jar)
    return pins
