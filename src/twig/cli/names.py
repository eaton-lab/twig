"""Public command names and their internal module names.

Workflow commands were renamed for the 0.1 workflow. Internally each command
keeps its original name: modules, ``run_*`` functions, receipts and Slurm plan
files are unchanged, so projects written before the rename stay readable. Only
the names users type, and the commands Twig writes into job scripts, change.
"""

import re

# Internal name -> public name.
RENAMED = {
    "extract": "ingest",
    "diamond-pw": "search",
    "prepare": "graft",
    "locus-revise": "revise",
    "tree-infer": "infer-gtrees",
    "species-tree": "infer-sptree",
    "tree-root": "root-gtrees",
}

# Public name -> internal name.
INTERNAL = {public: internal for internal, public in RENAMED.items()}

# Matches "twig <old name>" only when the old name ends there, so that
# "twig tree-root" is rewritten but "twig tree-rooter" is not.
_OLD_INVOCATION = re.compile(
    r"\btwig (" + "|".join(map(re.escape, RENAMED)) + r")(?![\w-])"
)


def public_name(name: str) -> str:
    """Return the name users type for an internal command name.

    Parameters
    ----------
    name : str
        Internal command name, such as ``diamond-pw``.

    Returns
    -------
    str
        Public command name, such as ``search``. Names that were not renamed
        are returned unchanged.
    """
    return RENAMED.get(name, name)


def internal_name(name: str) -> str:
    """Return the internal command name for a public or deprecated name.

    Parameters
    ----------
    name : str
        Public name (``search``) or deprecated name (``diamond-pw``).

    Returns
    -------
    str
        Internal command name used for modules and receipts.
    """
    return INTERNAL.get(name, name)


def public_text(text: str | None) -> str | None:
    """Rewrite ``twig <old name>`` invocations in help text to public names.

    Parameters
    ----------
    text : str or None
        Usage, description or epilog text.

    Returns
    -------
    str or None
        The text with deprecated invocations replaced, or None unchanged.
    """
    if not text:
        return text
    return _OLD_INVOCATION.sub(lambda m: "twig " + RENAMED[m.group(1)], text)


def deprecation_notice(old: str) -> str:
    """Describe the replacement for a deprecated command name.

    Parameters
    ----------
    old : str
        Deprecated command name typed by the user.

    Returns
    -------
    str
        One-line notice naming the new command.
    """
    return (
        f"twig {old} is now twig {RENAMED[old]}. "
        f"The old name still works but will be removed in a later release."
    )


# Options renamed when Twig stopped calling samples "taxa". Like the command
# aliases, the old spellings are rewritten before parsing and stay hidden.
RENAMED_OPTIONS = {
    "--min-taxa": "--min-samples",
    "--min-taxa-map": "--min-samples-map",
    "--backbone-min-taxa": "--backbone-min-samples",
    "--taxon-delim": "--assembly-delim",
    "--taxon-delim-idxs": "--assembly-delim-idxs",
    "--taxon-delim-join": "--assembly-delim-join",
    "--affinity-taxon": "--affinity-assembly",
    "--copies-per-taxon": "--copies-per-assembly",
    "--rescue-taxa": "--rescue-assemblies",
    "--taxa": "--samples",
}


def rename_options(argv: list[str]) -> tuple[list[str], list[str]]:
    """Rewrite deprecated option names to their replacements.

    Parameters
    ----------
    argv : list of str
        Command-line tokens after the program name.

    Returns
    -------
    tuple of (list of str, list of str)
        The rewritten tokens and one notice per renamed option used.
    """
    out, notices = [], []
    for token in argv:
        name, eq, value = token.partition("=")
        if name in RENAMED_OPTIONS:
            new = RENAMED_OPTIONS[name]
            notices.append(
                f"{name} is now {new}. The old name still works but will be "
                "removed in a later release."
            )
            token = new + eq + value
        out.append(token)
    return out, notices
