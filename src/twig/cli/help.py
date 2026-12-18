"""Common terminal layout for Twig command help."""

from argparse import (
    SUPPRESS,
    Action,
    ArgumentParser,
    RawDescriptionHelpFormatter,
    _SubParsersAction,
)
from pathlib import Path
from shutil import get_terminal_size
from textwrap import fill

from .names import public_name, public_text


def _command_outline(title: str, *paragraphs: str) -> str:
    """Wrap a short command description in Twig's 67-column outline."""
    width = 63
    border = "-" * (width + 4)
    # Rewrite deprecated command names before wrapping so the box stays aligned.
    title = public_text(title)
    body = "\n\n".join(
        fill(public_text(paragraph), width=width, break_on_hyphens=False)
        for paragraph in paragraphs
    )
    lines = [border, f"| {title:<{width}} |", border]
    lines.extend(f"| {line:<{width}} |" for line in body.splitlines())
    lines.append(border)
    return "\n".join(lines)


class TwigHelpFormatter(RawDescriptionHelpFormatter):
    """Align option descriptions to the terminal while preserving example blocks."""

    def __init__(self, prog: str):
        width = min(140, get_terminal_size(fallback=(110, 24)).columns)
        super().__init__(prog, width=width, max_help_position=min(38, width * 2 // 5))

    def add_argument(self, action: Action) -> None:
        """Lay out command names in the same two columns as other options.

        Parameters
        ----------
        action : argparse.Action
            Argument or command registry supplied by argparse.

        Returns
        -------
        None
            Adds the visible actions to the current help section.
        """
        # Flatten only the display: usage and parsing still see the command registry.
        if isinstance(action, _SubParsersAction) and action.help is not SUPPRESS:
            self.add_arguments(action._get_subactions())
        else:
            super().add_argument(action)

    def _get_default_metavar_for_optional(self, action):
        # Keep long option names from consuming the description column twice.
        labels = {Path: "PATH", int: "N", float: "VALUE"}
        return labels.get(
            action.type, super()._get_default_metavar_for_optional(action)
        )

    def _format_action_invocation(self, action):
        if not action.option_strings:
            return super()._format_action_invocation(action)
        flags = ", ".join(action.option_strings)
        if action.nargs == 0:
            return flags
        value = self._format_args(
            action, self._get_default_metavar_for_optional(action)
        )
        return f"{flags} {value}"


# Display order follows the handoffs between commands. These are public names;
# align-calibrate and families-refine are listed with the supplemental tools.
WORKFLOW_COMMANDS = (
    "ingest",
    "search",
    "families",
    "graft",
    "align",
    "review",
    "revise",
    "infer-gtrees",
    "infer-sptree",
    "root-gtrees",
)


class WorkflowHelpFormatter(TwigHelpFormatter):
    """Group the top-level command index while retaining argparse dispatch."""

    def add_argument(self, action: Action) -> None:
        """List main workflow commands in order and other tools alphabetically.

        Parameters
        ----------
        action : argparse.Action
            Argument or command registry supplied by argparse.

        Returns
        -------
        None
            Updates the help display.

        Raises
        ------
        KeyError
            If a designated workflow command is missing from the registry.
        """
        if not isinstance(action, _SubParsersAction) or action.help is SUPPRESS:
            return super().add_argument(action)
        commands = {item.dest: item for item in action._get_subactions()}
        for heading, names in (
            ("Core workflow", WORKFLOW_COMMANDS),
            ("Supplemental tools", sorted(commands.keys() - set(WORKFLOW_COMMANDS))),
        ):
            if not names:
                continue
            self.start_section(heading)
            self.add_arguments(commands[name] for name in names)
            self.end_section()


def command_parser(parent, name: str, summary: str, **kwargs) -> ArgumentParser:
    """Build the same help page standalone or within the Twig CLI.

    Parameters
    ----------
    parent : argparse._SubParsersAction or None
        Registry for this command, or None for a standalone parser.
    name : str
        Internal command name. The parser registers under its public name.
    summary : str
        Description shown in both the parent command list and this command.
    **kwargs
        Additional argparse settings, such as usage or example text.

    Returns
    -------
    ArgumentParser
        Configured parser ready for argument registration.

    Raises
    ------
    argparse.ArgumentError
        If the command name is already registered.
    """
    # Commands register under their public names; callers pass internal names.
    name = public_name(name)
    kwargs.update(description=summary, formatter_class=TwigHelpFormatter)
    if parent is None:
        return ArgumentParser(prog=f"twig {name}", **kwargs)
    return parent.add_parser(name, help=summary, **kwargs)
