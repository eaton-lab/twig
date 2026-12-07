#!/usr/bin/env python

"""Makes ArgumentParser help menu wider."""

import argparse


def make_wide(formatter, w=120, h=36):
    """Return a wider HelpFormatter, if possible."""
    try:
        # https://stackoverflow.com/a/5464440
        # beware: "Only the name of this class is considered a public API."
        kwargs = {"width": w, "max_help_position": h}
        formatter(None, **kwargs)
        return lambda prog: formatter(prog, **kwargs)
    except TypeError:
        return formatter


# class CustomHelpFormatter(argparse.RawDescriptionHelpFormatter):
#     def __init__(self, *args, **kwargs):
#         kwargs['width'] = 120
#         super().__init__(*args, **kwargs)

#     def add_text(self, text):
#         # Override to prevent adding a newline after the "subcommands" header
#         if text is not None:
#             self._add_item(lambda x: x, [text])

# def _format_action(self, action):
#     # Customize formatting to control the blank line after subcommand help
#     if isinstance(action, argparse._SubParsersAction):
#         parts = []
#         for choice, subparser in action.choices.items():
#             # Format each subcommand without adding a newline
#             help_text = f"  {choice:<10} {dir(subparser) or ''}"
#             # help_text = f"  {choice:<10} {subparser.format_help() or ''}"
#             parts.append(help_text.strip())
#         return "\n".join(parts)  # Join without extra newlines
#     else:
#         return super()._format_action(action)


class CustomHelpFormatter(argparse.RawDescriptionHelpFormatter):
    def __init__(self, *args, **kwargs):
        kwargs["width"] = 120
        super().__init__(*args, **kwargs)

    def add_text(self, text):
        # Override to prevent adding a newline after the "subcommands" header
        if text is not None:
            self._add_item(lambda x: x, [text])

    # def _format_action(self, action):
    #     # Customize formatting to control the blank line after subcommand help
    #     if isinstance(action, argparse._SubParsersAction):
    #         parts = []
    #         for choice, subparser in action.choices.items():
    #             # Format each subcommand using the help text correctly
    #             help_text = f"  {choice:<10} {subparser.format_help().splitlines()[0].strip()}"
    #             parts.append(help_text)
    #         return "\n".join(parts)  # Join without extra newlines
    #     else:
    #         return super()._format_action(action)
