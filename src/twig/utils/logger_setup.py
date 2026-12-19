#!/usr/bin/env python

"""Logger to STDERR and optionally also to a LOGFILE.

logging to STDERR
-----------------
DEBUG: used by developers to examine extra details.
INFO: info reported to users, including progress bars. (DEFAULT)
WARNING: warnings to users, if set to default then progress bars are not shown.
ERROR: sometimes printed along with raised errors.

logging to LOGFILE
------------------
DEBUG: developer stuff
INFO: same as above, w/ some extra info, but not progress bars. (DEFAULT)
same
same

Examples
--------
>>> set_log_level("DEBUG")
>>> set_log_level("DEBUG", log_file="/tmp/ip-log.txt")

Note
----
Exceptions written to the logfile have color support, which
can be viewed using `less -R logfile.txt`
"""

from __future__ import annotations
from typing import Optional
import sys
from pathlib import Path
from loguru import logger


# Handler ids added by set_log_level.
_OWNED: list[int] = []


def formatter(record):
    """Custom formatter that allows for progress bar."""
    end = record["extra"].get("end", "\n")
    return (
        "<green>{time:YYYY-MM-DD HH:mm:ss}</green> | "
        "<level>{level}</level> | <level>{message}</level>"
    ) + end


def color_support():
    """Check for color support in stderr as a notebook or terminal/tty."""
    return sys.stderr.isatty()


def normalize_log_level(level: str) -> str:
    """Convert level input to full string if it is a substring, else return user value"""
    OPTIONS = ("TRACE", "DEBUG", "INFO", "WARNING", "ERROR")
    level = level.upper()
    for lvl in OPTIONS:
        if lvl.startswith(level):
            return lvl
    return level


def set_log_level(log_level: str = "DEBUG", log_file: Optional[Path] = None):
    """Add logger for stderr and optionally to file.

    logger.info("...")
    logger.bind(to_file=True).info("...")
    """
    # Replace only Twig's own handlers (and loguru's default one) so that sinks
    # added by a caller, such as a test or an embedding script, keep working.
    for handler in _OWNED + [0]:
        try:
            logger.remove(handler)
        except ValueError:
            pass
    _OWNED.clear()

    # always log to stderr
    _OWNED.append(
        logger.add(
            sink=sys.stderr,
            level=normalize_log_level(log_level),
            colorize=color_support(),
            format=formatter,
            enqueue=False,
            # traceback=True,
        )
    )
    # optionally log to file
    if log_file:
        log_file = Path(log_file)
        log_file.parent.mkdir(exist_ok=True)
        log_file.touch(exist_ok=True)
        _OWNED.append(
            logger.add(
                sink=str(log_file),
                level=normalize_log_level(log_level),
                colorize=False,
                format=formatter,
                enqueue=True,
                rotation="50 MB",
            )
        )
    return logger


def setup_loguru_worker(log_level: str) -> None:
    """initialized on parallel Worker processes."""
    from loguru import logger
    import sys

    logger.remove()
    logger.add(
        sys.stderr,
        level=normalize_log_level(log_level),
        colorize=color_support(),
        format=formatter,
        enqueue=True,
    )


if __name__ == "__main__":
    pass
