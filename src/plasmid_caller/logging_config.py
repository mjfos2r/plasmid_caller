"""Logging setup for the plasmid_caller CLI.

Library code only ever calls `logging.getLogger(__name__)`; this module is the
one place that wires up handlers, and it does so only when `configure_logging()`
is called explicitly (never at import time), so importing plasmid_caller as a
library touches no global logging state on its own.
"""
import logging
import sys
from pathlib import Path

PACKAGE_LOGGER = "plasmid_caller"


class _LevelAwareFormatter(logging.Formatter):
    """Plain text at INFO/DEBUG; a 'LEVEL: ' prefix at WARNING and above."""

    def format(self, record: logging.LogRecord) -> str:
        self._style._fmt = (
            "%(levelname)s: %(message)s" if record.levelno >= logging.WARNING else "%(message)s"
        )
        return super().format(record)


def configure_logging(*, verbose: bool = False, quiet: bool = False, log_file: Path | None = None) -> None:
    """Wire up console (and optionally file) logging for one CLI run.

    Console level: DEBUG if verbose, WARNING if quiet, else INFO -- matching
    today's default visible output. A log file, when given, always captures
    DEBUG and up, regardless of the console level, so a run can be replayed
    from --log-file without rerunning it more verbosely.
    """
    console_level = logging.DEBUG if verbose else logging.WARNING if quiet else logging.INFO

    logger = logging.getLogger(PACKAGE_LOGGER)
    logger.setLevel(logging.DEBUG)
    logger.propagate = False
    logger.handlers.clear()

    console = logging.StreamHandler(sys.stdout)
    console.setLevel(console_level)
    console.setFormatter(_LevelAwareFormatter())
    logger.addHandler(console)

    if log_file is not None:
        file_handler = logging.FileHandler(log_file)
        file_handler.setLevel(logging.DEBUG)
        file_handler.setFormatter(
            logging.Formatter("%(asctime)s %(levelname)-8s %(name)s: %(message)s")
        )
        logger.addHandler(file_handler)
