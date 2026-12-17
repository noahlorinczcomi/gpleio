"""Package logger that writes INFO+ messages to the console and, optionally, to a log file."""

import logging
import sys
from pathlib import Path

LOGGER_NAME = "gpleio"
_FORMAT = "%(asctime)s | %(levelname)-7s | %(name)s | %(message)s"
_DATEFMT = "%Y-%m-%d %H:%M:%S"


def get_logger(
    log_file: str | Path | None = None,
    level: int = logging.INFO,
    name: str = LOGGER_NAME,
) -> logging.Logger:
    """Configure and return the package logger.

    Always prints to the console. If `log_file` is given, messages are also
    appended to that file (parent directories are created as needed).

    Messages at INFO, WARNING, ERROR (and CRITICAL) are emitted; DEBUG is not.
    The logger is shared by name, so calling this reconfigures the `logger`
    object already imported elsewhere: e.g. `get_logger("out/run.log")` makes
    every module's `logger.info(...)` also write to out/run.log.
    """
    log = logging.getLogger(name)
    log.setLevel(level)
    log.propagate = False

    formatter = logging.Formatter(_FORMAT, datefmt=_DATEFMT)

    # Remove handlers from any earlier call so messages aren't duplicated.
    for handler in list(log.handlers):
        log.removeHandler(handler)
        handler.close()

    console = logging.StreamHandler(sys.stderr)
    console.setLevel(level)
    console.setFormatter(formatter)
    log.addHandler(console)

    if log_file is not None:
        log_path = Path(log_file)
        log_path.parent.mkdir(parents=True, exist_ok=True)
        file_handler = logging.FileHandler(log_path, mode="a", encoding="utf-8")
        file_handler.setLevel(level)
        file_handler.setFormatter(formatter)
        log.addHandler(file_handler)

    return log


# Console-only until get_logger(log_file=...) is called.
logger = get_logger()
