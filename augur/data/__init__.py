"""
Resource files.
"""
# Originally copied from nextstrain/cli/resources/__init__.py in the Nextstrain
# CLI project¹.
#
# ¹ <https://github.com/nextstrain/cli/blob/a5dda9c0579ece7acbd8e2c32a4bbe95df7c0bce/nextstrain/cli/resources/__init__.py>

from importlib.resources import files as _files, as_file as _as_file
from pathlib import Path
from typing import ContextManager


def as_file(path: str) -> ContextManager[Path]:
    return _as_file(_files(__name__) / path)
