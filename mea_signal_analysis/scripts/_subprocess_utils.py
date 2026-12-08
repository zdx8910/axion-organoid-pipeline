#!/usr/bin/env python3
"""Subprocess helpers for quiet Windows pipeline launches."""

from __future__ import annotations

import os
import subprocess
from typing import Any


def hidden_console_creationflags(extra_flags: int = 0) -> int:
    """Return creation flags that suppress child console windows on Windows."""
    if os.name != "nt":
        return int(extra_flags)
    return int(extra_flags) | getattr(subprocess, "CREATE_NO_WINDOW", 0)


def hidden_console_kwargs(extra_flags: int = 0) -> dict[str, int]:
    if os.name != "nt":
        return {}
    return {"creationflags": hidden_console_creationflags(extra_flags)}


def run_hidden_console(*popenargs: Any, **kwargs: Any) -> subprocess.CompletedProcess[Any]:
    if os.name == "nt":
        kwargs["creationflags"] = hidden_console_creationflags(int(kwargs.get("creationflags", 0)))
    return subprocess.run(*popenargs, **kwargs)


def popen_hidden_console(*popenargs: Any, **kwargs: Any) -> subprocess.Popen[Any]:
    if os.name == "nt":
        kwargs["creationflags"] = hidden_console_creationflags(int(kwargs.get("creationflags", 0)))
    return subprocess.Popen(*popenargs, **kwargs)
