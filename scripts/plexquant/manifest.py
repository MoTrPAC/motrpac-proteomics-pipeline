"""Run record: messages, warnings, counts per step, chosen thresholds.

Written as JSON next to the output tables (plan R7, "Run manifest").
"""

from __future__ import annotations

import hashlib
import json
import logging
import math
import os
import platform
import resource
import sys
import time
from pathlib import Path
from typing import Any

log = logging.getLogger("plexquant")


def md5sum(path: str | os.PathLike, chunk: int = 1 << 20) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while True:
            block = fh.read(chunk)
            if not block:
                break
            h.update(block)
    return h.hexdigest()


def _jsonable(x: Any) -> Any:
    if isinstance(x, float):
        if math.isnan(x):
            return "NaN"
        if math.isinf(x):
            return "Inf" if x > 0 else "-Inf"
        return x
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if hasattr(x, "item"):  # numpy scalars
        return _jsonable(x.item())
    return x


def peak_memory_mb() -> float:
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # Linux reports kilobytes, macOS bytes.
    return peak / (1024 * 1024) if sys.platform == "darwin" else peak / 1024


class RunRecord:
    """Collects everything the run manifest holds."""

    def __init__(self) -> None:
        self.t0 = time.time()
        self.data: dict[str, Any] = {
            "tool": "plexquant",
            "python": platform.python_version(),
            "platform": platform.platform(),
            "steps": [],
            "warnings": [],
            "filters": {},
            "inputs": {},
        }

    def set(self, key: str, value: Any) -> None:
        self.data[key] = value

    def step(self, name: str, **counts: Any) -> None:
        entry = {"step": name, **counts, "seconds": round(time.time() - self.t0, 2)}
        self.data["steps"].append(entry)
        detail = ", ".join(f"{k}={v}" for k, v in counts.items())
        log.info("%-24s %s", name, detail)

    def warn(self, message: str) -> None:
        self.data["warnings"].append(message)
        log.warning(message)

    def add_input(self, role: str, path: str | os.PathLike, checksum: bool = True) -> None:
        p = Path(path)
        entry: dict[str, Any] = {"path": str(p)}
        if p.is_file():
            entry["bytes"] = p.stat().st_size
            if checksum:
                entry["md5"] = md5sum(p)
        self.data["inputs"].setdefault(role, []).append(entry)

    def write(self, path: str | os.PathLike) -> None:
        self.data["run_seconds"] = round(time.time() - self.t0, 2)
        self.data["peak_memory_mb"] = round(peak_memory_mb(), 1)
        with open(path, "w") as fh:
            json.dump(_jsonable(self.data), fh, indent=2)
            fh.write("\n")
