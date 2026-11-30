"""Human-readable memory-budget parser and advisory planner for kd-clair3."""

from __future__ import annotations

from dataclasses import dataclass
import math
import os
import re

MIN_BUDGET_BYTES = 256 * 1024 * 1024  # 256 MiB floor for variant calling workers

_SIZE_RE = re.compile(r"^\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+))\s*([A-Za-z]*)\s*$")

_UNIT_MULTIPLIERS: dict[str, int] = {
    "": 1,
    "b": 1,
    "k": 1024,
    "ki": 1024,
    "kib": 1024,
    "kb": 1000,
    "m": 1024 ** 2,
    "mi": 1024 ** 2,
    "mib": 1024 ** 2,
    "mb": 1000 ** 2,
    "g": 1024 ** 3,
    "gi": 1024 ** 3,
    "gib": 1024 ** 3,
    "gb": 1000 ** 3,
    "t": 1024 ** 4,
    "ti": 1024 ** 4,
    "tib": 1024 ** 4,
    "tb": 1000 ** 4,
}


class InvalidMemoryBudgetError(ValueError):
    """Raised when --memory-budget cannot be parsed or is below the safe minimum."""


def parse_memory_budget(spec: str) -> int:
    """Parse a human memory size like '2G', '4G', '8GiB', '512M' into bytes."""
    if not isinstance(spec, str) or not spec.strip():
        raise InvalidMemoryBudgetError("Memory budget must be a non-empty size such as 2G, 4G, 8G, or 16G.")
    match = _SIZE_RE.match(spec)
    if not match:
        raise InvalidMemoryBudgetError(f"Invalid memory budget '{spec}'. Expected forms like 512M, 2G, 4G, 8G, 16G.")
    num_str, unit_raw = match.groups()
    try:
        value = float(num_str)
    except ValueError as exc:
        raise InvalidMemoryBudgetError(f"Invalid numeric memory budget '{spec}'.") from exc
    if not math.isfinite(value) or value <= 0:
        raise InvalidMemoryBudgetError(f"Memory budget must be positive, got '{spec}'.")
    unit = unit_raw.lower()
    if unit not in _UNIT_MULTIPLIERS:
        raise InvalidMemoryBudgetError(
            f"Unknown memory budget unit '{unit_raw}' in '{spec}'. Use B, K/KiB, M/MiB, G/GiB, or T/TiB."
        )
    total_bytes = int(round(value * _UNIT_MULTIPLIERS[unit]))
    if total_bytes < MIN_BUDGET_BYTES:
        raise InvalidMemoryBudgetError(
            f"Memory budget '{spec}' ({total_bytes} bytes) is below the 256 MiB minimum for Clair3."
        )
    return total_bytes


def format_bytes_human(num_bytes: int) -> str:
    gib = num_bytes / (1024 ** 3)
    if gib >= 1.0:
        return f"{gib:.2f} GiB"
    mib = num_bytes / (1024 ** 2)
    return f"{mib:.1f} MiB"


@dataclass(frozen=True)
class BudgetPlan:
    raw_spec: str
    budget_bytes: int
    cpu_count: int
    advised_threads: int
    advised_chunk_size: int
    advised_parallel_workers: int
    effective_threads: int
    effective_chunk_size: int
    effective_parallel_workers: int
    threads_source: str
    chunk_size_source: str
    omp_threads: int

    def format_stderr_line(self) -> str:
        override_note = ""
        if self.threads_source == "user_override" and self.effective_threads > self.advised_threads:
            override_note += " (explicit --threads exceeds advisory cap; user override respected)"
        if self.chunk_size_source == "user_override" and self.effective_chunk_size > self.advised_chunk_size:
            override_note += " (explicit --chunk_size exceeds advisory cap; user override respected)"
        return (
            f"[kd-clair3][memory-budget] target={format_bytes_human(self.budget_bytes)} "
            f"({self.budget_bytes} B) "
            f"threads={self.effective_threads} ({self.threads_source}; advised<={self.advised_threads}) "
            f"chunk_size={self.effective_chunk_size} ({self.chunk_size_source}; advised<={self.advised_chunk_size}) "
            f"parallel_workers={self.effective_parallel_workers} "
            f"omp_threads={self.omp_threads}{override_note}"
        )


def compute_budget_plan(
    raw_spec: str,
    *,
    cpu_count: int | None = None,
    user_threads: int | None = None,
    user_chunk_size: int | None = None,
) -> BudgetPlan:
    budget_bytes = parse_memory_budget(raw_spec)
    detected_cpus = max(1, cpu_count if cpu_count is not None else (os.cpu_count() or 1))
    budget_gib = budget_bytes / (1024 ** 3)

    if budget_gib < 2.0:
        advised_threads = 1
        advised_chunk_size = 500_000
        advised_workers = 1
    elif budget_gib < 4.0:
        advised_threads = min(detected_cpus, 1)
        advised_chunk_size = 1_000_000
        advised_workers = 1
    elif budget_gib < 8.0:
        advised_threads = min(detected_cpus, 2)
        advised_chunk_size = 2_000_000
        advised_workers = min(advised_threads, 2)
    elif budget_gib < 16.0:
        advised_threads = min(detected_cpus, 4)
        advised_chunk_size = 3_000_000
        advised_workers = max(1, min(advised_threads, 3))
    else:
        advised_threads = min(detected_cpus, max(4, min(16, int(budget_gib // 2))))
        advised_chunk_size = 5_000_000
        advised_workers = max(1, (advised_threads * 3) // 4)

    if user_threads is not None:
        if user_threads <= 0:
            raise InvalidMemoryBudgetError(f"Explicit --threads must be positive, got {user_threads}.")
        effective_threads = user_threads
        threads_source = "user_override"
    else:
        effective_threads = advised_threads
        threads_source = "budget_cap"

    if user_chunk_size is not None:
        if user_chunk_size <= 0:
            raise InvalidMemoryBudgetError(f"Explicit --chunk_size must be positive, got {user_chunk_size}.")
        effective_chunk_size = user_chunk_size
        chunk_size_source = "user_override"
    else:
        effective_chunk_size = advised_chunk_size
        chunk_size_source = "budget_cap"

    effective_workers = max(1, min(effective_threads, advised_workers if threads_source == "budget_cap" else max(1, (effective_threads * 3) // 4)))
    omp_threads = 1 if effective_workers > 1 else max(1, min(effective_threads, 2))

    return BudgetPlan(
        raw_spec=raw_spec,
        budget_bytes=budget_bytes,
        cpu_count=detected_cpus,
        advised_threads=advised_threads,
        advised_chunk_size=advised_chunk_size,
        advised_parallel_workers=advised_workers,
        effective_threads=effective_threads,
        effective_chunk_size=effective_chunk_size,
        effective_parallel_workers=effective_workers,
        threads_source=threads_source,
        chunk_size_source=chunk_size_source,
        omp_threads=omp_threads,
    )
