"""Shared helpers for the chemsynthcalc benchmarks.

The dataset is loaded and validated once, invalid reactions are skipped, and each benchmark repeatedly
cycles through the valid inputs for a fixed wall-clock duration. By default a
run lasts 10 seconds. The reported value is the mean time per operation.
"""

from __future__ import annotations

import os
import sys
import time
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from chemsynthcalc import ChemicalReaction

BENCH_TIME_SECONDS = float(os.environ.get("BENCH_TIME", "10"))
DATASET_PATH = Path(__file__).with_name("text_mined_reactions.txt")


@dataclass
class BenchmarkDataset:
    formulas: list[str] = field(default_factory=list)
    reactions: list[str] = field(default_factory=list)
    skipped: list[tuple[int, str, Exception]] = field(default_factory=list)


def load_benchmark_data(path: str | Path = DATASET_PATH) -> BenchmarkDataset:
    """Load reactions and formulas from ``path``, skipping invalid records."""
    data = BenchmarkDataset()
    with open(path, encoding="utf-8") as reactions_file:
        for line_number, line in enumerate(reactions_file, start=1):
            reaction = line.strip()
            if not reaction:
                continue
            try:
                reaction_obj = ChemicalReaction(reaction)
                formulas = reaction_obj.chemformula_objs
            except Exception as error:  # noqa: BLE001 - skip malformed records
                data.skipped.append((line_number, reaction, error))
                continue

            data.reactions.append(reaction)
            data.formulas.extend(formula.formula for formula in formulas)

    if not data.reactions or not data.formulas:
        raise ValueError(f"no valid benchmark reactions in {path}")
    return data


def setup(path: str | Path = DATASET_PATH) -> BenchmarkDataset:
    """Load the benchmark dataset and report the first few skipped records."""
    data = load_benchmark_data(path)
    for line_number, reaction, error in data.skipped[:5]:
        print(
            f"{path}:{line_number}: skipped reaction {reaction!r}: {error}",
            file=sys.stderr,
        )
    return data


def run_benchmark(
    name: str,
    operation: Callable[[str], object],
    inputs: Sequence[str],
    duration: float = BENCH_TIME_SECONDS,
) -> float:
    """Run ``operation`` over ``inputs`` for ``duration`` seconds.

    Inputs are cycled through in order, just like the Go benchmarks.  The
    returned value is the mean time per operation in seconds.  The printed
    line follows Go's benchmark output format, so it can be fed to benchstat.
    """
    if not inputs:
        raise ValueError(f"{name}: no benchmark inputs")
    if duration <= 0:
        raise ValueError("benchmark duration must be positive")

    input_count = len(inputs)
    iterations = 0
    start = time.perf_counter()
    while True:
        operation(inputs[iterations % input_count])
        iterations += 1
        elapsed = time.perf_counter() - start
        if elapsed >= duration:
            break

    mean_seconds = elapsed / iterations
    print(f"{name}\t{iterations} objects\t{mean_seconds * 1e6:.3f} µs/op")
    return mean_seconds
