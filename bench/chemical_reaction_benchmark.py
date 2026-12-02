"""Benchmark ChemicalReaction calculations on the text-mined dataset.

Each iteration creates a fresh ChemicalReaction and calculates its output, cycling through the dataset.
Results are written to ``reaction_out.txt`` after timing, so the file contains
only calculation output and no benchmark timings.
"""

from __future__ import annotations

from pathlib import Path

try:
    from .benchmark_utils import run_benchmark, setup
except ImportError:
    from benchmark_utils import run_benchmark, setup

from chemsynthcalc import ChemicalReaction

OUTPUT_PATH = Path(__file__).with_name("reaction_out.txt")


def bench(reaction: str) -> None:
    _ = ChemicalReaction(reaction).output_results


def write_outputs(reactions: list[str]) -> None:
    with open(OUTPUT_PATH, "w", encoding="utf-8") as f:
        for reaction in reactions:
            obj = ChemicalReaction(reaction)
            result = str(obj.output_results)
            f.write(reaction + "\n")
            f.write(result + "\n")


def main() -> None:
    data = setup()
    run_benchmark("benchmark_chemical_reaction_output", bench, data.reactions)
    write_outputs(data.reactions)


if __name__ == "__main__":
    main()
