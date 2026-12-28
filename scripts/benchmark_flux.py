"""Measure weighted fitting on a fixed synthetic library, excluding setup."""
from statistics import median
from timeit import repeat

import numpy as np

from flux_comp.core import SED, WaveFlux


def main():
    grid = np.linspace(1, 2, 1024)

    def spectrum(i):
        obj = WaveFlux(label=str(i))
        obj.photometry = False
        obj.create_table(grid, 2 + np.sin(i * grid), np.full_like(grid, 0.1))
        return obj

    templates = [spectrum(i) for i in range(1, 41)]
    ref = spectrum(17)
    for jobs in (0, 1, 2):
        def run():
            sed = SED()
            if jobs:
                return sed.compare_with_uncertainties(
                    ref, templates, iterations=10, random_state=42, verbose=False,
                    normalization="weighted", n_jobs=jobs)
            return sed.compare(ref, templates, normalization="weighted")

        result = run()
        seconds = median(repeat(run, number=1, repeat=3))
        name = f"10 draws, n_jobs={jobs}" if jobs else "Single comparison"
        print(f"{name}   {seconds * 1000:.2f} ms   winner={result.label}   score={result.statistic}")


if __name__ == "__main__":
    main()
