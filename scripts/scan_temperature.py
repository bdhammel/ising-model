"""Scan temperature and measure the heat capacity and magnetization

Runs the simulator's own Metropolis update, ``ising.run``, at each lattice
size, temperature and seed, and writes one row per run to a CSV file. Each
run starts from a uniform lattice, discards burn-in sweeps, then samples the
lattice once per sweep. Temperatures between 2.20 and 2.44, around the heat
capacity peak, get longer runs.

The estimators are computed here from the spins, with J = k = 1:

- energy per site, e = <E> / N, with E = -sum of s_i s_j over each
  nearest-neighbour bond once
- heat capacity per site, c = (<E^2> - <E>^2) / (N T^2)
- magnetization per site, <|M|> / N

Run from the repo root; a rerun skips the runs already in the CSV file:

    uv run python scripts/scan_temperature.py
"""

import csv
import os
import time
from functools import partial
from multiprocessing import Pool
from pathlib import Path

import click
import numpy as np
from tqdm import tqdm

import ising

COARSE_T = np.round(np.arange(1.50, 3.50 + 1e-9, 0.05), 2)
FINE_T = np.round(np.arange(2.20, 2.44 + 1e-9, 0.01), 2)
# (burn-in sweeps, sampled sweeps)
COARSE_SWEEPS = (2_000, 10_000)
FINE_SWEEPS = (5_000, 50_000)

FIELDS = [
    "size",
    "temperature",
    "seed",
    "burn_in",
    "sweeps",
    "energy",
    "heat_capacity",
    "abs_magnetization",
    "seconds",
]


# ising.run draws a progress bar on every call, and the scan calls it once
# per sweep. setattr, because a type checker reads ising.tqdm as the class
setattr(ising, "tqdm", partial(tqdm, disable=True))


def total_energy(system):
    """Energy of the lattice, counting each nearest-neighbour bond once"""
    return -float(
        np.sum(
            system * (np.roll(system, 1, axis=0) + np.roll(system, 1, axis=1))
        )
    )


def simulate(size, temperature, seed, burn_in, sweeps):
    """Run one lattice and return its row of the CSV file"""
    start = time.perf_counter()
    rng = np.random.default_rng(
        np.random.SeedSequence([seed, size, round(temperature * 100)])
    )
    lattice = ising.IsingLattice(temperature, "u", size, rng=rng)
    n_sites = size * size

    ising.run(lattice, burn_in * n_sites, rng=rng)
    energies = np.empty(sweeps)
    magnetizations = np.empty(sweeps)
    for sweep in range(sweeps):
        ising.run(lattice, n_sites, rng=rng)
        energies[sweep] = total_energy(lattice.system)
        magnetizations[sweep] = abs(float(np.sum(lattice.system)))

    return {
        "size": size,
        "temperature": temperature,
        "seed": seed,
        "burn_in": burn_in,
        "sweeps": sweeps,
        "energy": float(energies.mean()) / n_sites,
        "heat_capacity": float(energies.var()) / (n_sites * temperature**2),
        "abs_magnetization": float(magnetizations.mean()) / n_sites,
        "seconds": round(time.perf_counter() - start, 1),
    }


def _simulate(task):
    return simulate(*task)


def plan(sizes, seeds):
    """List every run, the longest first, so the workers finish together"""
    temperatures = sorted(set(COARSE_T.tolist()) | set(FINE_T.tolist()))
    tasks = []
    for size in sizes:
        for temperature in temperatures:
            fine = FINE_T[0] <= temperature <= FINE_T[-1]
            burn_in, sweeps = FINE_SWEEPS if fine else COARSE_SWEEPS
            for seed in range(seeds):
                tasks.append((size, temperature, seed, burn_in, sweeps))
    return sorted(tasks, key=lambda t: t[0] ** 2 * (t[3] + t[4]), reverse=True)


def _done(path):
    if not path.exists():
        return set()
    with path.open() as f:
        return {
            (int(r["size"]), float(r["temperature"]), int(r["seed"]))
            for r in csv.DictReader(f)
        }


@click.command()
@click.option(
    "--size",
    "sizes",
    multiple=True,
    type=click.IntRange(min=3),
    default=(8, 16, 32),
    show_default=True,
    help="Lattice size L of an LxL lattice; repeat for several sizes",
)
@click.option(
    "--seeds",
    default=3,
    type=click.IntRange(min=1),
    show_default=True,
    help="Independent runs at each size and temperature",
)
@click.option(
    "--workers",
    default=max(1, (os.cpu_count() or 2) - 1),
    type=click.IntRange(min=1),
    show_default=True,
    help="Processes that run lattices in parallel",
)
@click.option(
    "--out",
    default="results/scan_temperature.csv",
    type=click.Path(dir_okay=False, path_type=Path),
    show_default=True,
    help="CSV file to append rows to",
)
def main(sizes, seeds, workers, out):
    done = _done(out)
    tasks = [t for t in plan(sizes, seeds) if t[:3] not in done]
    print(f"{len(tasks)} runs to do, {len(done)} already in {out}", flush=True)
    out.parent.mkdir(parents=True, exist_ok=True)
    new_file = not out.exists()
    with out.open("a", newline="") as f, Pool(workers) as pool:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        if new_file:
            writer.writeheader()
        for i, row in enumerate(pool.imap_unordered(_simulate, tasks), 1):
            writer.writerow(row)
            f.flush()
            print(
                f"[{i}/{len(tasks)}] L={row['size']} T={row['temperature']:.2f}"
                f" seed={row['seed']} c={row['heat_capacity']:.3f}"
                f" |m|={row['abs_magnetization']:.3f} ({row['seconds']} s)",
                flush=True,
            )


if __name__ == "__main__":
    main()
