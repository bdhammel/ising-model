"""Plot a temperature scan and find where the heat capacity peaks

Reads the CSV file that scan_temperature.py writes, prints the heat capacity
peak of each lattice size against the exact finite-lattice peak and T_c, and
draws c(T) and |m|(T) with the exact results.

The peak of one run is the vertex of a parabola fitted to its heat capacity
at the temperatures within WINDOW_TIMES_L / L of the highest mean heat
capacity. The window narrows as 1/L because the peak does: a fixed window
that suits L = 32 sees only the flat top of the L = 8 peak, where noise
outweighs the curvature. The same fit on the exact curve, sampled at the
same temperatures, shows how far the parabola alone moves the peak.

Run from the repo root:

    uv run python scripts/plot_scan.py
"""

import sys
from pathlib import Path

import click
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import exact_ising  # noqa: E402

WINDOW_TIMES_L = 1.28
# scan_temperature.py samples every 0.01 K between these temperatures
FINE_RANGE = (2.20, 2.44)
# Categorical slots 1 to 3, with a marker shape for each size, so that a size
# is told apart without color
STYLES = [("#257de0", "o"), ("#f47230", "s"), ("#00b894", "^")]
INK = "#191919"
INK_2 = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"


def load(path):
    return np.genfromtxt(path, delimiter=",", names=True)


def by_temperature(rows, column):
    """Temperatures, then the mean and SD across seeds, of one column"""
    temps = np.unique(rows["temperature"])
    values = [rows[column][rows["temperature"] == t] for t in temps]
    mean = np.array([v.mean() for v in values])
    sd = np.array([v.std(ddof=1) if len(v) > 1 else 0.0 for v in values])
    return temps, mean, sd


def _vertex(temps, values):
    a, b, _ = np.polyfit(temps, values, 2)
    return -b / (2 * a)


def peaks(rows, size):
    """Peak temperature of each seed's run, the fit applied to the exact
    curve, and the temperatures the fit used"""
    rows = rows[rows["size"] == size]
    temps, mean, _ = by_temperature(rows, "heat_capacity")
    fine = (temps >= FINE_RANGE[0] - 1e-9) & (temps <= FINE_RANGE[1] + 1e-9)
    top = temps[fine][np.argmax(mean[fine])]
    used = temps[np.abs(temps - top) <= WINDOW_TIMES_L / size + 1e-9]
    per_seed = []
    for seed in np.unique(rows["seed"]):
        run = rows[rows["seed"] == seed]
        keep = np.isin(run["temperature"], used)
        per_seed.append(
            _vertex(run["temperature"][keep], run["heat_capacity"][keep])
        )
    exact_fit = _vertex(used, exact_ising.heat_capacity(used, size))
    return np.array(per_seed), exact_fit, used


def deviation(rows, size):
    """(sim - exact) / exact of the seed-mean heat capacity at each
    temperature: its mean and standard error across temperatures, which
    shows a bias, and its largest size with the temperature it is at"""
    temps, mean, _ = by_temperature(rows[rows["size"] == size], "heat_capacity")
    exact = exact_ising.heat_capacity(temps, size)
    rel = (mean - exact) / exact
    worst = int(np.argmax(np.abs(rel)))
    return (
        rel.mean(),
        rel.std(ddof=1) / np.sqrt(len(rel)),
        abs(rel[worst]),
        temps[worst],
    )


def magnetization_deviation(rows, size, below=2.0):
    """Largest |sim - exact| of <|m|> at or below a temperature, where the
    infinite-lattice result holds for a finite lattice too"""
    temps, mean, _ = by_temperature(
        rows[rows["size"] == size], "abs_magnetization"
    )
    keep = temps <= below + 1e-9
    exact = exact_ising.spontaneous_magnetization(temps[keep])
    return np.max(np.abs(mean[keep] - exact))


def _style(ax):
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
    ax.tick_params(colors=INK_2, labelsize=9)
    ax.axvline(exact_ising.T_C, color=INK_2, linewidth=1, zorder=1)


def plot(rows, sizes, out):
    fig, (ax_c, ax_m) = plt.subplots(
        1, 2, figsize=(10, 4.2), sharex=True, layout="constrained"
    )
    fine_t = np.linspace(1.5, 3.5, 801)
    for (color, marker), size in zip(STYLES, sizes):
        sub = rows[rows["size"] == size]
        exact_c = exact_ising.heat_capacity(fine_t, size)
        # Above the points, so the exact curve shows through dense samples
        ax_c.plot(fine_t, exact_c, color=color, linewidth=1.2, zorder=4)
        for ax, column in (
            (ax_c, "heat_capacity"),
            (ax_m, "abs_magnetization"),
        ):
            temps, mean, sd = by_temperature(sub, column)
            ax.errorbar(
                temps,
                mean,
                yerr=sd,
                fmt=marker,
                color=color,
                markersize=4.5,
                markeredgecolor="white",
                markeredgewidth=0.6,
                elinewidth=1,
                capsize=0,
                label=f"L = {size}",
                zorder=3,
            )
        # Name each size at the right end of its magnetization, where the
        # three sizes sit well apart
        ax_m.annotate(
            f"L = {size}",
            (temps[-1], mean[-1]),
            xytext=(6, 0),
            textcoords="offset points",
            va="center",
            color=INK,
            fontsize=9,
        )

    (onsager,) = ax_m.plot(
        fine_t,
        exact_ising.spontaneous_magnetization(fine_t),
        color=INK_2,
        linewidth=1.2,
        zorder=4,
        label="exact, infinite lattice",
    )
    for ax in (ax_c, ax_m):
        _style(ax)
        ax.set_xlabel("Temperature T  [J/k]", color=INK_2, fontsize=10)
        ax.text(
            exact_ising.T_C + 0.03,
            0.02,
            "exact $T_c$ = 2.269",
            transform=ax.get_xaxis_transform(),
            color=INK_2,
            fontsize=9,
        )
    ax_c.set_ylabel("Heat capacity per site, c", color=INK_2, fontsize=10)
    ax_m.set_ylabel("Magnetization per site, ⟨|m|⟩", color=INK_2, fontsize=10)
    ax_c.set_ylim(bottom=0)
    ax_m.set_ylim(0, 1.02)
    ax_c.set_title(
        "Heat capacity: simulated (points), exact for each lattice (lines)",
        color=INK,
        fontsize=10,
        loc="left",
    )
    ax_m.set_title(
        "Magnetization: simulated (points), exact for infinite lattice (line)",
        color=INK,
        fontsize=10,
        loc="left",
    )
    ax_c.set_xlim(1.4, 3.75)
    ax_c.legend(frameon=False, fontsize=9, labelcolor=INK_2)
    ax_m.legend(handles=[onsager], frameon=False, fontsize=9, labelcolor=INK_2)
    n = len(np.unique(rows["seed"]))
    fig.text(
        0.005,
        -0.04,
        f"2D Ising model, periodic L x L lattice, Metropolis updates from"
        f" ising.run. Points: mean of {n} seeds; bars: ±1 SD across seeds."
        " Exact c: Kaufman (1949). Exact |m|: Onsager-Yang.",
        color=INK_2,
        fontsize=8,
    )
    fig.savefig(out, dpi=150, bbox_inches="tight", facecolor="white")


@click.command()
@click.option(
    "--csv",
    "csv_path",
    default="media/scan_temperature.csv",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    show_default=True,
)
@click.option(
    "--out",
    default="media/heat_capacity_scan.png",
    type=click.Path(dir_okay=False, path_type=Path),
    show_default=True,
)
def main(csv_path, out):
    rows = load(csv_path)
    sizes = sorted({int(s) for s in rows["size"]})
    print(f"Exact T_c = {exact_ising.T_C:.4f}")
    print(
        "| L | Simulated peak T | Exact peak T, this lattice"
        " | Same fit on exact curve | Peak minus T_c (sim) | Fit window"
        " | Mean (sim - exact) / exact of c | Largest | Largest |m| error,"
        " T <= 2.0 |"
    )
    print("|---|---|---|---|---|---|---|---|---|")
    for size in sizes:
        per_seed, exact_fit, used = peaks(rows, size)
        exact_peak, _ = exact_ising.heat_capacity_peak(size)
        bias, bias_se, worst, at = deviation(rows, size)
        m_err = magnetization_deviation(rows, size)
        print(
            f"| {size} | {per_seed.mean():.4f} ± {per_seed.std(ddof=1):.4f}"
            f" | {exact_peak:.4f} | {exact_fit:.4f}"
            f" | {per_seed.mean() - exact_ising.T_C:+.4f}"
            f" | {used.min():.2f}–{used.max():.2f}"
            f" | {bias:+.2%} ± {bias_se:.2%} | {worst:.1%} at T={at:.2f}"
            f" | {m_err:.4f} |"
        )
        print(f"    per seed: {np.round(per_seed, 4).tolist()}")
    out.parent.mkdir(parents=True, exist_ok=True)
    plot(rows, sizes, out)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
