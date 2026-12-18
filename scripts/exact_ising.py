"""Exact results for the 2D Ising model on a square lattice, with J = k = 1

- The critical temperature of the infinite lattice, T_c = 2 / ln(1 + sqrt 2)
  (Onsager, 1944)
- The spontaneous magnetization of the infinite lattice (Onsager, 1949;
  Yang, 1952)
- The heat capacity of a finite L x L lattice with periodic boundaries, from
  its exact partition function (Kaufman, 1949; Beale, 1996, gives the sign of
  gamma_0 that this needs below T_c)

Run this file to check the finite-lattice heat capacity against a sum over
every state of a 4 x 4 lattice:

    uv run python scripts/exact_ising.py
"""

import numpy as np

T_C = 2 / np.log(1 + np.sqrt(2))


def spontaneous_magnetization(temperature):
    """Magnetization per site of the infinite lattice, zero above T_c"""
    t = np.asarray(temperature, dtype=float)
    below = t < T_C
    m = np.zeros_like(t)
    m[below] = (1 - np.sinh(2 / t[below]) ** -4) ** 0.125
    return m


def _log_2cosh(x):
    a = np.abs(x)
    return a + np.log1p(np.exp(-2 * a))


def _log_abs_2sinh(x):
    a = np.abs(x)
    with np.errstate(divide="ignore"):
        return a + np.log1p(-np.exp(-2 * a))


def log_partition_function(beta, size):
    """ln Z of an L x L lattice with periodic boundaries, at one beta = 1/T

    Kaufman's result: Z = 1/2 (2 sinh 2K)^(L^2/2) (Z1 + Z2 + Z3 + Z4), where
    Z1 to Z4 are products over gamma_l of 2 cosh(L gamma_l / 2) or
    2 sinh(L gamma_l / 2), for odd l (Z1, Z2) or even l (Z3, Z4). The sums
    are taken in logs, because Z overflows a float on a 32 x 32 lattice.
    """
    k = float(beta)
    n = size
    order = np.arange(2 * n)
    gamma = np.arccosh(
        np.cosh(2 * k) / np.tanh(2 * k) - np.cos(np.pi * order / n)
    )
    # gamma_0 changes sign at T_c; the arccosh above gives only its size
    gamma[0] = 2 * k + np.log(np.tanh(k))
    terms = []
    for g in (gamma[1::2], gamma[0::2]):
        x = n * g / 2
        terms.append((np.sum(_log_2cosh(x)), 1.0))
        terms.append((np.sum(_log_abs_2sinh(x)), float(np.prod(np.sign(x)))))
    logs = np.array([t[0] for t in terms])
    signs = np.array([t[1] for t in terms])
    top = logs.max()
    total = np.sum(signs * np.exp(logs - top))
    return (
        np.log(0.5)
        + n * n / 2 * np.log(2 * np.sinh(2 * k))
        + top
        + np.log(total)
    )


def heat_capacity(temperature, size, step=1e-4):
    """Heat capacity per site of an L x L lattice with periodic boundaries

    c = beta^2 / N d^2 ln Z / d beta^2, by a central difference in beta.
    """
    out = []
    for t in np.atleast_1d(np.asarray(temperature, dtype=float)):
        beta = 1 / t
        f = [log_partition_function(beta + d * step, size) for d in (-1, 0, 1)]
        second = (f[0] - 2 * f[1] + f[2]) / step**2
        out.append(beta**2 * second / size**2)
    return np.array(out)


def heat_capacity_peak(size, low=2.0, high=2.8):
    """Temperature and height of the heat capacity maximum of an L x L
    lattice, found on a grid of step 1e-3, then 1e-4, then a parabola"""
    t = np.arange(low, high, 1e-3)
    c = heat_capacity(t, size)
    i = int(np.argmax(c))
    t = np.arange(t[i] - 2e-3, t[i] + 2e-3, 1e-4)
    c = heat_capacity(t, size)
    i = int(np.argmax(c))
    a, b, _ = np.polyfit(t[i - 3 : i + 4], c[i - 3 : i + 4], 2)
    peak = -b / (2 * a)
    return float(peak), float(heat_capacity(peak, size)[0])


def _enumerated_heat_capacity(temperature, size):
    """Heat capacity per site from a sum over every state, for small lattices"""
    n = size * size
    states = (np.arange(2**n)[:, None] >> np.arange(n)) & 1
    s = (2 * states - 1).reshape(-1, size, size)
    energy = -np.sum(
        s * (np.roll(s, 1, axis=1) + np.roll(s, 1, axis=2)), axis=(1, 2)
    )
    out = []
    for t in np.atleast_1d(temperature):
        w = np.exp(-(energy - energy.min()) / t)
        mean = np.sum(w * energy) / w.sum()
        mean_sq = np.sum(w * energy**2) / w.sum()
        out.append((mean_sq - mean**2) / (n * t**2))
    return np.array(out)


if __name__ == "__main__":
    temps = np.array([1.0, 1.5, 2.0, 2.2, T_C, 2.4, 3.0, 4.0])
    exact = heat_capacity(temps, 4)
    enumerated = _enumerated_heat_capacity(temps, 4)
    for t, a, b in zip(temps, exact, enumerated):
        print(f"T={t:.4f}  Kaufman {a:.6f}  enumerated {b:.6f}")
    worst = np.max(np.abs(exact - enumerated))
    print(f"largest difference on 4 x 4: {worst:.2e}")
    for size in (8, 16, 32, 64):
        peak, height = heat_capacity_peak(size)
        print(f"L={size}: c peaks at T={peak:.4f}, c={height:.4f}")
