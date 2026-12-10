from unittest import mock

import matplotlib.animation as manimation
import numpy as np
import pytest
from click.testing import CliRunner

from ising import IsingLattice, Measurements, main, run


def _checkerboard(size):
    return (np.indices((size, size)).sum(axis=0) % 2 * 2 - 1).astype(np.int8)


def _lattice(system, temperature=1):
    lattice = IsingLattice(
        temperature=temperature, initial_state="u", size=len(system)
    )
    lattice.system = np.array(system)
    return lattice


@pytest.mark.parametrize(
    "i, t",
    [
        (100, 0),  # a value at 100 wraps around to 0
        (99, 99),  # a value at 99 is in the lattice
        (0, 0),  # a value at 0 is in the lattice
        (-1, 99),  # a value at -1 wraps around to 99
    ],
)
def test_boundary_conditions(i, t):
    mock_self = mock.Mock()
    mock_self.size = 100
    r = IsingLattice._bc(mock_self, i)
    assert r == t  # is the returned value the true value


@pytest.mark.parametrize(
    "i, system, dE",
    [
        (
            (1, 1),
            np.array([[1, 1, 1], [1, 1, 1], [1, 1, 1]]),
            8,
        ),  # flipping an aligned spin breaks 4 bonds: costs 8J
        (
            (1, 1),
            np.array([[-1, -1, -1], [-1, -1, -1], [-1, -1, -1]]),
            8,
        ),  # the same for all spins down
        (
            (1, 1),
            np.array([[-1, -1, -1], [-1, 1, -1], [-1, -1, -1]]),
            -8,
        ),  # flipping a spin against all 4 neighbours releases 8J
        (
            (1, 1),
            np.array([[1, -1, 1], [-1, 1, 1], [1, 1, 1]]),
            0,
        ),  # 2 neighbours up, 2 down: a free flip
    ],
)
def test_flip_energy_is_the_energy_change(i, system, dE):
    assert _lattice(system).flip_energy(*i) == dE


@pytest.mark.parametrize("size", [2, 4, 6])
def test_total_energy_of_ground_and_most_excited_states(size):
    # Each site has 2 bonds, each worth -J when aligned and +J when not
    n_sites = size**2
    assert _lattice(np.ones((size, size))).total_energy == -2 * n_sites
    assert _lattice(-np.ones((size, size))).total_energy == -2 * n_sites
    assert _lattice(_checkerboard(size)).total_energy == 2 * n_sites


@pytest.mark.parametrize("size", [2, 3, 5])
def test_flip_energy_matches_the_change_in_total_energy(size):
    rng = np.random.default_rng(size)
    lattice = IsingLattice(temperature=1, initial_state="r", size=size, rng=rng)
    for N in range(size):
        for M in range(size):
            before = lattice.total_energy
            dE = lattice.flip_energy(N, M)
            lattice.system[N, M] *= -1
            assert lattice.total_energy - before == dE


@pytest.mark.parametrize("initial_state", ["r", "u"])
def test_initial_state_is_int8_spins(initial_state):
    lattice = IsingLattice(temperature=1, initial_state=initial_state, size=4)
    assert lattice.system.dtype == np.int8
    assert set(np.unique(lattice.system)) <= {-1, 1}


def test_measurements_use_the_fluctuation_estimators():
    measured = Measurements(
        temperature=2.0,
        n_sites=4,
        energies=np.array([-10.0, -6.0]),
        magnetizations=np.array([1.0, 0.5]),
    )
    assert measured.energy_per_site == pytest.approx(-8 / 4)
    # c = (<E^2> - <E>^2) / (N^2 T^2) = 4 / (4 * 2^2)
    assert measured.heat_capacity_per_site == pytest.approx(0.25)
    assert measured.magnetization_per_site == pytest.approx(0.75)


def _exact_4x4(temperature):
    """Thermal averages of a periodic 4x4 lattice, summed over all states"""
    L = 4
    bits = (np.arange(2 ** (L * L))[:, None] >> np.arange(L * L)) & 1
    s = (2 * bits - 1).reshape(-1, L, L)
    E = -np.sum(s * (np.roll(s, -1, 1) + np.roll(s, -1, 2)), axis=(1, 2))
    M = np.abs(np.sum(s, axis=(1, 2))) / L**2
    weight = np.exp(-(E - np.min(E)) / temperature)
    weight = weight / np.sum(weight)
    mean_E = weight @ E
    var_E = weight @ (E - mean_E) ** 2
    return (
        mean_E / L**2,
        var_E / (L**2 * temperature**2),
        weight @ M,
    )


def test_run_matches_exact_averages_of_a_4x4_lattice():
    # At T = 2.5, near the 4x4 heat capacity peak, the exact values are
    # e = -1.379, c = 0.813, |m| = 0.765. Across 8 seeds of this run, the
    # spread was about 0.5% (e), 1.4% (c) and 0.6% (|m|), so these
    # tolerances sit at about 4 sigma. A missing 1/T^2 is off by 6x and a
    # double-counted energy by 4x.
    temperature = 2.5
    e, c, m = _exact_4x4(temperature)
    rng = np.random.default_rng(0)
    lattice = IsingLattice(temperature, "r", 4, rng=rng)
    measured = run(lattice, 10_000, burn_in=500, rng=rng)
    assert len(measured.energies) == 9_500
    assert measured.energy_per_site == pytest.approx(e, rel=0.03)
    assert measured.heat_capacity_per_site == pytest.approx(c, rel=0.08)
    assert measured.magnetization_per_site == pytest.approx(m, rel=0.03)


@pytest.mark.parametrize("sweeps, burn_in", [(0, None), (5, 5), (5, -1)])
def test_run_rejects_a_run_with_no_samples(sweeps, burn_in):
    lattice = IsingLattice(temperature=1, initial_state="u", size=4)
    with pytest.raises(ValueError):
        run(lattice, sweeps, burn_in=burn_in)


@pytest.mark.parametrize(
    "system, m",
    [
        (
            np.array([[1, 1, 1], [1, 1, 1], [1, 1, 1]]),
            1,
        ),  # uniform magnetization
        (
            np.array([[-1, -1, -1], [-1, -1, -1], [-1, -1, -1]]),
            1,
        ),  # uniform magnetization
        (
            np.array([[-1, -1, -1], [-1, -1, 1], [1, 1, 1]]),
            1 / 9,
        ),  # net magnetization (i.e. sum of system) 1/9
    ],
)
def test_magnetization_correct(system, m):
    lattice = IsingLattice(temperature=1, initial_state="u", size=3)
    lattice.system = system
    _m = lattice.magnetization
    assert _m == pytest.approx(m)


TINY_RUN = ["--size", "4", "--sweeps", "20"]
RESULT_LABELS = ("Energy per site", "Heat capacity", "Magnetization")


def _invoke(*args):
    return CliRunner().invoke(main, [*TINY_RUN, *args])


def _printed_results(result):
    # stdout alone: tqdm draws its progress bar on stderr
    return [
        line
        for line in result.stdout.splitlines()
        if line.startswith(RESULT_LABELS)
    ]


def test_cold_uniform_lattice_prints_the_ground_state():
    # At T = 0.1 a flip costing 8J is accepted with p = exp(-80): never
    result = _invoke("--initial-state", "u", "--temperature", "0.1")
    assert result.exit_code == 0, result.output
    # Each line reads "<label>:<dot leader><value>"
    values = [
        float(line.split(":")[1].lstrip("."))
        for line in _printed_results(result)
    ]
    assert values == [-2.0, 0.0, 1.0]
    assert "over 10 sweeps, after a burn-in of 10 sweeps" in result.stdout


def _no_ffmpeg():
    """Make matplotlib report that ffmpeg is not installed"""
    return mock.patch.object(
        manimation.writers, "is_available", return_value=False
    )


def test_run_without_video_needs_no_ffmpeg():
    with _no_ffmpeg(), mock.patch.object(manimation, "FFMpegWriter") as writer:
        result = _invoke()
    assert result.exit_code == 0, result.output
    assert len(_printed_results(result)) == 3
    writer.assert_not_called()


def test_video_without_ffmpeg_says_how_to_install_it(tmp_path):
    output = tmp_path / "out.mp4"
    with _no_ffmpeg():
        result = _invoke("--video", "--output", str(output))
    assert result.exit_code == 1
    assert "brew install ffmpeg" in result.output
    assert not output.exists()


def test_video_of_a_short_run_records_every_sweep(tmp_path):
    # A run shorter than FRAMES_PER_VIDEO sweeps used to divide by zero
    output = str(tmp_path / "out.mp4")
    with (
        mock.patch.object(
            manimation.writers, "is_available", return_value=True
        ),
        mock.patch.object(manimation, "FFMpegWriter") as writer_cls,
    ):
        result = _invoke("--video", "--output", output)
    assert result.exit_code == 0, result.output
    writer = writer_cls.return_value
    assert writer.saving.call_args.args[1] == output
    assert writer.grab_frame.call_count == 20


def _seeded_run(seed):
    rng = np.random.default_rng(seed)
    lattice = IsingLattice(temperature=2, initial_state="r", size=8, rng=rng)
    run(lattice, 10, rng=rng)
    return lattice.system


def test_seed_repeats_a_run():
    np.testing.assert_array_equal(_seeded_run(7), _seeded_run(7))
    assert not np.array_equal(_seeded_run(7), _seeded_run(8))
    runs = [_invoke("--seed", "7") for _ in range(2)]
    assert _printed_results(runs[0]) == _printed_results(runs[1])


@pytest.mark.parametrize(
    "args",
    [
        ["--temperature", "0"],  # T = 0 divides by zero in exp(-E/T)
        ["--temperature", "-1"],
        ["--size", "1"],  # a site would be its own neighbour
        ["--seed", "-1"],  # numpy seeds are non-negative
    ],
)
def test_cli_rejects_values_the_model_cannot_run(args):
    result = _invoke(*args)
    assert result.exit_code == 2, result.output
