from unittest import mock

import matplotlib.animation as manimation
import numpy as np
import pytest
from click.testing import CliRunner

from ising import IsingLattice, main, run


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
    "i, system, e",
    [
        (
            (1, 1),
            np.array([[1, 1, 1], [1, 1, 1], [1, 1, 1]]),
            -8,
        ),  # most probable state
        (
            (1, 1),
            np.array([[-1, -1, -1], [-1, -1, -1], [-1, -1, -1]]),
            -8,
        ),  # most probable state
        (
            (1, 1),
            np.array([[-1, -1, -1], [-1, 1, -1], [-1, -1, -1]]),
            8,
        ),  # least probable state
        (
            (1, 1),
            np.array([[1, -1, 1], [-1, 1, 1], [1, 1, 1]]),
            0,
        ),  # 50/50 state
    ],
)
def test_energy_calculation_is_correct(i, system, e):
    lattice = IsingLattice(temperature=1, initial_state="u", size=3)
    lattice.system = system
    _e = lattice.energy(*i)
    assert _e == e  # is the returned value the true value


@pytest.mark.skip("TODO")
def check_internel_energy_is_correct():
    pass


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


TINY_RUN = ["--size", "4", "--epochs", "20"]


def _invoke(*args):
    return CliRunner().invoke(main, [*TINY_RUN, *args])


def _printed_results(result):
    # stdout alone: tqdm draws its progress bar on stderr
    return [
        line
        for line in result.stdout.splitlines()
        if line.startswith(("Net Magnetization", "Heat Capacity"))
    ]


def _no_ffmpeg():
    """Make matplotlib report that ffmpeg is not installed"""
    return mock.patch.object(
        manimation.writers, "is_available", return_value=False
    )


def test_run_without_video_needs_no_ffmpeg():
    with _no_ffmpeg(), mock.patch.object(manimation, "FFMpegWriter") as writer:
        result = _invoke()
    assert result.exit_code == 0, result.output
    assert len(_printed_results(result)) == 2
    writer.assert_not_called()


def test_video_without_ffmpeg_says_how_to_install_it(tmp_path):
    output = tmp_path / "out.mp4"
    with _no_ffmpeg():
        result = _invoke("--video", "--output", str(output))
    assert result.exit_code == 1
    assert "brew install ffmpeg" in result.output
    assert not output.exists()


def test_video_of_a_short_run_records_every_epoch(tmp_path):
    # A run shorter than FRAMES_PER_VIDEO epochs used to divide by zero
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
    run(lattice, 500, rng=rng)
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
