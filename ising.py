import contextlib
from dataclasses import dataclass

import numpy as np
import matplotlib.animation as manimation
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from tqdm import tqdm
import click

FRAMES_PER_VIDEO = 75


class IsingLattice:
    def __init__(self, temperature, initial_state, size, rng=None):
        self.size = size
        self.T = temperature
        self.system = self._build_system(
            initial_state, np.random.default_rng(rng)
        )

    @property
    def sqr_size(self):
        return (self.size, self.size)

    def _build_system(self, initial_state, rng):
        """Build the system

        Build either a randomly distributed system or a homogeneous system (for
        watching the deterioration of magnetization

        Parameters
        ----------
        initial_state : str: "r" or other
            Initial state of the lattice.  currently only random ("r") initial
            state, or uniformly magnetized, is supported
        rng : numpy.random.Generator
            Generator that draws a random initial state
        """

        if initial_state == "r":
            system = rng.choice(np.array([-1, 1], np.int8), self.sqr_size)
        elif initial_state == "u":
            system = np.ones(self.sqr_size, np.int8)
        else:
            raise ValueError(
                "Initial State must be 'r', random, or 'u', uniform"
            )

        return system

    def _bc(self, i):
        """Apply periodic boundary condition

        Check if a lattice site coordinate falls out of bounds. If it does,
        apply periodic boundary condition

        Assumes lattice is square

        Parameters
        ----------
        i : int
            lattice site coordinate

        Return
        ------
        int
            corrected lattice site coordinate
        """
        if i >= self.size:
            return 0
        if i < 0:
            return self.size - 1
        else:
            return i

    @property
    def n_sites(self):
        """Number of spins in the lattice, N^2"""
        return self.size**2

    def flip_energy(self, N, M):
        """Energy change from flipping the spin at one lattice site

        The spin S_n,m interacts with its 4 nearest neighbours, so flipping
        it changes the total energy by

            dE = 2 J S_n,m (S_n+1,m + S_n-1,m + S_n,m+1 + S_n,m-1)

        with J = 1 and S_n,m the spin before the flip.

        Parameters
        ----------
        N : int
            lattice site coordinate
        M : int
            lattice site coordinate

        Return
        ------
        int
            energy change dE, in units of J
        """
        return (
            2
            * self.system[N, M]
            * (
                self.system[self._bc(N - 1), M]
                + self.system[self._bc(N + 1), M]
                + self.system[N, self._bc(M - 1)]
                + self.system[N, self._bc(M + 1)]
            )
        )

    @property
    def total_energy(self):
        """Total energy of the lattice, E = -J sum_<ij> S_i S_j

        The sum runs over nearest-neighbour bonds, each counted once by
        pairing every site with its right and lower neighbour (periodic).
        J = 1, so a uniform lattice has E = -2 per site and a checkerboard
        has E = +2 per site.
        """
        s = self.system
        bonds = s * (np.roll(s, -1, axis=0) + np.roll(s, -1, axis=1))
        return -int(np.sum(bonds, dtype=np.int64))

    @property
    def magnetization(self):
        """Absolute magnetization per site of the current state, |M| / N^2

        A fraction from 0 (no net alignment) to 1 (every spin aligned).
        """
        return abs(int(np.sum(self.system, dtype=np.int64))) / self.n_sites


# eq=False: comparing the sample arrays with == would be ambiguous
@dataclass(frozen=True, eq=False)
class Measurements:
    """Thermal averages from the states sampled during a run

    The run samples the lattice once per sweep after its burn-in, and the
    averages below are over those samples, with J = k_B = 1.

    Attributes
    ----------
    temperature : float
        temperature T of the run, in units of J / k_B
    n_sites : int
        number of spins, N^2
    energies : numpy.ndarray
        total energy E of each sampled state
    magnetizations : numpy.ndarray
        absolute magnetization per site, |M| / N^2, of each sampled state
    """

    temperature: float
    n_sites: int
    energies: np.ndarray
    magnetizations: np.ndarray

    @property
    def energy_per_site(self):
        """Internal energy per site, <E> / N^2"""
        return float(np.mean(self.energies)) / self.n_sites

    @property
    def heat_capacity_per_site(self):
        """Heat capacity per site, c = (<E^2> - <E>^2) / (N^2 T^2)"""
        return float(np.var(self.energies)) / (
            self.n_sites * self.temperature**2
        )

    @property
    def magnetization_per_site(self):
        """Mean absolute magnetization per site, <|M|> / N^2"""
        return float(np.mean(self.magnetizations))


class FFmpegNotFoundError(RuntimeError):
    """A video was requested, but matplotlib cannot find ffmpeg"""


@contextlib.contextmanager
def _video_recorder(lattice, output, sweeps, fps=10, dpi=100):
    """Write the lattice to a video file while the simulation runs

    Yields a callback, ``record(sweep)``, that adds the lattice as a frame
    every ``sweeps // FRAMES_PER_VIDEO`` sweeps, or every sweep in a run
    shorter than ``FRAMES_PER_VIDEO`` sweeps.

    Raises
    ------
    FFmpegNotFoundError
        If matplotlib cannot find ffmpeg
    """
    if not manimation.writers.is_available("ffmpeg"):
        raise FFmpegNotFoundError(
            "Writing a video needs ffmpeg, which matplotlib cannot find. "
            "Install it (macOS: brew install ffmpeg; Debian or Ubuntu: "
            "sudo apt install ffmpeg), or run without --video."
        )

    # Draw on an Agg canvas: writing a file needs no window or GUI backend
    fig = Figure()
    FigureCanvasAgg(fig)
    img = fig.add_subplot().imshow(
        lattice.system, interpolation="nearest", cmap="jet", vmin=-1, vmax=1
    )
    writer = manimation.FFMpegWriter(fps=fps)
    frame_interval = max(1, sweeps // FRAMES_PER_VIDEO)

    def record(sweep):
        if sweep % frame_interval == 0:
            img.set_data(lattice.system)
            writer.grab_frame()

    with writer.saving(fig, output, dpi):
        yield record


def run(
    lattice, sweeps, burn_in=None, video=False, output="ising.mp4", rng=None
):
    """Run the simulation, flipping spins of the lattice in place

    Each sweep makes one Metropolis flip attempt per site, at sites chosen
    at random. After the burn-in, the run samples the lattice's energy and
    magnetization once at the end of every sweep.

    Parameters
    ----------
    lattice : IsingLattice
        Lattice to evolve
    sweeps : int
        Number of sweeps to run, burn-in included
    burn_in : int or None
        Number of initial sweeps to run before sampling starts, so the
        averages leave out the approach to equilibrium. Must be less than
        ``sweeps``. None burns in for half of the sweeps
    video : bool
        Write a video of the lattice to ``output``. Only a video needs ffmpeg
    output : str
        Path of the video file, used only when ``video`` is True
    rng : None, int or numpy.random.Generator
        Seed or generator for choosing sites and accepting flips

    Returns
    -------
    Measurements
        The sampled energies and magnetizations, and their thermal averages

    Raises
    ------
    ValueError
        If ``sweeps`` is less than 1, or ``burn_in`` is not in [0, sweeps)
    FFmpegNotFoundError
        If ``video`` is True and matplotlib cannot find ffmpeg
    """
    if burn_in is None:
        burn_in = sweeps // 2
    if sweeps < 1 or not 0 <= burn_in < sweeps:
        raise ValueError(
            f"need sweeps >= 1 and 0 <= burn_in < sweeps, got "
            f"sweeps={sweeps}, burn_in={burn_in}"
        )

    rng = np.random.default_rng(rng)
    energies = []
    magnetizations = []
    recording = (
        _video_recorder(lattice, output, sweeps)
        if video
        else contextlib.nullcontext()
    )

    with recording as record:
        for sweep in tqdm(range(sweeps)):
            # Randomly select one site per flip attempt, and a die for each
            sites = rng.integers(0, lattice.size, (lattice.n_sites, 2))
            dice = rng.random(lattice.n_sites)

            for (N, M), die in zip(sites.tolist(), dice.tolist()):
                # Energy change if the spin is flipped
                E = lattice.flip_energy(N, M)

                # "Roll the dice" to see if the spin is flipped
                if E <= 0:
                    lattice.system[N, M] *= -1
                elif np.exp(-E / lattice.T) > die:
                    lattice.system[N, M] *= -1

            if sweep >= burn_in:
                energies.append(lattice.total_energy)
                magnetizations.append(lattice.magnetization)

            if record is not None:
                record(sweep)

    return Measurements(
        temperature=lattice.T,
        n_sites=lattice.n_sites,
        energies=np.array(energies, dtype=float),
        magnetizations=np.array(magnetizations),
    )


@click.command()
@click.option(
    "--temperature",
    "-t",
    default=0.5,
    type=click.FloatRange(min=0, min_open=True),
    show_default=True,
    help="temperature of the system",
)
@click.option(
    "--initial-state",
    "-i",
    default="r",
    type=click.Choice(["r", "u"], case_sensitive=False),
    show_default=True,
    help="(R)andom or (U)niform initial state of the system",
)
@click.option(
    "--size",
    "-s",
    default=100,
    type=click.IntRange(min=2),
    show_default=True,
    help="Number of sites, M, in the MxM lattice",
)
@click.option(
    "--sweeps",
    default=100,
    type=click.IntRange(min=1),
    show_default=True,
    help="Number of sweeps to run, burn-in included. "
    "A sweep is one flip attempt per site",
)
@click.option(
    "--burn-in",
    type=click.IntRange(min=0),
    show_default="half of --sweeps",
    help="Number of initial sweeps to leave out of the averages",
)
@click.option(
    "--video",
    is_flag=True,
    help="Record a video of the simulation progression (needs ffmpeg)",
)
@click.option(
    "--output",
    "-o",
    default="ising.mp4",
    type=click.Path(dir_okay=False),
    show_default=True,
    help="Video file to write with --video",
)
@click.option(
    "--seed",
    type=click.IntRange(min=0),
    help="Seed for the random number generator, to repeat a run exactly",
)
def main(
    temperature, initial_state, size, sweeps, burn_in, video, output, seed
):
    if burn_in is None:
        burn_in = sweeps // 2
    if burn_in >= sweeps:
        raise click.BadParameter(
            "must be less than --sweeps, so that the run samples at least "
            "one sweep",
            param_hint="--burn-in",
        )

    rng = np.random.default_rng(seed)
    lattice = IsingLattice(
        temperature=temperature, initial_state=initial_state, size=size, rng=rng
    )
    try:
        measured = run(
            lattice,
            sweeps,
            burn_in=burn_in,
            video=video,
            output=output,
            rng=rng,
        )
    except FFmpegNotFoundError as err:
        raise click.ClickException(str(err)) from err

    results = [
        ("Energy per site [J]", measured.energy_per_site),
        ("Heat capacity per site [k_B]", measured.heat_capacity_per_site),
        ("Magnetization per site |m|", measured.magnetization_per_site),
    ]
    print(
        f"Averages over {sweeps - burn_in} sweeps, "
        f"after a burn-in of {burn_in} sweeps"
    )
    for label, value in results:
        print(f"{label + ':':.<32}{value:.4f}")


if __name__ == "__main__":
    main()
