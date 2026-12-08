import contextlib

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
            system = rng.choice([-1, 1], self.sqr_size)
        elif initial_state == "u":
            system = np.ones(self.sqr_size)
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

    def energy(self, N, M):
        """Calculate the energy of spin interaction at a given lattice site
        i.e. the interaction of a Spin at lattice site n,m with its 4 neighbors

        - S_n,m*(S_n+1,m + Sn-1,m + S_n,m-1, + S_n,m+1)

        Parameters
        ----------
        N : int
            lattice site coordinate
        M : int
            lattice site coordinate

        Return
        ------
        float
            energy of the site
        """
        return (
            -2
            * self.system[N, M]
            * (
                self.system[self._bc(N - 1), M]
                + self.system[self._bc(N + 1), M]
                + self.system[N, self._bc(M - 1)]
                + self.system[N, self._bc(M + 1)]
            )
        )

    @property
    def internal_energy(self):
        e = 0
        E = 0
        E_2 = 0

        for i in range(self.size):
            for j in range(self.size):
                e = self.energy(i, j)
                E += e
                E_2 += e**2

        U = (1.0 / self.size**2) * E
        U_2 = (1.0 / self.size**2) * E_2

        return U, U_2

    @property
    def heat_capacity(self):
        U, U_2 = self.internal_energy
        return U_2 - U**2

    @property
    def magnetization(self):
        """Find the overall magnetization of the system"""
        return np.abs(np.sum(self.system) / self.size**2)


class FFmpegNotFoundError(RuntimeError):
    """A video was requested, but matplotlib cannot find ffmpeg"""


@contextlib.contextmanager
def _video_recorder(lattice, output, epochs, fps=10, dpi=100):
    """Write the lattice to a video file while the simulation runs

    Yields a callback, ``record(epoch)``, that adds the lattice as a frame
    every ``epochs // FRAMES_PER_VIDEO`` epochs, or every epoch in a run
    shorter than ``FRAMES_PER_VIDEO`` epochs.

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
    frame_interval = max(1, epochs // FRAMES_PER_VIDEO)

    def record(epoch):
        if epoch % frame_interval == 0:
            img.set_data(lattice.system)
            writer.grab_frame()

    with writer.saving(fig, output, dpi):
        yield record


def run(lattice, epochs, video=False, output="ising.mp4", rng=None):
    """Run the simulation, flipping spins of the lattice in place

    Parameters
    ----------
    lattice : IsingLattice
        Lattice to evolve
    epochs : int
        Number of single-spin flip attempts
    video : bool
        Write a video of the lattice to ``output``. Only a video needs ffmpeg
    output : str
        Path of the video file, used only when ``video`` is True
    rng : None, int or numpy.random.Generator
        Seed or generator for choosing sites and accepting flips

    Raises
    ------
    FFmpegNotFoundError
        If ``video`` is True and matplotlib cannot find ffmpeg
    """
    rng = np.random.default_rng(rng)
    recording = (
        _video_recorder(lattice, output, epochs)
        if video
        else contextlib.nullcontext()
    )

    with recording as record:
        for epoch in tqdm(range(epochs)):
            # Randomly select a site on the lattice
            N, M = rng.integers(0, lattice.size, 2)

            # Calculate energy of a flipped spin
            E = -1 * lattice.energy(N, M)

            # "Roll the dice" to see if the spin is flipped
            if E <= 0.0:
                lattice.system[N, M] *= -1
            elif np.exp(-E / lattice.T) > rng.random():
                lattice.system[N, M] *= -1

            if record is not None:
                record(epoch)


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
    "--epochs",
    "-e",
    default=1_000_000,
    type=int,
    show_default=True,
    help="Number of iterations to run the simulation for",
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
def main(temperature, initial_state, size, epochs, video, output, seed):
    rng = np.random.default_rng(seed)
    lattice = IsingLattice(
        temperature=temperature, initial_state=initial_state, size=size, rng=rng
    )
    try:
        run(lattice, epochs, video=video, output=output, rng=rng)
    except FFmpegNotFoundError as err:
        raise click.ClickException(str(err)) from err

    print(f"{'Net Magnetization [%]:':.<25}{lattice.magnetization:.2f}")
    print(f"{'Heat Capacity [AU]:':.<25}{lattice.heat_capacity:.2f}")


if __name__ == "__main__":
    main()
