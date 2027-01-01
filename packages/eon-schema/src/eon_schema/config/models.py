"""L1 full job-config pydantic models (shared by eon-akmc + docs).

Authoritative home: ``eon_schema.config.models``. The eon-akmc module
``eon.schema`` re-exports this surface so Sphinx ``autopydantic_model``
targets and existing imports keep working.

For Main, Potential, Optimizer, Structure Comparison, Process Search,
RgpotPot, and Lineb, field names must match schema/eon_params.capnp
(Cap'n Proto L0 SSoT). Parity is enforced by tests/test_params_ssot.py.
"""

import math
import random
from pathlib import Path
from typing import Any, Optional, Union, get_args

from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    model_validator,
    validator,
)
from typing_extensions import Literal


class MainConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    job: Literal[
        "akmc",
        "basin_hopping",
        "displacement_sampling",
        "dynamics",
        "escape_rate",  # TODO(rg): Document
        "finite_differences",
        "global_optimization",
        "gp_surrogate",
        "hessian",
        "instanton",
        "lineb",
        "line_integral_tunneling",
        "minimization",
        "monte_carlo",
        "molecular_dynamics",
        "nudged_elastic_band",
        "parallel_replica",  # Alias for unbiased_parallel_replica
        "point",
        "prefactor",
        "process_search",
        "replica_exchange",
        "saddle_search",
        "safe_hyperdynamics",
        "structure_comparison",
        "tad",
        "unbiased_parallel_replica",  # Alias for parallel_replica
    ] = Field(
        default="akmc",
        description="The type of job to execute.",
    )
    """
    Options:
     - ``molecular_dynamics``: Molecular dynamics.
     - ``parallel_replica``: Calculate the rare-event dynamics of the system by combining transitions observed from multiple trajectories run in parallel.
     - ``saddle_search``: Do a saddle point search using a minimum mode method.
     - ``displacement_sampling``: Job to sample different displacement methods and parameters to see which are the most efficient.
     - ``process_search``: Combined saddle search, minimizations, and prefactor calculations. Used by the aKMC method.
     - ``basin_hopping``: Search for global minimum using basin hopping method.
     - ``minimization``: Find the minimum from an initial configuration.
     - ``akmc``: Run an adaptive kinetic monte carlo simulation.
     - ``hessian``: Calculate the Hessian matrix for the specified configuration in a process.
     - ``finite_differences``: Finite difference methods.
     - ``global_optimization``: Global optimization methods.
     - ``gp_surrogate``: Gaussian process surrogate methods.
     - ``monte_carlo``: Monte Carlo methods.
     - ``nudged_elastic_band``: Nudged elastic band methods.
     - ``point``: Single point calculation.
     - ``prefactor``: Prefactor calculations.
     - ``replica_exchange``: Replica exchange methods.
     - ``safe_hyperdynamics``: Safe hyperdynamics methods.
     - ``structure_comparison``: Structure comparison methods.
     - ``tad``: Temperature-accelerated dynamics.
    """
    random_seed: int = Field(
        # See https://click.rgoswami.me/pyrandint
        # for a few caveats on getrandbits
        default_factory=lambda: random.getrandbits(32),
        description="Takes an integer for the random seed. If this number is less than zero the current time is used as the random seed. If it is not defined, a 32 bit sized integer is used.",
    )
    temperature: float = Field(
        default=300.0, description="The temperature that the job will run at."
    )
    finite_difference: float = Field(
        default=0.01,
        description="The finite difference distance to use for dimer, hessian, lanczos, and optimization methods.",
    )
    checkpoint: bool = Field(
        default=False, description="Resuming search from checkpoint files."
    )
    quiet: bool = Field(default=False, description="Disable logging to stdout.")
    write_log: bool = Field(
        default=True, description="Enable writing log to client.log file."
    )
    write_con_forces: bool = Field(
        default=False,
        description=(
            "Write 'Forces of Component' sections into .con outputs so"
            " restarts co-load forces and energy without re-evaluating the"
            " potential. Off by default: classic con readers (e.g. ASE's eon"
            " parser) reject frames that carry force sections."
        ),
    )
    max_force_calls: int = Field(
        default=0,
        description="The maximum number of total force calls per job. The default, 0, means unlimited force calls. If this limit is reached, an error code 1017 is thrown and shows up in the client log.",
    )
    remove_net_force: bool = Field(
        default=True,
        description="If True, ensures that the net force on the system of atoms is zero by adjusting the force on each free atom.",
    )
    input_format: str = Field(
        default="",
        description=(
            "When set to a chemfiles format such as xyz, a request for"
            " pos.con reads pos.<format> when that file exists. Empty or"
            " con keeps readcon. Output stays .con."
        ),
    )
    cell: str = Field(
        default="",
        description=(
            "Fallback cell for a foreign file that carries none: three"
            " numbers a b c, or nine row-major lattice numbers. Empty"
            " leaves the cell unset."
        ),
    )
    pbc: bool = Field(
        default=True,
        description="Periodicity of the fallback cell supplied by cell.",
    )
    default_vacuum: float = Field(
        default=10.0,
        description=(
            "Angstrom of vacuum on every side of the non-periodic box"
            " built when a foreign file and cell both omit a cell."
        ),
    )
    single_threaded_client: bool = Field(
        default=False,
        description=(
            "Run eonclient on one thread. The logger then has no backend"
            " thread and is drained by the compute thread, so the process"
            " shows a single thread for the whole job. Requires"
            " ``parallel = false`` in the same section, otherwise the client"
            " stops with an error. Read once, from the first parameter file"
            " the client loads. Off by default, which keeps Quill's logging"
            " thread."
        ),
    )


class StructureComparisonConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    energy_difference: float = Field(
        default=0.01,
        description="How different in energy two configurations must be to be considered different structures.",
    )
    distance_difference: float = Field(
        default=0.1,
        description="The maximum distance two mapped atoms may be for two configurations to be considered equivalent.",
    )
    indistinguishable_atoms: bool = Field(
        default=True,
        description="Use an algorithm to compare structures that does not distinguish between atoms of the same element. The numbering of the atoms does not affect the structural comparison.",
    )
    check_rotation: bool = Field(
        default=False,
        description="Finds optimal overlap of structures via rotation before comparing them. Use this option in systems where structures can become rotated, such as nanoparticles.",
    )
    brute_neighbors: bool = Field(
        default=False,
        description="Determine neighbors by brute force (use this with nonorthogonal boxes).",
    )
    neighbor_cutoff: float = Field(
        default=3.3,
        description="Atoms within this distance of each other are considered neighbors.",
    )
    use_covalent: bool = Field(
        default=False,
        description="Use the covalent radii of atoms to determine neighbors.",
    )
    covalent_scale: float = Field(
        default=1.3,
        description="Scale factor for covalent radii when determining neighbors.",
    )
    remove_translation: bool = Field(
        default=True,
        description="Remove translational components when comparing structures.",
    )


class AKMCConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    confidence: float = Field(
        default=0.99,
        description="The confidence (out of 1.0) criterion for moving to the next state.",
    )
    server_side_process_search: bool = Field(
        default=False,
        description='If true, the server does not send out "process_search" jobs. Instead, it manages individual dimer, minimization, and Hessian calculations. This option is usually used when a single "process_search" job will take a long time (hours or longer).',
    )
    thermally_accessible_window: float = Field(
        default=20.0,
        description="Processes with barriers within this number of kT above the lowest barrier will be used in the rate table and for confidence calculations.",
    )
    thermally_accessible_buffer: float = Field(
        default=0.0,
        description="Processes with barriers of thermally_accessible_window + thermally_accessible_buffer will be stored, in the event that they are thermally accessible later, but are not used in the rate table or for the confidence calculations. Processes with barriers higher than the sum of these two values will be discarded.",
    )
    max_kmc_steps: int = Field(
        default=0,
        description="The maximum number of KMC transitions in a row. In MPI or continuous mode, eOn will exit after performing this many KMC steps. If this is set to 0, eOn will run forever.",
    )
    confidence_scheme: Literal["old", "new", "sampling", "dynamics", "amsel"] = Field(
        default="new", description="The scheme used for confidence calculation."
    )
    """
    Options:
    - ``old``: Traditional confidence scheme based on the number of unique processes (:math:`Nf`) and the number of searches (:math:`Ns`).
    - ``new``: Enhanced confidence scheme using a mathematical function to account for the ratio of :math:`Nf` to :math:`Ns`.
    - ``sampling``: Confidence based on sampling probabilities derived from the repeat counts of processes.
    - ``dynamics``: Confidence derived from molecular dynamics, considering time extrapolation and rates at different temperatures.
    - ``amsel``: The score :any:`eon.schema.AmselConfig.state_confidence` names, from the ``amsel`` package.
    """
    confidence_correction: bool = Field(
        default=False,
        description="If true, applies a correction to the confidence calculation.",
    )
    max_rate: float = Field(
        default=0.0,
        description="Sets the maximum allowable rate for a process. If a calculated rate exceeds this value, it is capped to prevent exceedingly high rates from dominating the simulation. This helps in maintaining numerical stability and realistic dynamics in the simulation.",
    )
    eq_rate: float = Field(
        default=0.0,
        description="Sets the equilibrium rate. If the forward and reverse rates exceed this value, they are adjusted to maintain equilibrium conditions. This prevents exceedingly high rates from dominating the simulation and ensures that both forward and reverse processes are considered symmetrically.",
    )


class BasinHoppingConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    steps: int = Field(
        default=10000,
        description="Number of steps to take at the assigned temperature.",
    )
    displacement: float = Field(
        default=0.5, description="Displacement in each degree of freedom."
    )
    write_unique: bool = Field(
        default=False,
        description="If true, the client will write out all the unique geometries and their energies",
    )
    """
    The files are named ``min_xxxxx.con`` and ``energy_xxxxx.con``, where
    'xxxxx' corresponds to the Monte Carlo step where the structure was first
    seen. For clusters it is important to set
    :any:`eon.schema.StructureComparisonConfig.check_rotation`.
    """
    initial_state_pool_size: int = Field(
        default=1,
        description="Number of lowest energy states in the pool from which the initial structures are drawn.",
    )
    """
    A value of 1 ensures simulation always starts from the lowest energy found so far.
    """
    initial_random_structure_probability: float = Field(
        default=0.0,
        description="Probability that the initial structure is generated randomly.",
    )
    push_apart_distance: float = Field(
        default=0.4,
        description="Push atoms apart until no atoms are closer than this distance.",
    )
    """
    This criterion is enforced for **both** the initial structure and all those
    generated by random displacement.
    """
    adjust_displacement: bool = Field(
        default=True,
        description="Flag to automatically adjust the displacement to meet the target acceptance ratio.",
    )
    adjust_fraction: float = Field(
        default=0.05,
        description="Fraction by which to change the step size in order to meet the target acceptance ratio.",
    )
    adjust_period: int = Field(
        default=10,
        description="Number of Monte Carlo steps between adjustments of the step size.",
    )
    target_ratio: float = Field(
        default=0.5,
        description="Target acceptance ratio used to determine whether to increase or decrease the step size.",
    )
    displacement_distribution: Literal["gaussian", "uniform"] = Field(
        default="uniform",
        description="Distribution used for the displacement of each atom.",
    )
    """
    :any:`eon.schema.BasinHoppingConfig.displacement` for the **gaussian** will
    serve as the standard deviation of the normal distribution used to select
    displacements.

    **uniform** will select a random number between the positive and negative
    values of :any:`eon.schema.BasinHoppingConfig.displacement`.
    """
    displacement_algorithm: Literal["standard", "linear", "quadratic"] = Field(
        default="standard",
        description="How the maximum displacement changes: standard, linear, or quadratic. The client reads this key.",
    )
    quenching_steps: int = Field(
        default=0,
        description="Number of quenching steps.",
    )
    swap_probability: float = Field(
        default=0.0,
        description="Probability (in range [0,1]) that a swapping step takes place instead of a displacement step.",
    )
    """
    The swap step selects two atoms of different elements and swaps their position.
    """
    single_atom_displace: bool = Field(
        default=False, description="Displace only one atom per step."
    )
    jump_max: int = Field(
        default=10,
        description="Number of consecutive rejected steps after which jump steps should be taken. The default is 10, the same count the client uses when the key is omitted.",
    )
    """
    This provides a more global search when the structure is stuck in a certain
    basin. The number of jump steps is assigned in
    :any:`eon.schema.BasinHoppingConfig.jump_steps`. See
    :cite:t:`bh-iwamatsuBasinHoppingOccasional2004` for more details.
    """
    significant_structure: bool = Field(
        default=True, description="Displace from minimized structures."
    )
    """Implements the method of :cite:t:`bh-whiteInvestigationTwoApproaches1998`."""
    jump_steps: int = Field(
        default=0,
        description="Number of jump steps to take after jump_max consecutive rejections.",
    )


class PathsConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    main_directory: str = Field(
        default="./",
        description="This is the root directory of the simulation. Configuration files and the initial reactant are here and by default all of the simulation data will be stored under this directory.",
    )
    jobs_out: str = Field(default=None, description="Directory for job outputs.")
    jobs_in: str = Field(default=None, description="Directory for job inputs.")
    incomplete: str = Field(default=None, description="Directory for incomplete jobs.")
    states: str = Field(
        default=None,
        description="Directory where all of the information about individual states is located.",
    )
    results: str = Field(default=None, description="Directory for storing results.")
    potential_files: str = Field(
        default=None,
        description="Directory for extra files needed by the client for the potential.",
    )
    bh_minima: str = Field(default=None, description="Directory for BH minima.")
    kdb_scratch: str = Field(
        default=None, description="Directory for KDB scratch files."
    )
    kdb: str = Field(default=None, description="Directory for KDB files.")
    superbasins: str = Field(default=None, description="Directory for superbasins.")
    superbasin_recycling: str = Field(
        default=None, description="Directory for superbasin recycling."
    )
    scratch: str = Field(default=None, description="Directory for scratch files.")

    @model_validator(mode="before")
    def set_default_paths(cls, values: dict[str, Any]) -> dict[str, Any]:
        main_directory = values.get("main_directory", "./")
        root = Path(main_directory)

        def _dir(*parts: str) -> str:
            p = root.joinpath(*parts)
            s = str(p)
            return s if s.endswith(("/", "\\")) else s + "/"

        defaults = {
            "jobs_out": _dir("jobs", "out"),
            "jobs_in": _dir("jobs", "in"),
            "incomplete": _dir("jobs", "incomplete"),
            "states": _dir("states"),
            "results": main_directory,
            "potential_files": str(root / "potfiles"),
            "bh_minima": str(root / "minima"),
            "kdb_scratch": _dir("kdbscratch"),
            "kdb": _dir("kdb"),
            "superbasins": _dir("superbasins"),
            "superbasin_recycling": str(root / "SB_recycling"),
            "scratch": _dir("jobs", "scratch"),
        }
        for field, default in defaults.items():
            if values.get(field) is None:
                values[field] = default
        return values


class CommunicatorConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    type: Literal["local", "local_lib", "inprocess", "cluster", "mpi"] = Field(
        default="local",
        description="Communicator type",
    )
    """
    Options:
     - 'local': Subprocess ``eonclient`` on the same machine (file-based jobs).
     - 'local_lib' / 'inprocess': In-process ``pyeonclient.Matter`` (no client binary;
       requires ``-Dwith_pyeonclient=true``). Structures stay Matter end-to-end.
     - 'cluster': Job scheduler via user shell scripts.
     - 'mpi': Server and clients as an MPI job.
    """
    jobs_per_bundle: int = Field(
        default=1,
        description="Number of jobs per bundle.",
    )
    """
    In ``eOn``, a job is defined as a task that the ``eonclient`` executes, such
    as a process search or a parallel replica run. Sometimes it makes sense to
    run more than one of the same type of job at a time.

    For example, when using empirical potentials to do saddle searches a single
    search might only take several seconds on modern CPUs. In order to improve
    performance more than one client job (*e.g.*, process search, dimer,
    minimization) can be run at the same time.
    """
    num_jobs: int = Field(
        default=1,
        description="Number of jobs.",
    )
    """
    The meaning of this variable changes depending on the communicator type. For
    ``local``, it is the number of jobs run every time the program is invoked. For
    ``cluster``, it is the desired sum of the queued and running jobs.
    """
    max_jobs: int = Field(
        default=0,
        description="Maximum number of akmc jobs that can be running at once for the current state.",
    )
    """
    For communicators with queues (``cluster``), no more jobs will be queued if
    the number of jobs queued and in progress equals or exceeds this number. A
    default of 0 means unlimited.
    """
    client_path: str = Field(
        default="eonclient",
        description="Path to the eon client binary.",
    )
    """
    If only a name and not a path is given, ``eOn`` looks for the binary in the
    same directory as the configuration file. If not found there, it searches
    through the directories in the ``$PATH`` environment variable.
    """
    number_of_CPUs: int = Field(
        default=1,
        description="Number of jobs that will run simultaneously for the local communicator.",
    )
    script_path: str = Field(
        default="./",
        description="Path to the user-defined scripts for submitting jobs to the communicator for the cluster communicator.",
    )
    name_prefix: str = Field(
        default="eon",
        description="Prefix added to job names to make them identifiable by the user for the cluster communicator.",
    )
    queued_jobs: str = Field(
        default="queued_jobs.sh",
        description="Name of the script that returns the job IDs of all the running and queued jobs for the cluster communicator.",
    )
    """
    This may return more than just ``eOn`` jobs.
    """
    cancel_job: str = Field(
        default="cancel_job.sh",
        description="Name of the script that cancels a job for the cluster communicator.",
    )
    """
    Takes a single argument, the JobID.
    """
    submit_job: str = Field(
        default="submit_job.sh",
        description="Name of the script that submits a single job to the queuing system for the cluster communicator.",
    )
    """
    It takes two command line arguments. The first is the name of the job. This
    is not required for ``eOn`` use, but is highly recommended so that users can
    identify which job is which. The second argument is the working directory.
    This is the path where the ``eOn`` client should be executed. All of the
    needed client files will be placed in this directory. The script must return
    the job id of the submitted job. This is how ``eOn`` internally keeps track
    of jobs.
    """


class ProcessSearchConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    minimization_offset: float = Field(
        default=None,
        description="This is the distance images bracketing the saddle are displaced.",
    )
    """
    After a saddle is found, images are placed on either side of the saddle
    along the mode and minimized to ensure that the saddle is connected to the
    original minimum and to locate the product state.
    This defaults to being the same as
    :any:`eon.schema.OptimizerConfig.max_move`
    """
    minimize_first: bool = Field(
        default=True,
        description="Every time a process search is run by a client the reactant will be minimized first before doing any saddle searches.",
    )
    known_saddles: bool = Field(
        default=True,
        description="Stop a min-mode climb that reaches a saddle the state already has.",
    )
    """
    The server sends each min-mode process search the saddles found from
    its state: the processes, and the saddles of searches that converged
    but failed afterwards (not connected, bad prefactor, barrier out of
    window, unconverged minima, failed prefactor, negative barrier). A
    climb point with negative curvature that matches one of them in energy
    and structure, under the structure comparison, ends the search with
    status 23 before the endpoint minimizations. The server records it as a
    repeat of that process or as the same failed saddle again. Both the
    server and the client read the key; with it false the server sends no
    list and the client ignores one.
    """


class PrefactorConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    all_free_atoms: bool = Field(
        default=False,
        description="Account for all free atoms when determining the prefactor.",
    )
    filter_scheme: Literal["cutoff", "fraction"] = Field(
        default="fraction",
        description="Determines how to filter the atoms for use in the prefactor calculation.",
    )
    """
    Options:
    - ``cutoff``: includes atoms that move more than :any:`eon.schema.PrefactorConfig.min_displacement`
    - ``fraction``: includes atoms that make up :any:`eon.schema.PrefactorConfig.filter_fraction` of the total motion, prioritizing the atoms that move the most
    """
    filter_fraction: float = Field(
        default=0.9,
        description="When using filter_scheme ``fraction``, includes the atoms that move the most, limited to the number that make up ``filter_fraction`` of the total motion.",
    )
    min_displacement: float = Field(
        default=0.25,
        description="Minimum displacement for an atom to be included in the Hessian calculation. Used only with filter_scheme 'cutoff'.",
    )
    within_radius: float = Field(
        default=3.3,
        description="Atoms within this radius of moving atoms are included in the Hessian. Used only with filter_scheme 'cutoff'.",
    )
    default_value: float = Field(
        default=0.0,
        description="Calculate prefactor if zero, otherwise use given value instead of doing a full prefactor calculation.",
    )
    min_value: float = Field(
        default=1e9, description="Minimum value for a reasonable prefactor."
    )
    max_value: float = Field(
        default=1e21, description="Maximum value for a reasonable prefactor."
    )
    configuration: Literal["reactant", "saddle", "product"] = Field(
        default="reactant",
        description="Configuration for which the eigenfrequencies will be determined in a prefactor job.",
    )
    """
    Options:
     - ``reactant``
     - ``saddle``
     - ``product``.
    """
    rate_estimation: str = Field(
        default="htst",
        description="Rate estimation method used for the prefactor calculation.",
    )


class PotentialConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    mpi_poll_period: float = Field(
        default=0.25, description="Polling period for MPI potential."
    )
    # TODO(rg): move these around
    lammps_logging: bool = Field(default=False, description="Logging LAMMPS calls.")
    lammps_threads: int = Field(default=0, description="LAMMPS threads.")
    """
    More than one needs a LAMMPS with the OPENMP package.
    """
    ext_pot_path: str = Field(
        default="ext_pot", description="Path for the external potential."
    )
    pair_switch_width: float = Field(
        default=0.0,
        ge=0.0,
        description=(
            "Width in Angstrom of the C^2 quintic switch that takes the lj,"
            " ljcluster and morse_pt pair terms, and those terms of expr, to"
            " zero at their cutoff. 0 keeps the shifted truncation, whose"
            " force jumps at the cutoff."
        ),
    )
    pair_cutoff: float = Field(
        default=0.0,
        ge=0.0,
        description=(
            "Cutoff in Angstrom of the lj, ljcluster and morse_pt pair terms,"
            " and those terms of expr. 0 keeps each potential's own cutoff:"
            " 15 for LJ, 9.5 for Morse."
        ),
    )
    potential: Literal[
        "ams",
        "ase_pot",
        "ams_io",
        "ase_nwchem",
        "ase_orca",
        "catlearn",
        "cuh2",
        "dftd3",
        "dftd4",
        "eam_al",
        "edip",
        "emt",
        "expr",
        "ext_pot",
        "fehe",
        "gpr",
        "lammps",
        "lenosky_si",
        "lj",
        "ljcluster",
        "metatomic",
        "mopac",
        "morse_pt",
        "mpi",
        "rgpot",
        "socketnwchem",
        "SocketNWChem",
        "spce",
        "sw_si",
        "tersoff_si",
        "tip4p",
        "tip4p_h",
        "tip4p_pt",
        "unknown",
        "vasp",
        "xtb",
        "zbl",
    ] = Field(
        default="lj",
        description=(
            "Type of potential to execute. A known name matches in any "
            "case. An exact listed spelling wins."
        ),
    )
    """
    Options:
     - ``ams``: Amsterdam Modeling Suite potential.
     - ``ams_io``: Amsterdam Modeling Suite via the I/O.
     - ``ase_nwchem``: ASE interface for NWChem (``ase_nwcem`` is an accepted alias).
     - ``ase_orca``: ASE interface for ORCA quantum chemistry package.
     - ``cuh2``: Potential for copper hydride systems.
     - ``eam_al``: Embedded atom method parameterized for aluminum.
     - ``dftd3``: Grimme DFT-D3 via rgpot 3.1 s-dftd3 (``[D3Pot]``).
     - ``dftd4``: Grimme DFT-D4 via rgpot 3.1 dftd4 (``[D4Pot]``).
     - ``edip``: Environment-Dependent Interatomic Potential, for carbon.
     - ``emt``: Effective medium theory, for metals.
     - ``expr``: rgpot ExprPot algebra over named terms (``[ExprPot]``
       expression and comma-separated terms: lj, morse, zbl, d3, d4).
     - ``ext_pot``: External potential with system call interface.
     - ``fehe``: Potential for iron-hydrogen systems.
     - ``gpr``: Gaussian-process model of one set of atoms, through rgpot and
       libgpridge (``[GPRPot]``).
     - ``lammps``: The LAMMPS potentials.
     - ``lenosky_si``: Lenosky potential, for silicon.
     - ``lj``: Lennard-Jones potential in reduced units (served by rgpot).
     - ``ljcluster``: Lennard-Jones cluster potential (served by rgpot).
     - ``mopac``: rgpot 3.2 MOPACPot (libmopacc, default AM1; ``[MOPACPot]``).
     - ``morse_pt``: Morse potential for platinum (served by rgpot).
     - ``mpi``: Communicate with an MPI process to calculate energy and forces.
     - ``rgpot``: In-process rgpot backends (NWChem / CPMD / metatomic / xTB via dlopen).
     - ``spce``: Simple Point Charge model for water.
     - ``sw_si``: Stillinger-Weber potential, for silicon.
     - ``tersoff_si``: Tersoff pair potential with angular terms, for silicon.
     - ``tip4p``: Point charge model for water.
     - ``tip4p_h``: TIP4P model for water with hydrogen.
     - ``tip4p_pt``: TIP4P model for water on platinum.
     - ``unknown``: Placeholder for unknown potential type.
     - ``vasp``: Vienna Ab-Initio Simulation Program (VASP) interface.
     - ``xtb``: Extended Tight Binding model.
     - ``zbl``: Ziegler-Biersack-Littmark screened nuclear repulsion (served by rgpot).
    """
    emt_rasmussen: Optional[bool] = Field(
        default=False,
        description="Use the Rasmussen EMT parameterization.",
    )
    potentials_path: Optional[str] = Field(
        default=None,
        description="Directory of extra potential data files.",
    )
    log_potential: Optional[bool] = Field(
        default=None,
        description="If true, write timing information about each force call to client.log.",
    )

    @validator("potential", pre=True)
    def canonicalize_potential(cls, value):
        if not isinstance(value, str):
            return value
        allowed = get_args(cls.__annotations__["potential"])
        if value in allowed:
            return value
        folded = value.casefold()
        for token in allowed:
            if token.casefold() == folded:
                return token
        return value

    @validator("log_potential", always=True)
    def set_log_potential(cls, v, values):
        if v is None:
            potential = values.get("potential")
            if potential in {"mpi", "vasp"}:
                return True
            else:
                return False
        return v


class XTBPot(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    paramset: Literal["GFNFF", "GFN0xTB", "GFN1xTB", "GFN2xTB"] = Field(
        default="GFNFF", description="Parameter set for XTB potential."
    )
    accuracy: float = Field(default=1.0, description="Accuracy of the XTB calculation.")
    electronic_temperature: float = Field(
        default=0.0, description="Electronic temperature for XTB."
    )
    max_iterations: int = Field(
        default=250, description="Maximum number of XTB iterations."
    )
    uhf: int = Field(default=0, description="Multiplicity")
    charge: float = Field(default=0.0, description="Total charge")


class ZBLPot(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    cut_inner: float = Field(
        default=2.0, description="Distance where switching function begins."
    )
    cut_global: float = Field(
        default=2.5, description="Global cutoff for the ZBL interaction."
    )


class GPRPot(BaseModel):
    """Gaussian-process model of a potential energy surface (``potential = gpr``)."""

    model_config = ConfigDict(use_attribute_docstrings=True)

    model_path: str = Field(
        default="",
        description=(
            "Trained state written by gpridge (``gp-state.npz``). It fixes the"
            " fit, so the keys from ``process`` to ``use_rigid_null_deflation``"
            " keep their defaults. Exactly one of ``model_path`` and"
            " ``training_path`` is set."
        ),
    )
    training_path: str = Field(
        default="",
        description=(
            "NumPy ``.npz`` archive to fit a model to: ``R`` (n x 3N, Angstrom),"
            " ``E`` (n, eV), ``G`` = dE/dR (n x 3N, eV/Angstrom) and"
            " ``atomic_numbers`` (N); optional ``is_frozen`` and ``atom_types``."
        ),
    )
    library_path: str = Field(
        default="",
        description=(
            "The ``libgpridge`` to open. Empty takes the environment variable"
            " ``GPRIDGE_LIBRARY``, then the search path of the loader."
        ),
    )
    process: Literal["gaussian", "student_t"] = Field(
        default="gaussian",
        description=(
            "``student_t`` marginalizes the signal variance over an"
            " inverse-gamma prior."
        ),
    )
    fit_objective: Literal["maximum_a_posteriori", "marginal_likelihood"] = Field(
        default="maximum_a_posteriori",
        description=(
            "Objective of the hyperparameter fit: the marginal likelihood with"
            " the length-scale priors, or alone. The second also fits the noise."
        ),
    )
    prior_mean: Literal["constant", "zbl", "morse"] = Field(
        default="constant",
        description=(
            "Mean the process corrects: the mean of the training energies, the"
            " Ziegler-Biersack-Littmark repulsion, or Morse pair terms."
        ),
    )
    likelihood_noise_variance: float = Field(
        default=1.0e-4,
        gt=0.0,
        description=(
            "Noise variance of an energy (eV^2) and of a gradient component"
            " ((eV/Angstrom)^2)."
        ),
    )
    max_iterations: int = Field(
        default=400,
        ge=1,
        description=(
            "Iteration limit of the hyperparameter fit. A fit that reaches it is"
            " used."
        ),
    )
    function_tolerance: float = Field(
        default=1.0e-3, gt=0.0, description="Tolerance of the fit on the objective."
    )
    solution_tolerance: float = Field(
        default=1.0e-3,
        gt=0.0,
        description="Tolerance of the fit on the logarithms of the hyperparameters.",
    )
    student_t_shape: float = Field(
        default=1.0e-20,
        gt=0.0,
        description=(
            "Shape of the inverse-gamma prior of the signal variance. Only with"
            " ``process = student_t``."
        ),
    )
    student_t_scale: float = Field(
        default=1.0e-20,
        gt=0.0,
        description="Scale of that prior. Only with ``process = student_t``.",
    )
    frozen_activation_radius: float = Field(
        default=0.0,
        ge=0.0,
        description=(
            "Frozen atoms closer than this (Angstrom) to a moving atom in any"
            " training row enter the model. 0 takes every frozen atom."
        ),
    )
    rff_features: int = Field(
        default=0,
        ge=-1,
        description=(
            "Random Fourier features behind the posterior. 0 keeps the exact"
            " posterior, and -1 selects the count on held-out rows."
        ),
    )
    rff_force_tolerance_fraction: float = Field(
        default=0.0,
        ge=0.0,
        lt=1.0,
        description=(
            "Held-out force error that the selection accepts, as a fraction. 0"
            " derives it from the noise. Only with ``rff_features = -1``."
        ),
    )
    use_rigid_null_deflation: bool = Field(
        default=False,
        description=(
            "Deflate rigid motions from the training factorization. Only for"
            " ``process = gaussian`` without frozen atoms."
        ),
    )
    posterior_solver: Literal["library_default", "hs_svd", "cholesky"] = Field(
        default="library_default",
        description="Factorization behind the predictions.",
    )
    jitter_variance: float = Field(
        default=1.0e-4,
        ge=0.0,
        description=(
            "Added to the covariance diagonal, as a fraction of the variance of"
            " the training energies."
        ),
    )
    answer_outside_support: bool = Field(
        default=False,
        description=(
            "Answer a geometry that no training row is close to. By default such"
            " a call stops with an error."
        ),
    )
    predict_variance: bool = Field(
        default=True,
        description="Return the predictive variance of the energy with each call.",
    )


class SocketNWChemPot(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    host: str = Field(
        default="127.0.0.1", description="Host where the NWChem client will connect."
    )
    port: int = Field(
        default=9999, description="Port for the NWChem client to send data to eOn."
    )
    nwchem_settings: str = Field(
        default="nwchem_settings.nwi",
        description="Path to the user-provided file containing NWChem scientific settings (basis, theory, task, etc.).",
    )
    unix_socket_path: str = Field(
        default="eon_nwchem",
        description="The basename for the UNIX socket file. The full path will be /tmp/ipi_<basename>.",
    )
    unix_socket_mode: bool = Field(
        default=False,
        description="If true, use a UNIX domain socket for communication instead of TCP/IP.",
    )
    mem_in_gb: int = Field(
        default=2,
        description="Memory (in GB) to be allocated for the NWChem calculation.",
    )
    make_template_input: bool = Field(
        default=True,
        description="If false, the socket input for the right geometry is generated by the user.",
    )


class Cpmd(BaseModel):
    """Scalar CPMD message used when ``[RgpotPot] params_path`` is empty.

    ``cutOffRy`` is the cutoff key. The C++ reader also accepts ``cutoff_ry``
    and ``cpmd_cut_off_ry``, and ``cpmd_functional`` for ``functional``.
    The aliases are accepted on input and never written by ``model_dump``,
    so a written file carries one cutoff key. A ``params_path`` file owns
    these fields, and ``input_block`` is still appended to that file's
    blocks.
    """

    model_config = ConfigDict(use_attribute_docstrings=True)

    functional: str = Field(
        default="BLYP",
        description="XC functional. Overrides [RgpotPot] functional.",
    )
    cpmd_functional: str = Field(
        default="BLYP",
        exclude=True,
        description="Alias of functional, read when functional is absent.",
    )
    cutOffRy: float = Field(
        default=70.0,
        description="Plane-wave cutoff in Rydberg. Overrides [RgpotPot] cutoff_ry.",
    )
    cutoff_ry: float = Field(
        default=70.0,
        exclude=True,
        description="Alias of cutOffRy, read when cutOffRy is absent.",
    )
    cpmd_cut_off_ry: float = Field(
        default=70.0,
        exclude=True,
        description="Alias of cutOffRy, read when cutOffRy and cutoff_ry are absent.",
    )
    charge: int = Field(default=0, description="Total charge.")
    multiplicity: int = Field(default=1, description="Spin multiplicity (2S+1).")
    title: str = Field(default="", description="Comment header in the rendered deck.")
    memory_mb: int = Field(
        default=0,
        description="Engine memory limit in MB. 0 uses the engine default.",
    )
    input_block: str = Field(
        default="",
        description=(
            "CPMD &SECTION text appended to inputBlocks. Sections loaded"
            " from params_path stay."
        ),
    )


class RgpotPot(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    backend: str = Field(
        default="nwchemc",
        description=(
            "In-process rgpot backend. Choose nwchemc, cpmdc, eam, metatomic, "
            "orca, uma, or xtb. The orca backend requires params_path."
        ),
    )
    basis: str = Field(
        default="sto-3g", description="Basis set for the NWChem backend."
    )
    nwchem_basis: str = Field(
        default="sto-3g",
        exclude=True,
        description="Alias of basis, read when basis is absent.",
    )
    theory: str = Field(
        default="scf", description="Theory level for the NWChem backend."
    )
    nwchem_theory: str = Field(
        default="scf",
        exclude=True,
        description="Alias of theory, read when theory is absent.",
    )
    scf_type: str = Field(default="rhf", description="SCF type for the NWChem backend.")
    nwchem_scf_type: str = Field(
        default="rhf",
        exclude=True,
        description="Alias of scf_type, read when scf_type is absent.",
    )
    functional: str = Field(
        default="BLYP",
        description=(
            "XC functional for the CPMD backend. [cpmd] functional overrides"
            " this key when params_path is empty."
        ),
    )
    cpmd_functional: str = Field(
        default="BLYP",
        exclude=True,
        description="Alias of functional, read when functional is absent.",
    )
    cutoff_ry: float = Field(
        default=70.0,
        description=(
            "Plane-wave cutoff (Ry) for the CPMD backend. [cpmd] cutOffRy"
            " overrides this key when params_path is empty."
        ),
    )
    cutOffRy: float = Field(
        default=70.0,
        exclude=True,
        description="Alias of cutoff_ry that wins over it when both are set.",
    )
    cpmd_cut_off_ry: float = Field(
        default=70.0,
        exclude=True,
        description="Alias of cutoff_ry, read when cutOffRy and cutoff_ry are absent.",
    )
    charge: int = Field(default=0, description="Total charge.")
    nwchem_charge: int = Field(
        default=0,
        exclude=True,
        description="Alias of charge, read when charge is absent.",
    )
    multiplicity: int = Field(default=1, description="Spin multiplicity.")
    nwchem_multiplicity: int = Field(
        default=1,
        exclude=True,
        description="Alias of multiplicity, read when multiplicity is absent.",
    )
    engine_path: str = Field(
        default="",
        description=(
            "Path to the selected backend's shared library. For ORCA, use "
            "liborca_engine.so or set RGPOT_ORCA_ENGINE."
        ),
    )
    engine_library: str = Field(
        default="",
        description="Alias for engine_path; used when engine_path is empty.",
    )
    model_path: str = Field(
        default="", description="Metatomic model path when backend=metatomic."
    )
    task_name: str = Field(
        default="omol",
        description="UMA task head when backend=uma.",
    )
    table_path: str = Field(
        default="",
        description=(
            "Path to a DYNAMO EAM table (LAMMPS funcfl, setfl, or eam/fs "
            "layout) when backend=eam."
        ),
    )
    table_format: str = Field(
        default="setfl",
        description=(
            "Table layout when backend=eam: 'funcfl' (alias eam), 'setfl' "
            "(aliases eam/alloy, alloy), or 'fs' (aliases eam/fs, "
            "finnis-sinclair)."
        ),
    )
    neighbor_skin: float = Field(
        default=1.0,
        description=(
            "Verlet skin of the EAM pair list in Angstrom when backend=eam. "
            "It changes when the list is rebuilt, not the result."
        ),
    )
    device: str = Field(
        default="cpu", description="Metatomic device when backend=metatomic."
    )
    length_unit: str = Field(
        default="angstrom",
        description="Metatomic length unit when backend=metatomic.",
    )
    extensions_directory: str = Field(
        default="",
        description="Metatomic extensions directory when backend=metatomic.",
    )
    check_consistency: bool = Field(
        default=False,
        description="Metatomic consistency checks when backend=metatomic.",
    )
    uncertainty_threshold: float = Field(
        default=-1.0,
        description="Metatomic uncertainty threshold when backend=metatomic.",
    )
    torch_determinism_strict: bool = Field(
        default=False,
        description="Strict Torch determinism when backend=metatomic.",
    )
    paramset: Literal["GFNFF", "GFN0xTB", "GFN1xTB", "GFN2xTB"] = Field(
        default="GFN2xTB",
        description="XTB paramset when backend=xtb.",
    )
    xtb_paramset: Literal["GFNFF", "GFN0xTB", "GFN1xTB", "GFN2xTB"] = Field(
        default="GFN2xTB",
        exclude=True,
        description="Alias of paramset, read when paramset is absent.",
    )
    accuracy: float = Field(default=1.0, description="XTB accuracy when backend=xtb.")
    xtb_accuracy: float = Field(
        default=1.0,
        exclude=True,
        description="Alias of accuracy, read when accuracy is absent.",
    )
    electronic_temperature: float = Field(
        default=300.0,
        description="XTB electronic temperature (K) when backend=xtb.",
    )
    xtb_electronic_temperature: float = Field(
        default=300.0,
        exclude=True,
        description=(
            "Alias of electronic_temperature, read when that key is absent."
        ),
    )
    max_iterations: int = Field(
        default=250, description="XTB max iterations when backend=xtb."
    )
    xtb_max_iterations: int = Field(
        default=250,
        exclude=True,
        description="Alias of max_iterations, read when max_iterations is absent.",
    )
    uhf: int = Field(default=0, description="XTB unpaired electrons when backend=xtb.")
    xtb_uhf: int = Field(
        default=0,
        exclude=True,
        description="Alias of uhf, read when uhf is absent.",
    )
    xtb_charge: float = Field(
        default=0.0,
        description=("XTB total charge when backend=xtb. An omitted key uses charge."),
    )
    engine_root: str = Field(
        default="", description="Engine installation root (NWCHEM_ROOT / CPMD_ROOT)."
    )
    title: str = Field(default="", description="Job title passed to the engine.")
    memory_mb: int = Field(
        default=0, description="Engine memory limit in MB (0 uses the engine default)."
    )
    scratch_dir: str = Field(default="", description="Engine scratch directory.")
    input_block: str = Field(
        default="",
        description=(
            "Verbatim input block. For NWChem this is inputBlocks. For CPMD,"
            " [cpmd] input_block overrides this key and the text is appended"
            " to the message inputBlocks."
        ),
    )
    permanent_dir: str = Field(
        default="",
        description="CPMD FILEPATH directory for RESTART files (backend=cpmdc).",
    )
    params_path: str = Field(
        default="",
        description=(
            "Path to an unpacked Cap'n Proto flat message. The orca backend"
            " requires OrcaParams and passes the message to its engine. For"
            " cpmdc, an optional CPMDParams file owns the"
            " CPMD method, including inputSections and inputBlocks, and the"
            " scalar keys are not written over it. input_block is appended"
            " to inputBlocks. engine_path, engine_root, scratch_dir, and"
            " permanent_dir still place the run."
        ),
    )
    ranks_per_image: int = Field(
        default=0,
        description=(
            "Split the MPI world into groups of this many ranks, one CPMD"
            " session per group, and spread NEB images over the groups."
            " 0 keeps one session on every rank."
        ),
    )


class Metatomic(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    model_path: str = Field(default="", description="Path to the Metatomic model.")
    device: str = Field(
        default="auto",
        description="Device to use for Metatomic calculations (e.g., 'cpu', 'cuda', 'auto').",
    )
    length_unit: str = Field(
        default="Angstrom", description="Length unit used by the Metatomic model."
    )
    extensions_directory: str = Field(
        default="", description="Directory for Metatomic extensions."
    )
    check_consistency: bool = Field(
        default=False,
        description="Whether to check consistency of the Metatomic model.",
    )
    uncertainty_threshold: float = Field(
        default=-1,
        description="Threshold to report per-atom uncertainties, if positive. Also used to populate the variance.",
    )
    variant_base: str = Field(
        default="",
        description=(
            "Default variant suffix for energy, uncertainty, and "
            "non_conservative_force unless overridden."
        ),
    )
    variant_energy: str = Field(
        default="",
        description="Override variant for energy (use 'off' for the base key).",
    )
    variant_energy_uncertainty: str = Field(
        default="",
        description="Override variant for energy_uncertainty.",
    )
    energy_output: str = Field(
        default="",
        description="Literal model energy output key; empty uses variant resolution.",
    )
    energy_uncertainty_output: str = Field(
        default="",
        description="Literal energy uncertainty output key; empty uses variant resolution.",
    )
    force_output: str = Field(
        default="",
        description="Literal non-conservative force output key; empty uses pick_output.",
    )
    non_conservative: bool = Field(
        default=False,
        description="Read forces from non_conservative_force instead of energy gradients.",
    )
    random_rotation: bool = Field(
        default=False,
        description="Apply a random SO(3) rotation per evaluation and rotate forces back.",
    )
    n_symmetry_rotations: int = Field(
        default=0,
        description="If >0, average over this many random rotations (O(3) symmetrization).",
    )
    variant_force: str = Field(
        default="",
        description="Override variant for non_conservative_force (defaults to energy variant).",
    )
    deterministic: bool = Field(
        default=True,
        description=(
            "Disable JIT profiling and enable PyTorch deterministic algorithms "
            "(reproducible NEB / multi-image forces)."
        ),
    )
    deterministic_strict: bool = Field(
        default=False,
        description=(
            "Fail on nondeterministic CUDA ops; requires CUBLAS_WORKSPACE_CONFIG "
            "(e.g. :4096:8)."
        ),
    )


class ASE_NWCHEM(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    nwchem_path: str = Field(
        default="NONE", description="Path to the NWChem executable."
    )
    nproc: Union[int, Literal["auto"]] = Field(
        default="auto",
        description="Number of processors to use for NWChem. Can be 'auto' or an integer string.",
    )
    mpi_launcher: str = Field(
        default="mpirun",
        description="MPI launcher for NWChem (mpirun default, or srun on Slurm).",
    )
    multiplicity: str = Field(
        default="1", description="Spin multiplicity for the NWChem calculation."
    )
    scf_thresh: float = Field(
        default=1e-5, description="SCF convergence threshold for NWChem."
    )
    scf_maxiter: int = Field(
        default=200, description="Maximum number of SCF iterations for NWChem."
    )
    basis: str = Field(
        default="3-21G", description="NWChem basis set passed to the ASE calculator."
    )
    memory: str = Field(
        default="2 gb", description="NWChem memory string passed to the ASE calculator."
    )


class ASE_ORCA(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    orca_path: str = Field(default="NONE", description="Path to the ORCA executable.")
    nproc: Union[int, Literal["auto"]] = Field(
        default="auto",
        description="Number of processors to use for ORCA. Can be 'auto' or an integer string.",
    )
    simpleinput: str = Field(
        default="ENGRAD HF-3c",
        description="Simple input string for ORCA, specifying method and basis set.",
    )


class AMSConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    engine: Literal["", "REAXFF", "MOPAC"] = Field(
        default="", description="Engine for AMS calculation. One of REAXFF, MOPAC."
    )
    forcefield: str = Field(
        default="", description="Force field to use (e.g., 'OPt.ff')."
    )
    model: str = Field(default="", description="Model to use (e.g., 'PM7', 'PM3').")
    xc: str = Field(default="", description="Exchange-correlation functional.")
    basis: str = Field(
        default="",
        description="Basis set to use with the exchange-correlation functional.",
    )
    resources: str = Field(default="", description="Resources path for DFTB.")


class AMSIOConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    engine: Literal["", "REAXFF", "MOPAC"] = Field(
        default="", description="Engine for AMS calculation. One of REAXFF, MOPAC."
    )
    forcefield: str = Field(
        default="", description="Force field to use (e.g., 'OPt.ff')."
    )
    model: str = Field(default="", description="Model to use (e.g., 'PM7', 'PM3').")
    xc: str = Field(default="", description="Exchange-correlation functional.")


class AMSEnvConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    amshome: str = Field(
        default="",
        description="Path to AMS home directory (e.g., '/some/path/to/amshome/').",
    )
    scm_tmpdir: str = Field(
        default="", description="Temporary directory for SCM (e.g., '/tmp')."
    )
    scm_pythondir: str = Field(
        default="", description="Python directory for SCM (e.g., '/.scm/python')."
    )
    amsbin: str = Field(
        default="",
        description="Path to AMS binary directory (will be appended to amshome).",
    )
    scmlicense: str = Field(
        default="",
        description="Path to SCM license file (will be appended to amshome).",
    )
    amsresources: str = Field(
        default="",
        description="Path to AMS atomic data resources (will be appended to amshome).",
    )


class SaddleSearchConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    method: Literal["min_mode", "dynamics", "basin_hopping", "bgsd", "artn"] = Field(
        default="min_mode", description="Method to locate the saddle point."
    )
    """
     Options:
      - ``min_mode``: Use a min-mode following scheme to locate the saddle
        point.
      - ``dynamics``: Experimental method that uses molecular dynamics to find
        new states and then runs a climbing image NEB calculation to find the
        saddle and a dimer calculation to estimate the eigenmode at the saddle.
      - ``basin_hopping``: Use basin hopping as the saddle search backend
        within a process search workflow.
      - ``bgsd``: Use biased gradient squared descent within a process search
        workflow.
      - ``artn``: Use the Activation-Relaxation Technique nouveau. ARTn
        starts from ``pos.con``, ignores ``displacement.con``, and performs
        its own push, Lanczos eigenmode estimation, and perpendicular
        relaxation internally. ``direction.dat`` is optional and only biases
        the initial push when present.
    """
    min_mode_method: Literal[
        "dimer", "lanczos", "davidson", "gprdimer", "artn", "xtsci"
    ] = Field(default="dimer", description="Min-mode method to use.")
    """
    Options:
     - ``dimer``: Use the dimer min-mode method from :cite:t:`ss-henkelmanDimerMethodFinding1999`
     - ``lanczos``: Use the Lanczos min-mode method from :cite:t:`ss-malekDynamicsLennardJonesClusters2000`
     - ``davidson``: Davidson Ritz subspace with FD Hessian-vector products (alternative to dimer rotation).
     - ``gprdimer``: GP dimer. The Linux default is ``-Dwith_gprd=auto``, which links ``subprojects/gpr_optim`` when that subproject configures. A failed fetch leaves the dimer off.
     - ``artn``: Use ARTn as a drop-in for min-mode search. eOn's displacement
       seeds the initial mode; ARTn takes over from the displaced structure.
     - ``xtsci``: Rotate the lowest mode in a rgsaddle session. Needs
       ``-Dwith_rgsaddle=true``. The saddle search still climbs.
     """
    disp_at_random: int = Field(
        default=1,
        description="Legacy displacement control flag used by the client.",
    )
    max_energy: float = Field(
        default=20.0,
        description="Rise above the reactant, in eV. A min-mode translation that crosses it is shortened to the longest fraction still under the limit and the search continues. The centre is restored when no shorter step is legal. Repeated crossings end the search. The default of 20 is unchanged.",
    )
    max_step_size: float = Field(
        default=0.2,
        description="Maximum step size for saddle-search displacement updates.",
    )
    displace_radius: float = Field(
        default=4.0,
        description="Atoms within this distance of the epicenter will be displaced. The default is 4 angstroms, the same distance the client uses when the key is omitted.",
    )
    displace_magnitude: float = Field(
        default=0.1,
        description="The standard deviation of the Gaussian displacement in each degree of freedom for the selected atoms.",
    )
    displace_min_norm: float = Field(
        default=0.0,
        description="Minimum displacement norm enforced for the initial perturbation.",
    )
    displace_random_weight: float = Field(
        default=0.0,
        description="Relative probability to displace with a random epicenter.",
    )
    displace_not_FCC_HCP_weight: float = Field(
        default=0.0,
        description="Relative probability to displace with an epicenter that is not FCC or HCP coordinated.",
    )
    displace_not_TCP_BCC_weight: float = Field(
        default=0.0,
        description="Relative probability to displace with an epicenter that is not TCP or BCC coordinated.",
    )
    displace_not_TCP_weight: float = Field(
        default=0.0,
        description="Relative probability to displace with an epicenter that is not TCP coordinated.",
    )
    displace_water_weight: float = Field(
        default=0.0,
        description="Relative probability to displace with an epicenter selected by the water heuristic.",
    )
    displace_least_coordinated_weight: float = Field(
        default=0.0,
        description="Relative probability to displace with an epicenter that has a coordination number equal to the least-coordinated atom in the configuration.",
    )
    displace_under_coordinated_weight: float = Field(
        default=0.0,
        description="Relative probability to displace with an epicenter with a coordination equal to or less than displace_max_coordination.",
    )
    displace_listed_atom_weight: float = Field(
        default=0.0,
        description="Relative probability to displace with an epicenter listed in displace_atom_list.",
    )
    displace_atom_list: Union[str, list[int], int] = Field(
        default="0",
        description="CON file-order rows (the order atoms appear in the .con) used as "
        "displacement epicenters, comma-separated. After load, Structure/Matter "
        "sort unique atom_ids; the list is remapped through that sort. "
        'Lone -1 (int, [-1], or "-1") means every free atom. A mixed list '
        "does not treat -1 as the last atom or as a wrap. Example: 0, 1, 2 "
        "is the first three file rows. When displace_atom_kmc_state_script is "
        "set, the script prints Structure-row indices of the temp .con "
        "(atom_id order); those are not remapped as original file-order.",
    )
    displace_atom_kmc_state_script: str = Field(
        default="",
        description="Path to a Python script that determines which atoms to displace. "
        "The script receives a temp .con written by savecon(Structure) (atom_id / "
        "Structure order) and must print a comma-separated list of 0-based Structure-row "
        "indices of that file to stdout. Those indices are not remapped as original "
        "user .con file-order. "
        "It is executed once per new AKMC state; the result is cached in state.info. "
        "The path can be relative (resolved against the eOn root directory) or absolute. "
        "See the displacement scripts tutorial for worked examples.",
    )
    displace_listed_type_weight: float = Field(
        default=0.0,
        description="Relative probability to displace with an epicenter listed in displace_type_list.",
    )
    displace_type_list: Union[str, list[str]] = Field(
        default="0", description="The atom types should be separated by a comma."
    )
    molecule_list: str = Field(
        default="[]",
        description="Legacy molecule list used by molecular displacement logic.",
    )
    displace_all_listed: bool = Field(
        default=False,
        description="If true, displace all atoms in displace_atom_list (or displace_type_list) "
        "simultaneously. If false, one atom is chosen at random from the list per saddle search. "
        "In either case, atoms within displace_radius of any displaced atom are also included. "
        "Set displace_radius to 0 to restrict displacement strictly to listed atoms.",
    )
    """
    This can be disabled by setting `displace_radius` to 0. Otherwise:

    - If true, each displacement will include all of the degrees of freedom of all of the listed atoms in `displace_atom_list` or `displace_type_list`.
    - If false, one of the atoms in `displace_atom_list` or `displace_type_list` will be selected at random for each displacement.
    - In either case, all atoms up to `displace_radius` distance away from any displaced atom will be included in the displacement.
    """
    displace_max_coordination: int = Field(
        default=11,
        description="When using under_coordinated as the displacement type, choose only atoms with a coordination equal to or less than this.",
    )
    displace_1d: bool = Field(
        default=False,
        description="Restrict the initial displacement to a single dimension.",
    )
    converged_force: float = Field(
        default=0.01,
        description="When the maximum force (in eV/A) on any one atom is smaller than this value, the structure is considered converged onto a saddle point.",
    )
    max_iterations: int = Field(
        default=1000, description="The maximum number of translation steps to be taken."
    )
    nonlocal_count_abort: int = Field(
        default=0,
        description="If this is not zero, the saddle search will abort when this many atoms have moved more than nonlocal_distance_abort from the initial displacement.",
    )
    nonlocal_distance_abort: float = Field(
        default=0.0,
        description="If nonlocal_count_abort is not zero, the saddle search will abort when nonlocal_count_abort atoms have moved more than this distance.",
    )
    client_displace_type: Literal[
        "load",
        "random",
        "last_atom",
        "least_coordinated",
        "not_fcc_hcp_coordinated",
        "listed_atoms",
    ] = Field(
        default="random",
        description="Epicenter selection method used by the C++ client. "
        "'random': uniform random atom. "
        "'last_atom': the last atom in the configuration. "
        "'least_coordinated': the atom with the fewest neighbours. "
        "'not_fcc_hcp_coordinated': an atom whose local structure is neither FCC nor HCP. "
        "'listed_atoms': pick a free atom from displace_atom_list and apply "
        "a client-side radius/magnitude displacement (no server displacement file). "
        "'load': read a displacement vector from a file written by the server.",
    )
    stdev_translation: float = Field(
        default=0.2,
        description="Standard deviation for translational displacement components.",
    )
    stdev_rotation: float = Field(
        default=1.0,
        description="Standard deviation for rotational displacement components.",
    )
    void_bias_fraction: float = Field(
        default=0.0,
        description="Bias fraction applied to the void-based displacement heuristic.",
    )
    random_mode: bool = Field(
        default=True,
        description="Enable randomized initial-mode generation.",
    )
    zero_mode_abort_curvature: float = Field(
        default=0.0,
        description="The saddle search will abort when the magnitude of the minmode curvature is less than this value.",
    )
    irc_after: bool = Field(
        default=False,
        description="Follow the intrinsic reaction coordinate (IRC) from a converged saddle.",
    )
    """
    The saddle search job follows both branches of the IRC from the
    converged saddle along its lowest mode. The rgsaddle IRC session takes
    Gonzalez-Schlegel steps in mass-weighted coordinates of the free atoms.
    The ``[Optimizer]`` relaxes both ends. The job writes ``irc.con``,
    ``irc.dat``, ``irc_min1.con`` and ``irc_min2.con``. ``irc_min1`` is on
    the side against the mode and ``irc_min2`` along it, as in process search.
    ``results.dat`` gains the IRC force calls and the two end energies. It
    also records whether either end is the reactant. Needs
    ``-Dwith_rgsaddle=true`` against rgsaddle C application binary
    interface (ABI) minor 14 or newer; other builds refuse the key.
    Off, the job writes exactly what it wrote before.
    """
    irc_step_size: float = Field(
        default=0.1,
        description="Mass-weighted arc length of one IRC step, in amu^(1/2) Angstroms.",
    )
    """
    amu is the atomic mass unit.
    The first step leaves the saddle along the mode by this length. Heavy
    atoms move less per step: 0.1 moves a lone Pt atom about 0.007 Angstroms.
    """
    irc_converged_force: float = Field(
        default=0.05,
        description="Largest per-atom force (eV/Angstrom) at which an IRC branch may stop at a minimum.",
    )
    """
    0.05 is the path stop of Sella's IRC. It is separate from the
    ``[Optimizer]`` tolerance that relaxes the ends. A branch ends at a
    minimum when rgsaddle reports one, which it does only after the first
    step and at a largest atomic force at or below this threshold. Near a
    well converged saddle the forces are already small. The rgsaddle that
    continuous integration pins can stop a branch beside the saddle, as
    the IRC how-to shows on the Morse Pt saddle.
    """
    irc_max_steps: int = Field(
        default=1000,
        description="Most IRC steps per branch; the optimizer relaxes the last point either way.",
    )
    confine_positive: bool = Field(
        default=False,
        description="Activates a confinement scheme when the search is within a positive region of the PES.",
    )
    bowl_breakout: bool = Field(
        default=False,
        description="When activated, the search within positive regions of PES is confined to a subset of atoms.",
    )
    """
    Determines :any:`bowl_active_atoms` that are subject to the largest forces.
    To activate, :any:`confine_positive` must also be true. Method of
    :cite:t:`ss-pedersenBowlBreakoutEscaping2014`.
    """
    bowl_active_atoms: int = Field(
        default=20,
        description="Size of the applied confinement in the bowl breakout scheme.",
    )
    dynamics_temperature: float = Field(
        default=300.0,
        description="The temperature, in Kelvin, for the molecular dynamics run.",
    )
    """
    A good initial choice might be near the melting temperature of the material.
    """
    dynamics_state_check_interval: float = Field(
        default=100.0,
        description="The time interval, in femtoseconds, to minimize the geometry and check if the system has left the initial state.",
    )
    dynamics_record_interval: float = Field(
        default=10.0,
        description="The time interval, in femtoseconds, between snapshots of the molecular dynamics trajectory.",
    )
    """
    Snapshots of MD trajectories are used to locate when the system first left
    the initial state. A binary search is used to locate the first snapshot that
    minimizes to a new geometry.
    """
    dynamics_linear_interpolation: bool = Field(
        default=False,
    )
    """
     - If true, then the band connecting the initial and final states will be
       initialized using a linear interpolation.
     - If false, then the band is interpolated through the first snapshot that
       minimizes to the final state.
    """
    dynamics_max_init_curvature: float = Field(
        default=0.0,
        description="The maximum initial curvature for the dynamics method in eV/Å^2.",
    )
    zero_mode_abort_curvature: float = Field(
        default=0.0,
        description="The saddle search will abort when the magnitude of the minmode curvature is less than this value.",
    )
    nonnegative_displacement_abort: bool = Field(
        default=False,
        description="Abort the search if a non-negative displacement is detected.",
    )
    max_single_displace: float = Field(
        default=10.0, description="The maximum single displacement value."
    )
    remove_rotation: bool = Field(
        default=False, description="Remove rotational components from the displacement."
    )
    perp_force_ratio: float = Field(
        default=0.0, description="The ratio of perpendicular force, undocumented."
    )
    confine_positive_min_move: float = Field(
        default=0.5,
        description="The minimum force component for confining the positive region of the PES. The client reads this key.",
    )
    confine_positive_scale_ratio: float = Field(
        default=0.9,
        description="The scaling ratio for confining the positive region of the PES, undocumented.",
    )
    confine_positive_boost: float = Field(
        default=10.0,
        description="The boost factor for confining the positive region of the PES, undocumented.",
    )
    confine_positive_min_active: int = Field(
        default=30,
        description="The minimum number of active atoms for confining the positive region of the PES, undocumented.",
    )
    prfo_refine: bool = Field(
        default=False,
        description="Refine a converged saddle with partitioned rational function optimization (P-RFO).",
    )
    """
    Off by default.
    It continues the dimer and climbing image searches of eOn
    (:cite:t:`ss-goswamiEOnV3602026`,
    :cite:t:`ss-goswamiEfficientImplementationGaussian2025`,
    :cite:t:`ss-goswamiEnhancedClimbingImage2026`).
    After a min-mode search ends with status good and a negative
    curvature, the saddle geometry, the lowest mode and its curvature go
    to the rgsaddle Sella order-1 session.
    That session runs partitioned rational function optimization (P-RFO)
    in a trust region (:cite:t:`ss-banerjeeSearchStationaryPoints1985`,
    :cite:t:`ss-bakerAlgorithmLocationTransition1986`,
    :cite:t:`ss-hermesSellaOpenSourceAutomationFriendly2022`) until the
    max-atom force is below :any:`prfo_refine_force`.
    The min mode is then estimated once more at the refined point.
    A nudged elastic band (NEB) job with a climbing image reads the same
    keys.
    It refines a copy of the climbing image along its tangent and writes
    ``sp_refined.con``.
    Needs eOn built with ``-Dwith_rgsaddle=true``.
    A client that cannot refine refuses the job before its first force
    call.
    """
    prfo_refine_force: float = Field(
        default=0.0001,
        description="Max-atom force, in eV/Å, at which the partitioned rational function optimization (P-RFO) refinement stops.",
    )
    prfo_refine_max_iterations: int = Field(
        default=500,
        description="Most partitioned rational function optimization (P-RFO) steps in one refinement.",
    )


class KDBConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    use_kdb: bool = False
    kdb_only: bool = Field(
        default=False,
        description="Only use KDB in an AKMC simulation, no random searches.",
    )
    remove_duplicates: bool = Field(
        default=False,
        description="KDB will not make duplicate suggestions. This can slow KDB querying, so it may be best to use this only for slow potentials (DFT, etc.).",
    )
    kdb_name: str = Field(
        default="kdb.db",
        description=(
            "Unused name kept so old ini files still parse. "
            "The catalog directory is Paths.kdb."
        ),
    )
    kdb_nf: float = Field(
        default=0.2,
        description=(
            "Neighbor fudge, a fraction. The match tolerance is "
            "kdb_dc * (1 + kdb_nf) angstroms."
        ),
    )
    kdb_dc: float = Field(
        default=0.3,
        description=(
            "Distance cutoff in angstroms. A stored reactant whose atoms "
            "sit farther than kdb_dc * (1 + kdb_nf) from the current state "
            "is not a match."
        ),
    )
    kdb_mac: float = Field(
        default=0.7,
        description=(
            "Minimum absolute cosine between the stored mode and the "
            "reactant-to-saddle displacement. At or above this value the "
            "refine uses the stored mode. Below it, the refine uses the "
            "reactant-to-saddle vector."
        ),
    )


class RecyclingConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    use_recycling: bool = Field(default=True, description="Turn recycling on and off.")
    move_distance: float = Field(
        default=0.2,
        description="The distance an atom must move to be considered in the 'hole'.",
    )
    displace_moved_only: bool = Field(
        default=False,
        description="When performing saddle search displacements, only use atoms in the vicinity of the hole as displacement epicenters.",
    )
    save_suggestions: bool = Field(
        default=False,
        description="If True, the suggestions made by saddle recycling are saved to the 'saddle_suggestions' directory of the state directory for which the saddles are being suggested.",
    )
    active_region: float = Field(
        default=1.0,
        description="Defines a region around the atoms that moved in the previous KMC step to target new saddle searches in the current state.",
    )
    """
    For dynamics-based saddle searches, atoms in the active region will have
    mass weighting applied; for min-mode following saddle searches, only these
    atoms will be selected for displacements. Represents a multiple of
    :any:`eon.schema.StructureComparisonConfig.neighbor_cutoff`.
    """
    mass_weight_factor: float = Field(
        default=1000.0,
        description="Atoms that are not within the active region have their atomic masses multiplied by this factor.",
    )
    use_sb_recycling: bool = Field(
        default=False, description="Turn superbasin recycling on and off."
    )


class AmselConfig(BaseModel):
    """``[amsel]`` keys. Field names and defaults match ``eon/config.yaml``."""

    model_config = ConfigDict(use_attribute_docstrings=True)

    discover_decide: bool = Field(
        default=False,
        description="Call amsel discover_decide on the current state's process table at each KMC step, without waiting for the repeat-count confidence.",
    )
    """
    Independent of :any:`eon.schema.CoarseGrainingConfig.use_mcamc`.
    The repeat-count confidence scheme does not hold this step. A barrier
    strictly below ``e_min_init`` is an in-basin edge. A barrier at or
    above ``e_min_init`` is an exit. A table with no faster edge still
    leaves: the transient set is the entry state. The exit time and the
    exit channel come from the mean-rate method (MRM) or from
    first-passage-time analysis (FPTA). Those kernels are the ``amsel``
    package. When that package is absent the log line is
    ``amsel discover_decide status=unavailable`` and no step is taken
    until the confidence threshold is met. A product column of -1 is still
    an exit: the absorbing label is a 32-bit id, and the hop creates the
    product state from the process id.
    """
    e_min_init: float = Field(
        default=0.5,
        description="Initial transition-state cutoff in eV. A barrier strictly below this cutoff stays inside the basin.",
    )
    e_min_step: float = Field(
        default=0.05,
        description="Step, in eV, by which discover_decide lowers the cutoff when it retightens the basin.",
    )
    e_min_floor: float = Field(
        default=0.05,
        description="Lowest transition-state cutoff, in eV, that discover_decide will use.",
    )
    cv_threshold: float = Field(
        default=10.0,
        description="Largest coefficient of variation for which a basin is accepted.",
    )
    on_error: Literal["fallback_single", "unavailable_mcamc", "raise"] = Field(
        default="fallback_single",
        description="Result of a failed amsel call.",
    )
    """
    ``fallback_single`` returns status ``fallback_single`` with
    ``available`` true, and the step is ordinary KMC.
    ``unavailable_mcamc`` returns status ``unavailable`` with
    ``available`` false. ``raise`` re-raises the exception.
    ``unavailable`` with ``available`` true is not a status this model
    names.
    """
    state_confidence: Literal[
        "heuristic", "good-turing", "reverse-capped", "two-sided", "coverage"
    ] = Field(
        default="heuristic",
        description="Score that ``[AKMC] confidence_scheme = amsel`` uses.",
    )
    """
    ``heuristic`` rises with the number of processes. ``good-turing`` is one
    minus singletons over hits, the coverage of the search distribution.
    ``reverse-capped`` bounds the heuristic by the exit rate this state's own
    searches found over that rate plus the rate known only from the far side.
    ``two-sided`` is the share of saddles known from the far side that the
    searches recover, pooled over all states, with the same bound.

    ``coverage`` is for ``displacement = direction_cover`` and is the score
    the search loop is built for. It is one minus the posterior probability
    that a missed exit carries more than ``relevant_rate_share`` of the
    state's escape rate, computed by ``amsel.search_confidence`` from the
    state's search records: how much of the direction cover of each active
    atom the searches have tried, what they found there, and at what rates.
    The state is as confident as its least covered atom. Under this score
    ``[AKMC] confidence`` is a probability: 0.95 keeps searching a state
    until a relevant missed exit has posterior probability at most 0.05. A
    state with no search scores close to 0, so no state is special. A state
    with no free active atom has no cover and is scored with eOn's ``new``
    scheme on the searches it gets.

    A find is a saddle search launched from the state that came back on the
    process. The reverse of the process a state was entered by is known from
    the far side and is not a find, and a state without a find has confidence
    0 for every score.
    """
    reverse_barrier_tolerance: float = Field(
        default=0.02,
        description="Energy, in eV, within which a process matches a saddle known from the far side.",
    )
    relevant_rate_share: float = Field(
        default=0.01,
        gt=0.0,
        lt=1.0,
        description="Share of a state's known escape rate that a missed exit must exceed to matter to ``state_confidence = coverage``.",
    )
    """
    The default is the one ``amsel`` uses. A smaller share asks for more
    searches before a state is confident.
    """
    category_alpha: float = Field(
        default=0.5,
        gt=0.0,
        description="Dirichlet concentration of the prior on unseen exits for ``state_confidence = coverage``.",
    )
    """
    1/2 is Jeffreys' prior and the default of ``amsel``. 1 is the uniform
    prior, its sensitivity check.
    """
    discover_wait_for_confidence: bool = Field(
        default=False,
        description="Hold the ``discover_decide`` exit until the state meets ``[AKMC] confidence``.",
    )
    """
    Off, an exit is taken as soon as one process leaves the basin, whatever
    else the searches would have found.
    """
    displacement: Literal["eon", "direction_cover"] = Field(
        default="eon",
        description="Source of the saddle-search starts of an AKMC state.",
    )
    """
    ``eon`` uses the ``[Saddle Search]`` displacement weights.
    ``direction_cover`` takes each start from ``amsel.next_search_start``,
    which rebuilds the direction cover of the state from its search records
    and returns the best free arm. The push is the seed of the arm over all
    atoms, scaled to ``displace_magnitude``.

    The client uses a start it is sent only when ``[Saddle Search]
    client_displace_type`` is ``load``. Every job with an amsel start is sent
    with that value, and a configuration that sets any other value next to
    ``direction_cover`` is rejected when it is read.

    A state with no free active atom takes the ``[Saddle Search]``
    displacement instead. The crystal a vacancy and an interstitial leave
    when they recombine is one. The reason is then a record of kind
    ``fallback`` in the state's search records, and those searches have type
    ``random``.

    So does a state whose cover has no arm left, since repeating arms would
    count the same finds again.

    Every start and what its search ended on are records of a readcon-db
    corpus in the state directory, ``states/N/searches.db``, with the fields
    of the record under ``eon_search`` in the metadata of its frame. A record
    holds the atoms a push moves and the push itself, or the active atoms of
    the structure a search ended on, and names the process a search landed
    on; it does not copy a structure eOn keeps. The next start is planned
    from that corpus alone, read in work-unit order. A start is recorded
    when its search is created, not when its result is registered, so a
    search that fails or is lost has used its start and the start is not
    tried again. The corpus needs the ``readcon_db`` module:
    ``direction_cover`` is rejected when the configuration is read if the
    module does not load, and with ``[AKMC] server_side_process_search``,
    which keeps no records. It is an LMDB directory under ``[Paths] states``
    and belongs on a local filesystem.
    """
    active_atoms: Literal["decaf_clustering", "median_outlier"] = Field(
        default="decaf_clustering",
        description="Rule of ``amsel.select_active_atoms`` for ``direction_cover``.",
    )
    direction_seed: int = Field(
        default=0,
        ge=0,
        description="Seed of the direction plan, not negative. The state number is added to it.",
    )


class CoarseGrainingConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    use_mcamc: bool = Field(
        default=False,
        description="This option determines whether the Monte Carlo with Absorbing Markov Chains (MCAMC) coarse graining method will be used.",
    )
    """
    Mutually exclusive with :any:`eon.schema.CoarseGrainingConfig.use_askmc`.
    """
    state_file: str = Field(
        default="superbasin",
        description="File name for the state-specific data stored within each of the state directories.",
    )
    superbasin_scheme: Literal["energy_level", "transition_counting", "rate"] = Field(
        default="transition_counting",
        description="MCAMC provides a method for calculating transition rates across superbasins. An additional method is needed in order to decide when to combine states into a superbasin.",
    )
    """
    Options:
     - ``transition_counting``: Counts the number of times that the simulation has transitioned between a given pair of states. After a critical number of transitions have occurred, the pair of states are merged to form a superbasin.
     - ``energy_level``: States are merged based on energy levels filling up existing basins.
     - ``rate``: States are merged based only on rate criteria.
    """
    max_size: int = Field(
        default=0,
        description="The maximal number of states that will be merged together. If 0, there is no limit.",
    )
    number_of_transitions: int = Field(
        default=5,
        description="This is the number of transitions that must occur between two states before they are merged into a superbasin.",
    )
    """
    Only used if :any:`eon.schema.CoarseGrainingConfig.superbasin_scheme` is
    ``transition_counting``.
    """
    energy_increment: float = Field(
        default=0.01,
        description="The first time each state is visited, it is assigned an energy level first equal to the energy of the minimum. Every time the state is visited again by the Monte Carlo simulation, the energy level is increased by this amount.",
    )
    """
    Only used if :any:`eon.schema.CoarseGrainingConfig.superbasin_scheme` is
    ``energy_level``.
    """
    rate_threshold: float = Field(
        default=1e9,
        description="Any state with a rate (in 1/time) greater than this is merged into a single basin.",
    )
    """
    Only used if :any:`eon.schema.CoarseGrainingConfig.superbasin_scheme` is
    ``rate``.
    """
    superbasin_confidence: bool = Field(
        default=True,
        description="Superbasin KMC confidence.",
    )
    """
    Superbasin KMC steps only consider exit processes from the superbasin. As
    fast processes get absorbed more and more into the superbasin, the relevant
    exit processes have higher and higher barriers. The confidence to have found
    all relevant processes leading away from a state is heavily influenced by
    the fast processes, that no longer exit the superbasin. To make sure that
    the confidence is adequately high for the barrier energies leaving the
    superbasin, additional searches need to be performed. This setting (which
    defaults to true) enables these additional searches. The searches are marked
    in states/<state_number>/search_results.txt by appending the number of the
    superbasin in which the search was performed in brackets. In general, this
    option should not be disabled! It exists only for debug purposes and cases
    where the user is sure that the additional searches are not needed.
    """
    use_askmc: bool = Field(
        default=False,
        description="This option determines whether the AS-KMC coarse graining method will be used.",
    )
    """
    Mutually exclusive with :any:`eon.schema.CoarseGrainingConfig.use_mcamc`.
    """
    askmc_confidence: float = Field(
        default=0.9,
        description="The confidence for AS-KMC. This value determines the accuracy of the direction of the dynamics trajectory.",
    )
    askmc_barrier_raise_param: float = Field(
        default=1.5,
        description="This parameter sets how much the barriers are raised during AS-KMC.",
    )
    askmc_high_barrier_def: float = Field(
        default=2.0,
        description="This parameter sets how high a barrier must be to be considered 'high' in AS-KMC.",
    )
    askmc_barrier_test_on: bool = Field(
        default=True,
        description="This test verifies that no low-barrier process in a superbasin has been missed, considering even processes which have not been visited.",
    )
    """
    Because the implemented Superbasin Criterion actually only considers
    processes which have been passed over at least once, there is some chance
    that a low-barrier process in a superbasin might have not been visited at
    all while all other low-barrier processes have been visited at least
    :math:`N_f` times. This is unlikely, but this test verifies that such has
    not happened, considering even processes which have not been visited when
    determining if the Superbasin Criterion has first, because the implemented
    Superbasin Criterion actually only considers processes which have been
    passed over at least once, there is some chance that a low-barrier process
    in a superbasin might have not been visited at all while all other
    low-barrier processes have been visited at least :math:`N_f` times. This is
    unlikely, but this test verifies that such has not happened, considering
    even processes which have not been visited when determining if the
    Superbasin Criterion has passed. This check should not add significant
    overhead.
    """
    askmc_connections_test_on: Optional[bool] = Field(
        default=False,
        description="Ensures that there are no processes which connect states in the defined superbasin which have not been visited yet and which have a low-barrier.",
    )
    """
    This parameter determines whether to ensure that there are no processes
    which connect states in the defined superbasin which have not been visited
    yet and which have a low-barrier. This check is somewhat more
    computationally expensive than the previous because structure comparisons
    have to be made when finding product states of unvisited processes.
    """


class OptimizerConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    opt_method: Literal["box", "cg", "qm", "lbfgs", "fire", "sd", "xtsci"] = Field(
        default="cg",
        description="The optimization method to use.",
    )
    """
    Options:
      - ``box``: Optimizes the atom positions and box using quickmin
      - ``cg``: Conjugate gradient
      - ``qm``: Quickmin
      - ``lbfgs``: Limited Memory Broyden-Fletcher-Goldfarb-Shanno QuasiNewton optimizer
      - ``fire``: Fast inertial relaxation engine
      - ``sd``: Steepest descent
      - ``xtsci``: rgmin engine (formerly xtsci-optimize). Pick the solver with ``[Xtsci] method``. Needs a build that links rgmin (``-Dwith_rgmin``).
    """
    opt_backend: Literal["eon", "rgmin"] = Field(
        default="eon",
        description="Who runs the lbfgs, fire, cg, sd and qm optimizers.",
    )
    """
    Options:
      - ``eon``: eOn's own optimizers (default)
      - ``rgmin``: rgmin sessions: lbfgs is rgmin L-BFGS, fire is FIRE, cg is
        Polak-Ribiere CG, sd is steepest descent, qm is quick-min. Needs a
        build that links rgmin (``-Dwith_rgmin``). Applies to every
        objective whose gradient is the derivative of its energy
        (relaxations, the per-image IDPP path, BGSD); the nudged elastic
        band, the collective IDPP band and min-mode translation steps stay
        on eOn's optimizers. ``[LBFGS] lbfgs_memory`` and the ``[Xtsci]``
        session keys still apply.
    """
    convergence_metric: Literal["norm", "rms", "max_atom", "max_component"] = Field(
        default="norm",
        description="The metric to use to determine when an optimization is complete.",
    )
    """
    Options:
      - ``norm``: Euclidean ``||F||_2`` of the free-atom force vector (default)
      - ``rms``: ``||F||_2 / sqrt(3 N_free)``, OPTIM MYLBFGS RMS. Opt-in.
      - ``max_atom``: The maximum force on any non-frozen atom
      - ``max_component``: The maximum force on any non-frozen degree of freedom
    """
    converged_force: float = Field(
        default=0.01,
        description="When the convergence_metric is smaller than this value (eV/A), the structure is considered minimized.",
    )
    max_move: float = Field(
        default=0.2,
        description="Maximum distance that an atom may be moved in a single optimization step (Angstroms).",
    )
    time_step: float = Field(
        default=1.0,
        description="The dynamical timestep for the quickmin algorithm (fs).",
    )
    max_iterations: int = Field(
        default=1000,
        description="The maximum number of optimization iterations that will be performed.",
    )


class QuickMinConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    time_step: float = Field(
        default=1.0, description="Time step for QuickMin, in femtoseconds."
    )
    qm_steepest_descent: bool = Field(
        default=False,
        description="If true, use the steepest descent method for QuickMin.",
    )


class FIREConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    time_step: float = Field(
        default=1.0, description="Time step for FIRE, in femtoseconds."
    )
    time_step_max: float = Field(
        default=1.0, description="Maximum time step for FIRE, in femtoseconds."
    )


class LBFGSConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    lbfgs_memory: int = Field(
        default=20,
        description="Number of previous gradients and positions to store for the LBFGS method.",
    )
    lbfgs_inverse_curvature: float = Field(
        default=0.01, description="Initial inverse curvature value for LBFGS."
    )
    lbfgs_max_inverse_curvature: float = Field(
        default=0.0, description="Maximum inverse curvature value for LBFGS."
    )
    lbfgs_auto_scale: bool = Field(
        default=True, description="If true, auto-scale the inverse curvature in LBFGS."
    )
    lbfgs_angle_reset: bool = Field(
        default=True, description="If true, reset the LBFGS angle."
    )
    lbfgs_distance_reset: bool = Field(
        default=True, description="If true, reset the LBFGS distance."
    )
    lbfgs_curvature: Literal["reset", "skip", "damped", "cautious"] = Field(
        default="reset",
        description="How to treat a pair with insufficient curvature.",
    )
    """
    Options:
      - ``reset``: wipe L-BFGS memory (ASE-style default)
      - ``skip``: skip that pair when ``s·y < 0.2 sᵀ B0 s``
      - ``damped``: Powell 1978 damping, ŷ = θy+(1-θ)B0 s
      - ``cautious``: Li-Fukushima 2001, keep the pair only if
        ``s·y >= ε ||s||² ||g||^α``
    """
    lbfgs_project_rigid: bool = Field(
        default=False,
        description="Take the shifts and turns of all atoms out of the L-BFGS force and step. Only those go that leave the energy unchanged: none that moves a frozen atom, and no turns in a crystal.",
    )
    lbfgs_secant: Literal["standard", "zhangxu"] = Field(
        default="standard",
        description="Secant pair: standard y = g_{k+1}-g_k, or Zhang-Xu modified secant using the two energies.",
    )
    lbfgs_precon: Literal[
        "none",
        "exp",
        "c1",
        "lindh",
        "lindh_full",
        "pair",
        "pair_abs",
        "pair_full",
        "fischer",
        "schlegel",
        "swart",
    ] = Field(
        default="none",
        description="Two-loop H0 metric. none is H0 I. exp/c1 is Packwood-Kermode (JCP 2016). lindh is the Lindh 1995 stretch model. pair is the Mones 2018 positive-definite pair Hessian of LJ or Morse. pair_full is the signed pair Hessian for Newton/RFO.",
    )
    lbfgs_step: Literal["lbfgs", "newton", "rfo"] = Field(
        default="lbfgs",
        description="lbfgs is the two-loop direction. newton divides the gradient along each mode of the pair Hessian by the size of its curvature. rfo is Banerjee/Baker rational function optimization.",
    )
    lbfgs_h0: Literal["sy_yy", "ss_sy", "adaptive"] = Field(
        default="sy_yy",
        description="Initial inverse-Hessian scale: Nocedal-Wright 7.20, Barzilai-Borwein-2, or the smaller of the two.",
    )
    lbfgs_accept: Literal["none", "energy", "nonmonotone"] = Field(
        default="none",
        description="none takes the two-loop step (ASE / historical eOn). energy refuses a rise. nonmonotone is a Grippo window of the last five values.",
    )
    lbfgs_extra_updates: int = Field(
        default=0,
        description="Al-Baali extra-updates: reuse the newest pair this many extra times in the two-loop recursion.",
    )
    lbfgs_cautious_eps: float = Field(
        default=1.0e-6,
        description="Li-Fukushima ε in s·y >= ε ||s||² ||g||^α.",
    )
    lbfgs_cautious_alpha: float = Field(
        default=0.01,
        description="Li-Fukushima α in s·y >= ε ||s||² ||g||^α.",
    )
    lbfgs_precon_A: float = Field(
        default=3.0,
        description="Packwood Exp stiffness A in μ exp(-A (r/r_nn - 1)).",
    )
    lbfgs_precon_mu: float = Field(
        default=1.0,
        description="Packwood pair-preconditioner scale μ.",
    )
    lbfgs_precon_rcut: float = Field(
        default=0.0,
        description="Pair-preconditioner cutoff. 0 means 2.5 r_nn, and 2 r_nn for rgmin_exp.",
    )


class XtsciConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    method: Literal[
        "lbfgs",
        "bfgs",
        "sr1",
        "sr2",
        "newton",
        "rfo",
        "steepest",
        "adam",
        "pso",
        "polak_ribiere",
        "fletcher_reeves",
        "hestenes_stiefel",
        "dai_yuan",
        "conjugate_descent",
        "hager_zhang",
        "liu_storey",
        "fr_pr",
        "fire",
        "bb",
        "dogleg",
        "fire2",
        "quickmin",
    ] = Field(
        default="lbfgs",
        description="Solver inside the rgmin engine (opt_method = xtsci).",
    )
    """
    ``opt_method = xtsci`` selects the engine. This field selects the
    method the engine runs. Tokens match ``rgmin_method_t``.

    Quasi-Newton:
      - ``lbfgs``: two-loop L-BFGS (Nocedal-Wright 7.4)
      - ``bfgs``: dense inverse-BFGS
      - ``sr1``: inverse SR1
      - ``sr2``: SR2 Hessian update

    Hessian (pair Hessian from eOn, ``rgmin_minimize_hess``):
      - ``newton``: Levenberg-shifted Newton
      - ``rfo``: Banerjee / Baker rational function optimization

    First-order:
      - ``steepest``: ``d = -g``
      - ``adam``: Kingma-Ba Adam with a line search
      - ``pso``: particle swarm
      - ``fire``: Bitzek FIRE (one fused force per geometry)
      - ``fire2``: FIRE 2.0 as algorithm 2 of Guenole et al. 2020
        (semi-implicit Euler) with the parameters of its Table 1:
        ``alpha_start = 0.25``, ``N_delay = 20``, ``dt_max = 10 dt0``,
        ``dt_min = 0.02 dt0`` and half a step back on an uphill step.
        ``dt0`` is ``[Optimizer] time_step``. Needs rgmin ABI minor 27
        (``rgmin_solver_set_fire_variant``)
      - ``bb``: Barzilai-Borwein spectral step
      - ``quickmin``: quick-min, the velocity projected on the force
        (rgmin ABI minor 29)

    Trust-region Hessian (pair Hessian from eOn):
      - ``dogleg``: Powell dogleg on the host pair matrix

    Nonlinear CG (conjugacy is the method token):
      - ``polak_ribiere``, ``fletcher_reeves``, ``hestenes_stiefel``,
        ``dai_yuan``, ``conjugate_descent``, ``hager_zhang``,
        ``liu_storey``, ``fr_pr``
    """

    qn_step: Literal["lbfgs", "newton", "rfo"] = Field(
        default="lbfgs",
        description="How an L-BFGS session uses a host Hessian (rgmin_qn_step_t).",
    )
    r"""
    Only used when ``method = lbfgs``. ``lbfgs`` is two-loop with
    optional ``precon`` as \(H_0 = P^{-1}\). ``newton`` / ``rfo`` take
    that same host matrix as the step (eOn rematch).
    """

    precon: Literal[
        "none",
        "pair",
        "pair_abs",
        "pair_full",
        "exp",
        "c1",
        "lindh",
        "lindh_full",
        "fischer",
        "schlegel",
        "swart",
        "rgmin_exp",
    ] = Field(
        default="none",
        description="Host pair / model Hessian kind, built in eOn. rgmin_exp is the sparse Packwood Exp metric built in rgmin.",
    )
    """
    ``pair`` is the Mones PSD clip. ``pair_full`` keeps signed
    curvature. ``lindh_full`` / ``fischer`` / ``schlegel`` / ``swart``
    are Cartesian model Hessians (B^T k B). The matrix is assembled
    in eOn and passed through ``rgmin_solver_step_hess``.
    ``rgmin_exp`` sends rgmin the minimum-image pairs within
    ``2 r_nn`` (or ``lbfgs_precon_rcut``). rgmin assembles the sparse
    Exp matrix, estimates ``mu`` with one force call, and solves it
    by conjugate gradients.
    """

    accept: Literal["none", "energy", "nonmonotone"] = Field(
        default="none",
        description="How the session takes a proposed step (rgmin_accept_t).",
    )
    """
    ``none`` takes the maxmove-clipped step (one oracle). ``energy``
    refuses a rise. ``nonmonotone`` is the Grippo window of five.
    """

    highs: bool = Field(
        default=False,
        description="HiGHS feasible-set step (rgmin_solver_set_highs).",
    )
    """
    When true, xtsci asks HiGHS for the step: Newton QP on the host
    pair Hessian if one is passed, otherwise two-loop plus boxes.
    Needs ``--features highs`` on the rgmin build.
    """

    manifold: Literal[
        "euclidean",
        "rigid_quotient",
        "mw_rigid",
        "sphere",
        "so3",
        "stiefel",
        "se3",
    ] = Field(
        default="euclidean",
        description="Embedded manifold (rgmin_manifold_t).",
    )
    r"""
    Euclidean is the default. Isolated molecules use
    ``rigid_quotient`` (Sella Cartesian \(R^{3N}/SE(3)\)) or
    ``mw_rigid`` (Page-McIver / Sella IRC Eckart). ``sphere`` is
    \(S^{n-1}\), ``so3`` a row-major 9-vector, ``stiefel`` is
    \(\mathrm{St}(n,1)\), ``se3`` is rotation then translation
    (length 12). With a frozen atom ``rigid_quotient`` and ``mw_rigid``
    run as ``euclidean``.
    """


class CGConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    cg_no_overshooting: bool = Field(
        default=False, description="If true, prevent overshooting in CG."
    )
    cg_knock_out_max_move: bool = Field(
        default=False, description="If true, limit the maximum move in CG."
    )
    cg_line_search: bool = Field(
        default=False, description="If true, perform a line search in CG."
    )
    cg_line_converged: float = Field(
        default=0.1, description="Convergence criterion for the line search in CG."
    )
    cg_max_iter_before_reset: int = Field(
        default=0, description="Maximum number of iterations before reset in CG."
    )
    cg_max_iter_line_search: int = Field(
        default=10,
        description="Maximum number of iterations for the line search in CG.",
    )


class SDConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    sd_alpha: float = Field(default=0.1, description="Alpha value for SD.")
    sd_two_point: bool = Field(
        default=False, description="If true, use the two-point method in SD."
    )


class RefineConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    refine_opt_method: Literal["none", "cg", "lbfgs", "fire", "box", "qm"] = Field(
        default="none",
        description="The optimization method to use for refinement.",
    )
    """
    Options:
      - ``none``: No refinement optimization
      - ``cg``: Conjugate gradient
      - ``lbfgs``: Limited Memory Broyden-Fletcher-Goldfarb-Shanno QuasiNewton optimizer
      - ``fire``: Fast inertial relaxation engine
      - ``box``: Optimizes the atom positions and box using quickmin
      - ``qm``: Quickmin
    """
    refine_threshold: float = Field(
        default=0.5, description="Threshold for refinement optimization."
    )


class ServeConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    host: str = Field(
        default="localhost",
        description="Hostname to bind serve mode RPC servers to.",
    )
    port: int = Field(
        default=12345,
        description="TCP port for single-potential or replicated serve mode.",
    )
    replicas: int = Field(
        default=1,
        description="Number of replicated server instances. In gateway mode, this is the pool size.",
    )
    gateway_port: int = Field(
        default=0,
        description="If > 0, start a single gateway on this port backed by a pool of 'replicas' potential instances dispatched round-robin. Set to 0 to disable gateway mode.",
    )
    endpoints: str = Field(
        default="",
        description="Multi-model serve spec: comma-separated 'potential:port' or 'potential:host:port' entries. When set, overrides single-potential serve.",
    )


class DebugConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    save_stdout: bool = Field(
        default=False,
        description="Save the standard output from the client to a file named stdout_0.dat.",
    )
    interactive_shell: bool = Field(
        default=True, description="Enable or disable the interactive shell."
    )
    result_files_path: str = Field(
        default="./debug_results/", description="Where to store all result files."
    )
    use_mean_time: bool = Field(
        default=False,
        description="Select transition times from the mean of the exponential distribution of escape times.",
    )
    register_extra_results: bool = Field(
        default=False,
        description="Register processes found for a state after leaving that state.",
    )
    target_trajectory: bool = Field(
        default=False,
        description="Follow the state-to-state trajectory of another AKMC simulation.",
    )
    keep_bad_saddles: bool = Field(
        default=False,
        description="Keep data about bad saddles. If true, the result files for failed saddle searches are kept in the badprocdata directory within the state directory for that search.",
    )
    keep_all_result_files: bool = Field(
        default=False, description="Stores all result files in main_directory/results."
    )
    estimate_neb_eigenvalues: bool = Field(
        default=False,
        description="Write out the estimated lowest eigenvalue for each image of the NEB. This can significantly slow down the calculation!",
    )
    neb_mmf_estimator: Literal["dimer", "lanczos"] = Field(
        default="dimer",
        description="Estimator used to get the lowest eigenvalue, only used if estimate_neb_eigenvalues is true.",
    )
    write_movies: bool = Field(
        default=False, description="Output a movie of the calculation."
    )
    write_movies_interval: int = Field(
        default=1, description="Write a movie frame every write_movies_interval steps."
    )
    write_deprecated_outs: bool = Field(
        default=False,
        description="Temporarily also write deprecated sidecar outputs such as minimization.dat and climb.dat alongside the new metadata-rich .con movies.",
    )
    # TODO(rg): Document, from config.yaml
    stop_criterion: float = Field(
        default=1e8, description="Criterion to stop the calculation."
    )


class DimerConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    opt_method: Literal["sd", "cg", "lbfgs"] = Field(
        default="cg",
        description="Optimization algorithm to choose the dimer rotation direction.",
    )
    """
    Options:
     - 'sd': Steepest descent, rotate along the rotational force.
     - 'cg': Conjugate gradient, rotate along conjugate directions.
     - 'lbfgs': Limited memory Broyden-Fletcher-Goldfarb-Shanno Quasi-Newton optimizer.
    """

    converged_angle: float = Field(
        default=5.0,
        description=(
            "The dimer is considered converged if it will be rotated fewer"
            " degrees than this angle. min_mode_method = xtsci passes it to"
            " rgsaddle as rotation_angle_tol, in radians."
        ),
    )
    rotations_max: int = Field(
        default=10,
        description=(
            "This is the maximum number of rotations allowed for the dimer for"
            " each minimum mode estimation, and the rotation budget of"
            " min_mode_method = xtsci."
        ),
    )

    finite_angle: float = Field(
        default=0.005, description="Finite angle for dimer rotation."
    )
    dimer_improved: bool = Field(
        default=True, description="Indicates if the improved dimer method is used."
    )
    dimer_max_iterations: int = Field(
        default=1000, description="Maximum number of iterations allowed for the dimer."
    )
    dimer_rotations_min: int = Field(
        default=1,
        description="Minimum number of rotations for the dimer. [not improved]",
    )
    dimer_torque_min: float = Field(
        default=0.1,
        description=(
            "Minimum torque for the dimer. [not improved] min_mode_method ="
            " xtsci passes it to rgsaddle as rotation_tol, except under the"
            " improved dimer, which passes 0."
        ),
    )
    dimer_torque_max: float = Field(
        default=1.0, description="Maximum torque for the dimer. [not improved]"
    )
    dimer_remove_rotation: bool = Field(
        default=False, description="Indicates if the rotation should be removed."
    )
    """
    Implements the method of :cite:t:`dm-melanderRemovingExternalDegrees2015`
    """


class NudgedElasticBandConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    images: int = Field(
        default=5, description="Number of NEB images between the fixed endpoints."
    )
    spring: float = Field(
        default=5.0, description="The spring constant, in eV/Ang^2 between the images."
    )
    solid_state: bool = Field(
        default=False,
        description="Relax the lattice vectors of each interior image with the atoms.",
    )
    """
    The cell of each interior image moves with the atoms. The cell stays
    lower triangular: the first lattice vector lies on x and the second lies
    in the xy plane, so the band cannot rotate as a rigid body. A cell that
    is already lower triangular is left as written, including the sign of
    each edge. Atomic displacements and cell strain share one Jacobian
    (doi:10.1063/1.3684549). Periodic boundaries are required. A potential
    that does not report the Cauchy stress is refused.
    ``ci_mmf``, ``zoom_neb``, ``onsager_machlup``, ``neb_doubly_nudged``,
    and ``neb_elastic_band`` are refused, and ``initializer`` must be
    ``linear`` or ``file``.
    """
    solid_state_weight: float = Field(
        default=1.0,
        description=(
            "Multiplier on the cell block of the solid-state Jacobian "
            "(doi:10.1063/1.3684549). 1 weights a cell strain like an atomic move."
        ),
    )
    temperature: float = Field(
        default=0.0,
        description=(
            "Temperature in kelvin for the harmonic quantum free energy "
            "along the band. Zero leaves the profile on the potential energy."
        ),
    )
    tunnel_wall_points: int = Field(
        default=0,
        ge=0,
        description=(
            "Force calls past each end minimum of the converged band, along "
            "its end segment continued outward, for the outer walls of the "
            "one-dimensional tunnelling levels. 0 continues each well by its "
            "fit."
        ),
    )
    solid_state_pressure: float = Field(
        default=0.0,
        description=(
            "External hydrostatic pressure in eV/Angstrom^3 on the solid-state "
            "band. Positive pressure favors a smaller cell. 0 keeps the "
            "potential-energy band."
        ),
    )
    climbing_image_method: bool = Field(
        default=True, description="Indicates if the climbing image method is used."
    )
    """
    As discussed in :cite:t:`neb-henkelmanClimbingImageNudged2000`.
    """
    old_tangent: bool = Field(
        default=False, description="Indicates if the old tangent method is used."
    )
    """
    From :cite:t:`neb-millsQuantumThermalEffects1994`, before :cite:t:`neb-henkelmanImprovedTangentEstimate2000`.
    """
    neb_max_iterations: int = Field(
        default=1000, description="Maximum number of iterations allowed for the NEB."
    )
    neb_climbing_image_converged_only: bool = Field(
        default=True,
        description=(
            "If true, NEB convergence compares the climbing image to the force "
            "tolerance, but only after the rest of the band is within "
            "climbing_image_band_slack times that tolerance."
        ),
    )
    neb_climbing_image_band_slack: float = Field(
        default=10.0,
        description=(
            "When climbing_image_converged_only is true, reject convergence if "
            "any non-CI image exceeds this multiple of the force tolerance."
        ),
    )
    neb_doubly_nudged: bool = Field(
        default=False, description="Indicates if the doubly nudged method is used."
    )
    neb_doubly_nudged_switching: bool = Field(
        default=False,
        description="Indicates if the doubly nudged switching method is used.",
    )
    """
    Method as demonstrated in :cite:t:`neb-trygubenkoDoublyNudgedElastic2004`.
    """
    neb_elastic_band: bool = Field(
        default=False, description="Indicates if the elastic band method is used."
    )
    converged_force: float = Field(
        default=0.01,  # Assuming `optConvergedForce` is 0.0 as it's not provided
        description="Converged force threshold for the NEB.",
    )
    """
    This defaults to being the same as :any:`eon.schema.OptimizerConfig.converged_force`
    """
    onsager_machlup: bool = Field(
        default=False,
        description="Indicates if the Onsager-Machlup (OM) Action is used.",
    )
    """
    Method as demonstrated in :cite:t:`neb-mandelliModifiedNudgedElastic2021`.
    """
    om_optimize_k: bool = Field(
        default=True,
        description="Indicates if the Onsager-Machlup (OM) Action spacing is recalculated at each step.",
    )
    om_k_scale: float = Field(
        default=1.0,
        description="Indicates stiffness of OM adaption of springs.",
    )
    """
    Stiffness:
    - > 1 (stiff) provides a smoother path but may "cut corners" near the saddle
    - < 1 (softer) hugs valleys but paths may become jagged/noisy
    """
    om_k_min: float = Field(
        default=0.1,
        description="Minimum stiffness.",
    )
    om_k_max: float = Field(
        default=100,
        description="Minimum stiffness.",
    )
    geometric_spring: bool = Field(
        default=False,
        description="Parallel spring from the difference of squared neighbour distances.",
    )
    band_precon: Literal["none", "exp"] = Field(
        default="none",
        description="Metric inside the band projection of the rgsaddle band.",
    )
    """
    ``exp`` installs the per-image exponential metric (Packwood et al.
    2016) in the band projection, as Makri, Ortner and Kermode (2019)
    write it. The spring constant is then the dimensionless
    ``kappa = spring / mu``. Needs the rgsaddle band (``opt_method`` lbfgs,
    fire or xtsci on a build linked to rgsaddle 0.3.0 or newer) with a
    uniform spring and the improved tangent. Refused with ``solid_state``
    and with one atom per image. With fixed atoms it needs rgsaddle 0.5.0 or
    newer and acts on the free atoms. Each fixed atom is then fixed on all
    three axes and sits at one place in every image. Experimental: it does
    not yet reproduce the 2019 method.
    """
    band_precon_mu: float = Field(
        default=0.0,
        description="Energy scale mu of the band metric; 0 lets rgsaddle estimate it.",
    )
    """
    The estimate takes two force calls on a copy of the first interior
    image before the first step.
    """
    band_stepper: Literal["auto", "ode12r"] = Field(
        default="auto",
        description="Stepper of the rgsaddle band.",
    )
    """
    ``auto`` follows ``opt_method``. ``ode12r`` is the adaptive ODE12r
    stepper (Makri, Ortner and Kermode 2019), ODE12r-Exp with
    ``band_precon = exp``. Needs rgsaddle 0.3.0 or newer.
    """
    energy_weighted: bool = Field(
        default=False, description="Indicates if the energy-weighted method is used."
    )
    """
    Method as demonstrated in :cite:t:`neb-asgeirssonNudgedElasticBand2021`.
    """
    ew_trigger: float = Field(
        default=10.0,
        description="Threshold for the energy-weighted method.",
    )
    ew_ksp_min: float = Field(
        default=0.972,
        description="Minimum value for KSP in the energy-weighted method.",
    )
    ew_ksp_max: float = Field(
        default=9.72, description="Maximum value for KSP in the energy-weighted method."
    )
    initial_path_in: str = Field(
        default="",
        description="File from which the initial path is read.",
    )
    """
    This file must contain a list of .con files, one per image on the path.
    """
    initializer: Literal["linear", "idpp", "idpp_collective", "sidpp", "file"] = Field(
        default="linear",
        description="Initialization strategy.",
    )
    """
    Options:
    - ``linear``: Euclidean distance based image interpolation for initial NEB paths.
    - ``idpp``: Image depedent pair potential initialzation :cite:t:`neb-smidstrupImprovedInitialGuess2014`.
    - ``idpp_collective``: IDPP as a potential initialized with the NEB.
    - ``sidpp``: Sequential Image depedent pair potential initialzation :cite:t:`neb-schmerwitzImprovedInitializationOptimal2024`.
    - ``file``: Start from an arbitrary path, needs initial_path_in set as well.
    """
    init_max_iterations: int = Field(
        default=5000, description="Steps to run the IDPP for."
    )
    init_max_move: float = Field(
        default=0.1, description="Max move for NEB initialization."
    )
    init_force_threshold: float = Field(
        default=0.001, description="Force threshold for NEB IDPP initialization."
    )
    sidpp_growth_alpha: float = Field(
        default=0.33, description="The step size for adding new images in S-IDPP."
    )
    minimize_endpoints: bool = Field(
        default=False,
        description="Minimize the reactant and product before the NEB.",
    )
    minimize_endpoints_for_ipath: bool = Field(
        default=False,
        description="Minimize the reactant and product before the NEB, even if an initial path is provided.",
    )
    ci_after: float = Field(
        default=math.inf,
        description="Convergence before the CI is turned on.",
    )
    ci_mmf: bool = Field(
        default=False,
        description="Use an MMF method for the CI.",
    )
    ci_mmf_after: float = Field(
        default=0.5,
        description="Convergence before the CI is turned on.",
    )
    ci_mmf_nsteps: int = Field(
        default=10,
        description="Number of steps for which the MMF is run at the CI image.",
    )
    ci_mmf_ci_stability_count: int = Field(
        default=5,
        description="Number of stable iterations before settling on a CI image index.",
    )
    ci_mmf_angle: float = Field(
        default=0.8,
        description="Alignment threshold w.r.t NEB mode.",
    )
    ci_mmf_restore_unhelpful: bool = Field(
        default=False,
        description=(
            "Restore the walked image after an alignment reject or force "
            "increase on that image. A CI-index hop after a downhill dimer "
            "step is not a force increase. False is the Frontiers OCI-NEB "
            "protocol (doi:10.3389/fchem.2026.1807063, Algorithm 1): restore "
            "only on positive curvature."
        ),
    )
    setup_mmf_peaks: bool = Field(
        default=True,
        description="Generate modes and peak configurations.",
    )
    mmf_peak_tolerance: float = Field(
        default=0.05,
        description="Generate modes and peak configurations.",
    )
    zoom_neb: bool = Field(
        default=False,
        description=(
            "After the climbing image is stable, pack every image onto a "
            "window around it and continue the band, including OCINEB."
        ),
    )
    zoom_alpha: float = Field(
        default=0.5,
        description=(
            "Auto window keeps images above this fraction of the barrier "
            "height, measured from the lower endpoint."
        ),
    )
    zoom_offset: int = Field(
        default=1,
        description="Manual window half-width in images on each side of the climbing image.",
    )
    zoom_mode: Literal["auto", "manual"] = Field(
        default="auto",
        description="auto uses zoom_alpha; manual uses zoom_offset.",
    )
    zoom_after: float = Field(
        default=0.0,
        description=(
            "Band force that arms Zoom-NEB. 0 uses ten times converged_force."
        ),
    )
    zoom_interpolation: Literal["cubic", "linear"] = Field(
        default="cubic",
        description="Arc-length interpolation used to pack images into the window.",
    )
    zoom_ci_stability: int = Field(
        default=5,
        description="Iterations the climbing-image index must stay fixed before zoom.",
    )
    zoom_max_iterations: int = Field(
        default=0,
        description="Iterations allowed after zoom. 0 keeps the band iteration cap.",
    )


class SoapNebConfig(BaseModel):
    """config.ini [SOAP NEB] section: the space a nudged elastic band measures
    distance in. ``soap_neb_mode = descriptor_riemannian`` takes the tangents
    and the spring lengths between the SOAP vectors of the images and steps
    the images in Cartesian coordinates. It needs a client built with rgsaddle
    2.0.0 or newer. ``soap_neb_mode = euclidean`` reads nothing else here."""

    model_config = ConfigDict(use_attribute_docstrings=True, allow_inf_nan=False)

    soap_neb_mode: Literal["euclidean", "descriptor_riemannian"] = Field(
        default="euclidean",
        description=(
            "euclidean is the Cartesian band of [Nudged Elastic Band]. "
            "descriptor_riemannian measures the band in SOAP space."
        ),
    )
    tikhonov_lambda: float = Field(
        default=0.01,
        ge=0,
        description=(
            "Damping added to the pullback metric J^T J, relative to its mean "
            "eigenvalue. 0 takes the shrinkage estimate of "
            "doi:10.1109/TSP.2010.2053029 instead."
        ),
    )
    max_move: float = Field(
        default=0.05,
        gt=0,
        description=(
            "Largest displacement of one atom in one band step, in Angstrom. "
            "The descriptor band does not read [Optimizer] max_move."
        ),
    )
    cutoff_radius: float = Field(
        default=4.0,
        gt=0,
        description="Radius of the SOAP neighbourhood, in Angstrom.",
    )
    density_width: float = Field(
        default=0.3,
        gt=0,
        description="Width of the Gaussian on each neighbour, in Angstrom.",
    )
    max_radial: int = Field(
        default=6, ge=1, description="Radial basis functions per species."
    )
    max_angular: int = Field(
        default=4, ge=0, description="Highest angular momentum of the expansion."
    )
    smoothing_width: float = Field(
        default=0.5,
        description=(
            "Width of the cosine that closes the cutoff, in Angstrom. The "
            "descriptor band takes 0.5 only."
        ),
    )
    project_tangent_to_manifold: bool = Field(
        default=True,
        description=(
            "Project the tangent onto the tangent space of the descriptor map. "
            "The descriptor band always does; false is refused."
        ),
    )
    geodesic_descriptor_init: bool = Field(
        default=False,
        description=(
            "Start from a geodesic in descriptor space. The band starts from "
            "the [Nudged Elastic Band] initializer; true is refused."
        ),
    )

    @model_validator(mode="after")
    def refuse_what_the_descriptor_band_cannot_do(self):
        if self.soap_neb_mode == "euclidean":
            return self
        if self.smoothing_width != 0.5:
            raise ValueError("descriptor_riemannian takes smoothing_width = 0.5 only")
        if not self.project_tangent_to_manifold:
            raise ValueError(
                "descriptor_riemannian needs project_tangent_to_manifold = true"
            )
        if self.geodesic_descriptor_init:
            raise ValueError(
                "descriptor_riemannian needs geodesic_descriptor_init = false"
            )
        return self


class LanczosConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    tolerance: float = Field(
        default=0.001,
        description="This is the convergence criteria for relative change in the estimated lowest eigenvalue.",
    )
    max_iterations: int = Field(
        default=20,
        description="The maximum number of refinement iterations when calculating the minimum eigenvalue.",
    )
    quit_early: bool = Field(
        default=True,
        description="If the relative change between the previous lowest eigenvalue and the curvature along the initial direction is less than the tolerance, terminate.",
    )
    phva_atoms: Union[str, list[int]] = Field(
        default="All",
        description=(
            "PHVA mobile/active atoms for the Lanczos Krylov space (not free/fixed): "
            "comma-delimited indices or 'All' for every free atom."
        ),
    )


class DavidsonConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    tolerance: float = Field(
        default=0.01,
        description="Convergence on relative eigenvalue change and residual norm for the Davidson min-mode Ritz pair.",
    )
    max_iterations: int = Field(
        default=20,
        description="Maximum subspace dimension / Davidson iterations.",
    )
    diagonal_preconditioner: bool = Field(
        default=False,
        description="Use a cheap | (H v)_i / v_i | heuristic preconditioner (not the true Hessian diagonal).",
    )
    phva_atoms: Union[str, list[int]] = Field(
        default="All",
        description=(
            "PHVA mobile/active atoms for the Davidson Ritz space (not free/fixed): "
            "comma-delimited indices or 'All' for every free atom."
        ),
    )


class ARTnConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    push_step_size: float = Field(
        default=0.3,
        description="Step size for the initial push away from the minimum, in Angstroms.",
    )
    force_threshold: float = Field(
        default=0.05,
        description="Force convergence criterion for saddle point, in eV/Angstrom. Maps to pARTn's forc_thr.",
    )
    max_iterations: int = Field(
        default=500,
        description="Maximum number of ARTn iterations.",
    )
    ninit: int = Field(
        default=-1,
        description="Number of initial push steps before Lanczos eigenmode estimation. -1 keeps pARTn's built-in default. 0 skips the push phase and goes directly to Lanczos (appropriate when eOn supplies the displacement). Larger values let ARTn explore further from the minimum.",
    )
    nperp_limitation: str = Field(
        default="default",
        description="Comma-separated ints controlling max perp-relax steps per Lanczos cycle. 'default' uses pARTn defaults. '-1' for unlimited (smooth potentials). '20,30' for ML potentials.",
    )
    lanczos_min_size: int = Field(
        default=-1,
        description="Minimum Lanczos iterations before convergence check. -1 uses pARTn default (3). Set to 1 for refinement near a known saddle.",
    )
    nsmooth: int = Field(
        default=-1,
        description="Number of smooth interpolation steps between push and eigenvector. -1 uses pARTn default. 0 disables smoothing.",
    )
    filin: str = Field(
        default="",
        description="Path to an artn.in style input file. Empty keeps pARTn's post-artn_create NAN_STR sentinel ('BBBB'), so no file is read and all parameters come from this [ARTn] section. A non-empty value must name a file on disk; eOn checks before pARTn setup and aborts with a clear error when missing.",
    )


class IRAConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    distance_threshold: float = Field(
        default=0.3,
        description="Distance threshold for atom matching in structure comparison.",
    )
    symmetry_threshold: float = Field(
        default=0.1,
        description="Threshold for symmetry detection (SOFI algorithm).",
    )
    use_pbc: bool = Field(
        default=False,
        description="Use periodic boundary conditions for structure comparison.",
    )


class BGSDConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    alpha: float = Field(
        default=10.0,
        description="Bias prefactor for the BGSD objective.",
    )
    beta: float = Field(
        default=0.2,
        description="Energy offset used in the BGSD bias term.",
    )
    gradientfinitedifference: float = Field(
        default=0.000001,
        description="Finite-difference step used to estimate the BGSD gradient.",
    )
    Hforceconvergence: float = Field(
        default=0.01,
        description="Convergence threshold for the Hessian-like force component.",
    )
    grad2energyconvergence: float = Field(
        default=0.000001,
        description="Convergence threshold for the squared-gradient energy criterion.",
    )
    grad2forceconvergence: float = Field(
        default=0.0001,
        description="Convergence threshold for the squared-gradient force criterion.",
    )


class HessianConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)
    phva_atoms: Union[str, list[int]] = Field(
        default="All",
        description=(
            "PHVA mobile/active atoms displaced in the Hessian FD (not free/fixed): "
            "comma-delimited indices, e.g. 0,1,2, or 'All' for every free atom."
        ),
    )
    zero_freq_value: float = Field(
        default=1e-6, description="The value assigned to zero frequencies."
    )
    fd_scheme: Optional[
        Literal["one_sided", "central", "fourth", "fourth_order", "central4"]
    ] = Field(
        default=None,
        description=(
            "Finite-difference stencil of the assembled Hessian: one_sided,"
            " central, or fourth (fourth_order, central4). When it is not set,"
            " the instanton and line-integral tunnelling jobs use central and"
            " every other job one_sided."
            " Lanczos and Davidson Hessian-vector products use the"
            " fourth-order stencil for fourth, and forward differences for"
            " one_sided and central. min_mode_method = xtsci takes forward"
            " differences for one_sided and central differences for central"
            " and fourth."
        ),
    )
    write_modes: bool = Field(
        default=True,
        description=(
            "Write every normal mode to modes.con: the Cartesian mode as a"
            " displacements section, with its eigenvalue, hbar omega and"
            " wavenumber as frame metadata."
        ),
    )


class LinebConfig(BaseModel):
    search_model: Literal["direct", "gpridge"] = Field(
        default="direct",
        description=(
            "Model used to propose LI-NEB path updates. direct evaluates each update"
            " with the configured potential. gpridge proposes updates from a Gaussian"
            " process and evaluates convergence and the rate on the same potential."
        ),
    )

    model_config = ConfigDict(
        use_attribute_docstrings=True,
        allow_inf_nan=False,
        json_schema_extra={
            "allOf": [
                {
                    "if": {"required": ["image_hessian_step"], "properties": {"image_hessian_step": {"exclusiveMinimum": 0}}},
                    "then": {"required": ["interpolated_hessian"], "properties": {"interpolated_hessian": {"const": True}}},
                },
            ]
        },
    )

    initial_path: str = Field(
        default="",
        description=(
            "Multi-frame seed band (neb.con) with at least three images. Interior"
            " images must start at or"
            " above energy plus the turning width."
        ),
    )
    energy: float = Field(
        default=0.0,
        description="Tunneling energy E of the equipotential endpoints, eV.",
    )
    opt_tol: float = Field(
        default=1e-3, ge=0,
        description="Mass-weighted stop on the nudged force.",
    )
    perp_tol: float = Field(
        default=1e-3, ge=0,
        description="Mass-weighted stop on the perpendicular action gradient.",
    )
    spring: float = Field(default=0.1, gt=0, description="Parallel spacing spring.")
    linear_seed: bool = Field(default=False, description="Join the initial turning points with a straight path.")
    endpoint_convergence: bool = Field(default=False, description="Apply opt_tol to the endpoints and perp_tol to the interior.")
    result_cache: str = Field(default="", description="Path to the rgpot result cache for this LI-NEB job.")
    projected_verlet: bool = Field(default=False, description="Optimize the band with velocity-projected velocity Verlet.")
    interpolated_hessian: bool = Field(default=False, description="Interpolate path-image Hessians to the rate beads.")
    image_hessian_step: float = Field(default=0.0, ge=0, allow_inf_nan=False, description="Cartesian displacement in angstrom for image Hessians. Zero selects the solver default.")
    interpolated_force_clock: bool = Field(default=False, description="Propagate imaginary time with velocity Verlet on the interpolated tangential image force.")
    endpoint_kappa: float = Field(default=0.0, ge=0, allow_inf_nan=False,
                                  description="Fixed endpoint coefficient; zero selects endpoint_scale.")
    endpoint_scale: float = Field(
        default=0.2, gt=0, description="Endpoint equipotential force scale."
    )
    time_step: float = Field(
        default=0.1, gt=0, description="Initial FIRE / quick-min time step."
    )
    max_move: float = Field(
        default=0.2, ge=0,
        description=(
            "Step cap; per atom when molecular, else whole-band Euclidean"
            " length. 0 leaves the step uncapped."
        ),
    )
    turning_width: float = Field(
        default=1e-3, gt=0, lt=1,
        description=(
            "Fraction of the highest seed height above E; interiors stay"
            " above E+w."
        ),
    )
    hbar: float = Field(
        default=0.06465415129579072, gt=0,
        description=(
            "hbar in eV^0.5 amu^0.5 Angstrom. Temperature is hbar/(k_B tau)."
        ),
    )
    boltzmann: float = Field(
        default=8.617333262145177e-5, gt=0,
        description="Boltzmann constant in eV/K.",
    )
    quadrature_pairs: int = Field(
        default=4,
        ge=1,
        le=4096,
        description="Simpson pairs per chord for the period quadrature.",
    )
    max_steps: int = Field(
        default=1000, ge=1, description="Optimizer step budget."
    )
    beads: int = Field(
        default=0,
        ge=0,
        le=65536,
        json_schema_extra={"not": {"const": 1}},
        description=(
            "Harmonic quantum TST replicas. 0 writes the path only (JSON rate"
            " null). Must be 0 or from 2 to 65536; beads = 1 is refused."
        ),
    )
    molecular: bool = Field(
        default=False,
        description=(
            "false expands atom masses to coordinates. true is for a free"
            " molecule: it takes out rotation and translation by a fit of each"
            " image to the one before it (see adjacent_alignment), and needs"
            " every atom free."
        ),
    )
    adjacent_alignment: bool = Field(
        default=True,
        description=(
            "With molecular = true, true fits each image to the one before it"
            " and false fits every image to the first one. false gives too large"
            " an action and too low a rate for a molecule that turns far along"
            " the band. The key does nothing with molecular = false."
        ),
    )

    @model_validator(mode="after")
    def validate_image_hessian_step(self):
        if self.image_hessian_step > 0 and not self.interpolated_hessian:
            raise ValueError("image_hessian_step requires interpolated_hessian")
        return self

    @validator("beads")
    def beads_not_one(cls, v):
        if v == 1:
            raise ValueError(
                "beads must be 0 (path only) or at least 2 (harmonic QTST)"
            )
        return v


class InstantonConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    mode: Literal["splitting", "rate"] = Field(
        default="splitting",
        description=(
            "splitting: the tunnelling splitting between two minima. rate:"
            " the thermal rate out of the reactant through the saddle: the"
            " ring below the crossover temperature, and the parabolic"
            " barrier factor above it."
        ),
    )
    reactant_filename: str = Field(
        default="reactant.con", description="The first minimum."
    )
    product_filename: str = Field(
        default="product.con", description="The second minimum."
    )
    initial_path: str = Field(
        default="",
        description=(
            "A multi-frame con file (neb.con) to start the path from; empty"
            " starts from the straight line between the minima."
        ),
    )
    initial_ring: str = Field(
        default="",
        description=(
            "Rate mode: closed-ring geometry seed with exactly beads CON frames. "
            "Coordinates are checked against the reference surface; cached "
            "energies and forces are ignored."
        ),
    )
    physical_bath_filename: str = Field(
        default="",
        description="Rate mode: physical bath model and mass-weighted retained-coordinate mapping.",
    )
    beads: int = Field(
        default=256,
        ge=4,
        description=(
            "Beads on the path. The splitting uses this many segments between"
            " the minima; the rate uses this many on the closed ring."
        ),
    )
    beta_hbar_omega: float = Field(
        default=30.0,
        gt=0.0,
        description=(
            "Imaginary time the path spans, in units of 1 / omega of the"
            " stiffer minimum along the line between them."
        ),
    )
    max_iterations: int = Field(
        default=5000, description="Steps of the ring search."
    )
    force_tolerance: float = Field(
        default=1e-3,
        description="Largest bead residual at convergence, eV / (amu^0.5 Angstrom).",
    )
    hessian_stride: int = Field(
        default=1,
        ge=1,
        description=(
            "Finite-difference Hessians on every stride-th bead, linear in"
            " between; 1 takes one on every bead."
        ),
    )
    symmetrize: bool = Field(
        default=True,
        description=(
            "Mode splitting: minima of different energy tunnel on the surface"
            " with the difference switched off along the path. False writes"
            " no splitting once beta |dV| reaches 0.1."
        ),
    )
    saddle_filename: str = Field(
        default="saddle.con",
        description="Mode rate: the first-order saddle out of the reactant.",
    )
    temperature: float = Field(
        default=0.0,
        ge=0.0,
        description=(
            "Mode rate: T in K. Below the crossover the job optimises the"
            " ring. Above it the job writes the parabolic barrier factor."
            " 0 leaves it unset, and mode rate then refuses to run unless"
            " temperatures is set."
        ),
    )
    temperatures: str = Field(
        default="",
        description=(
            "Mode rate: comma-separated temperatures in K. The highest is"
            " searched first and each ring starts the next. Empty uses"
            " temperature."
        ),
    )
    half_ring: bool = Field(
        default=True,
        description=(
            "Mode rate: an even bead count evaluates the potential from"
            " one turning point to the other and copies it onto the other"
            " half. An odd count evaluates every bead."
        ),
    )
    physical_hessian_step: float = Field(
        default=1e-4,
        gt=0,
        allow_inf_nan=False,
        description=(
            "Physical bead-Hessian central displacement in sqrt(amu) Angstrom;"
            " independent of directional Lanczos finite differences."
        ),
    )
    newton_limit: int = Field(
        default=9223372036854775807,
        ge=0,
        description=(
            "Maximum active ring coordinates for dense Newton; zero selects"
            " the matrix-free dimer search. The default is the 64-bit"
            " maximum, including on Windows where long is 32 bits."
        ),
    )
    lanczos_step: float = Field(
        default=1e-4,
        gt=0,
        allow_inf_nan=False,
        description=(
            "Directional Lanczos displacement in sqrt(amu) Angstrom;"
            " independent of physical_hessian_step."
        ),
    )
    reactant_hessian_filename: str = Field(
        default="",
        description="Optional saved reactant Hessian; empty computes it.",
    )
    saddle_hessian_filename: str = Field(
        default="",
        description="Optional saved saddle Hessian; empty computes it.",
    )
    initial_hessians: Literal["saddle", "finite_difference"] = Field(
        default="saddle",
        description=(
            "Mode rate: where the bead Hessian blocks start. saddle copies the"
            " saddle Hessian to every bead at no force calls; finite_difference"
            " takes 2 f gradient calls per bead first."
        ),
    )
    energy_shift: float = Field(
        default=0.0,
        description="Subtracted from every bead potential, in eV.",
    )
    discretization: str = Field(
        default="",
        description=(
            "Empty keeps every spring equal. One positive weight per bead,"
            " comma-separated, divides the spring from that bead to the next."
        ),
    )
    friction: Literal["none", "implicit", "explicit"] = Field(
        default="none",
        description=(
            "Mode rate: Litman friction bath. none leaves the ring"
            " potential unchanged. implicit uses friction_eta on every"
            " bead. explicit uses friction_eta_beads, one value per bead."
        ),
    )
    friction_eta: float = Field(
        default=0.0,
        ge=0.0,
        description=(
            "Fixed bath curvature eta_eff in eV/(amu Angstrom^2), equal on every bead."
            " For physical scalar Ohmic damping use eta_eff=gamma_internal/(beta_P*kHbar)."
            " Raw coefficients are not rescaled across temperature or bead count."
        ),
    )
    friction_eta_beads: str = Field(
        default="",
        description=(
            "Fixed bath curvatures in eV/(amu Angstrom^2), comma-separated, one per bead."
            " Values stay fixed while differentiating the quadratic bead operator."
        ),
    )
    collapse_fraction: float = Field(
        default=1e-4,
        ge=0.0,
        lt=1.0,
        description=(
            "Mode rate: the search stops, with instanton_collapsed = 1, when"
            " B_N falls below this fraction of the starting ring's. 0 never"
            " stops."
        ),
    )
    rotation_zero_fraction: float = Field(
        default=0.1,
        gt=0.0,
        description=(
            "A reactant rotation is a zero mode when its curvature"
            " r^T H r / r^T r is at most this fraction of the softest"
            " vibration."
        ),
    )
    bead_ladder: bool = Field(
        default=False,
        description=(
            "Mode rate: start at a quarter of the beads and double up to"
            " the requested count. Off searches that count directly."
        ),
    )
    hessian_final: str = Field(
        default="recomputed",
        description=(
            "Mode rate: recomputed takes a Hessian on every stride-th bead."
        ),
    )
    springs: Literal["trotter", "eco"] = Field(
        default="trotter",
        description=(
            "Ring-polymer springs. eco is refused: the instanton uses"
            " Trotter springs."
        ),
    )
    pi_planes: int = Field(
        default=0,
        ge=0,
        description=(
            "Mode rate: planes for path-integral quantum TST after the"
            " instanton, from behind the reactant to the saddle. 0 leaves it"
            " off; otherwise at least 2."
        ),
    )
    pi_beads: int = Field(
        default=16, ge=1, description="Beads of each plane's ring."
    )
    pi_equilibration_steps: int = Field(
        default=500, ge=0, description="Equilibration steps per plane."
    )
    pi_sampling_steps: int = Field(
        default=2000,
        ge=20,
        description=(
            "Production steps per plane, split into ten blocks for the"
            " standard error."
        ),
    )
    pi_time_step: float = Field(
        default=0.5, gt=0.0, description="Ring time step, in femtoseconds."
    )
    pi_thermostat: Literal["pile", "piglet"] = Field(
        default="pile",
        description=(
            "pile, or piglet with the normal-mode GLE matrices in"
            " pi_gle_file."
        ),
    )
    pi_gle_file: str = Field(
        default="",
        description="GLE matrices for piglet, in the [Dynamics] path_gle_file format.",
    )
    pi_pile_tau: float = Field(
        default=100.0,
        gt=0.0,
        description="Centroid Langevin damping time, in femtoseconds.",
    )
    pi_pile_scale: float = Field(
        default=1.0,
        gt=0.0,
        description=(
            "Scales the critical PILE damping of the internal modes; below"
            " the crossover 0.5 samples the soft modes at the barrier faster."
        ),
    )
    pi_seed: int = Field(
        default=1, ge=0, description="Seed for the plane sampling."
    )
    pi_direction: Literal["mode", "line"] = Field(
        default="mode",
        description=(
            "Plane normal: the saddle's unstable mode, or the mass-weighted"
            " reactant-to-saddle line. mode falls back to line when the mode"
            " is more than 60 degrees off the line."
        ),
    )
    pi_reactant_extent: float = Field(
        default=0.5,
        ge=0.0,
        description=(
            "The first plane sits this fraction of the reactant-to-saddle"
            " distance behind the reactant."
        ),
    )
    pi_recrossing_parents: int = Field(
        default=0,
        ge=0,
        description=(
            "Parent configurations on the top plane for the ring-polymer MD"
            " transmission factor kappa. 0 leaves it off; otherwise at"
            " least 2."
        ),
    )
    pi_recrossing_children: int = Field(
        default=20,
        ge=1,
        description=(
            "Momentum draws per parent, each run forward and reversed."
        ),
    )
    pi_recrossing_time: float = Field(
        default=100.0,
        gt=0.0,
        description="Length of each child trajectory, in femtoseconds.",
    )
    pi_recrossing_spacing: int = Field(
        default=50,
        ge=1,
        description="Thermostatted plane steps between parents.",
    )


class LineIntegralTunnelingConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    reactant_filename: str = Field(
        default="reactant.con", description="Reactant minimum."
    )
    saddle_filename: str = Field(
        default="saddle.con", description="First-order saddle."
    )
    mep_filename: str = Field(
        default="neb.con",
        description="Multi-frame minimum-energy path crossing the saddle.",
    )
    images: int = Field(
        default=10, ge=3, description="Images on each optimal tunnelling path."
    )
    replicas: int = Field(
        default=128,
        ge=4,
        description="Equally spaced imaginary-time replicas for HQTST.",
    )
    energy_offset: float = Field(
        default=0.01,
        gt=0.0,
        description="First path energy below the saddle, in eV.",
    )
    lowest_temperature: float = Field(
        default=50.0,
        gt=0.0,
        description="Lowest requested continuation temperature, in K.",
    )
    energy_step: float = Field(
        default=0.01,
        gt=0.0,
        description="Maximum energy decrease between continuation paths, in eV.",
    )
    log_rate_tolerance: float = Field(
        default=0.5,
        gt=0.0,
        description="Largest allowed change in ln(k) between continuation paths.",
    )
    spring: float = Field(
        default=20.0,
        gt=0.0,
        description="LI-NEB spacing spring constant, in inverse Angstrom squared.",
    )
    contour: float = Field(
        default=1000.0,
        gt=0.0,
        description="Endpoint energy-contour parameter, in inverse eV Angstrom.",
    )
    force_tolerance: float = Field(
        default=0.01,
        gt=0.0,
        description="Largest interior perpendicular or endpoint force.",
    )
    max_iterations: int = Field(
        default=5000, ge=1, description="LI-NEB optimizer iterations."
    )
    li_neb_time_step: float = Field(
        default=0.01,
        gt=0.0,
        description="Velocity-projection velocity Verlet step.",
    )
    period_tolerance: float = Field(
        default=0.01,
        gt=0.0,
        description=(
            "Absolute tolerance for the imaginary-time period quadrature, "
            "in the internal mass-weighted time unit."
        ),
    )
    determinant_estimated_error: float = Field(
        default=0.1,
        gt=0.0,
        description=(
            "Stopping target for the estimated ln k error from the stochastic "
            "ring and reactant log-determinants; not a certified error bound."
        ),
    )
    optimizer: Literal[
        "velocity_verlet", "fire", "lbfgs", "cg", "qm", "sd", "xtsci"
    ] = Field(
        default="velocity_verlet",
        description="LI-NEB optimizer; velocity_verlet is the paper default.",
    )


class DynamicsConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    time_step: float = Field(
        default=1.0, description="The duration of each MD step, in femtoseconds."
    )
    time: float = Field(
        default=1000.0,
        description="Total MD time, in femtoseconds.",
    )
    thermostat: Literal[
        "none", "andersen", "langevin", "nose_hoover", "pile", "piglet"
    ] = Field(
        default="none", description="Thermostat to use for the dynamics simulation."
    )
    """
    Options:
    - ``none``: NVE dynamics with the verlet algorithm. Initial velocities set by temperature.
    - ``andersen``: Andersen thermostat with the Verlet algorithm.
    - ``langevin``: Langevin thermostat with the Verlet algorithm.
    - ``nose_hoover``: Nosé-Hoover thermostat with the Verlet algorithm.
    - ``pile``: path-integral Langevin equation on the ring-polymer normal modes.
    - ``piglet``: normal-mode GLE on the internal modes, Langevin on the centroid.
    """
    path_beads: int = Field(
        default=8,
        ge=1,
        description="Beads in a pile or piglet trajectory.",
    )
    path_springs: Literal["trotter", "eco"] = Field(
        default="trotter",
        description=(
            "Trotter ring-polymer springs, or economised springs."
            " eco is refused with piglet."
        ),
    )
    path_eco_omega_max: float = Field(
        default=0.0,
        ge=0.0,
        description=(
            "Highest physical frequency, in internal frequency units,"
            " reproduced by economised springs."
        ),
    )
    path_gle_file: str = Field(
        default="",
        description=(
            "Normal-mode GLE matrices for piglet. The file starts with"
            " the mode count and the matrix dimension, then each mode's"
            " drift matrix and covariance."
        ),
    )
    path_pile_tau: float = Field(
        default=100.0,
        gt=0.0,
        description="Centroid Langevin damping time, in femtoseconds.",
    )
    path_pile_scale: float = Field(
        default=1.0,
        gt=0.0,
        description="Scales the critical damping of the internal PILE modes.",
    )
    path_seed: int = Field(
        default=1,
        ge=0,
        description="Seed for the path-integral random numbers.",
    )
    andersen_collision_period: float = Field(
        default=100.0,
        description="The collision period (in fs) for the Andersen thermostat.",
    )
    andersen_alpha: float = Field(
        default=1.0, description="The collision strength in the Andersen thermostat."
    )
    nose_mass: float = Field(
        default=1.0,
        description="The effective mass of the additional degree of freedom in the Nosé-Hoover thermostat, which determines the coupling frequency of the thermostat.",
    )
    langevin_friction: float = Field(
        default=0.01,
        description="The damping coefficient for Langevin dynamics (1/fs).",
    )


class ParallelReplicaConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    dephase_time: float = Field(
        default=1000.0,
        description="Time (in fs) to decorrelate the replica trajectories.",
    )
    """
    The momenta will be inverted when reaching the dividing surface to prevent
    transitions occurring during this time.
    """

    state_check_interval: float = Field(
        default=1000.0, description="Frequency (in fs) to check the system state."
    )
    """
    Every ``state_check_interval``, the current configuration is minimized and
    compared to the initial state minimum to decide if a transition to a new
    state has occurred. When :any:`refine_transition` is set to true, the code
    will keep a buffer of configurations so that the transition time can be
    determined to more precision than ``state_check_interval``.
    """

    refine_transition: bool = Field(
        default=True, description="Whether the transition time is refined."
    )
    """
    When this option is true, an array of (:any:`state_check_interval`/
    :any:`state_save_interval`) configurations along the history of the
    trajectory is saved. A binary search is then used to determine the
    transition time. When this option is false, the transition time is taken to
    be when the new state was found. This function reduces the need for small
    values of :any:`state_check_interval`; the precision of the transition time
    is :any:`state_save_interval` * :any:`dynamics time_step
    <eon.schema.DynamicsConfig.time_step>`.
    """

    state_save_interval: float = Field(
        default=0.1 * 1000.0,  # 0.1 * state_check_interval
        description="Frequency to record system state.",
    )
    """
    How often the system is recorded to the buffer array when the
    :any:`refine_transition` option is
    activated. Increasing the value of
    :any:`state_save_interval` lowers the
    precision of the transition time estimate but also reduces memory usage and
    speeds up refinement of the transition step.
    """

    post_transition_time: float = Field(
        default=1000.0,
        description="Additional time (in fs) after a new state is found.",
    )
    """
    A state check will be employed after this post_transition_time to confirm
    that the state is stable. This additional check helps avoid meta-stable
    states. A value similar to
    :any:`dephase_time` is recommended.
    """

    stop_after_transition: bool = Field(
        default=False, description="Whether to stop the job when a new state is found."
    )

    dephase_loop_stop: bool = Field(
        default=False, description="Whether to stop the dephase loop."
    )

    dephase_loop_max: int = Field(
        default=5, description="Maximum number of dephase loops."
    )


class HyperdynamicsConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    bias_potential: Literal["none", "bond_boost"] = Field(
        default="none", description="Type of bias potential to use."
    )
    """
    Options:
    - ``none``: With no bias potential, run regular MD.
    - ``bond_boost``: Bond boost method.
    """

    bb_dvmax: float = Field(
        default=0.0, description="The magnitude of the bond-boost bias potential."
    )

    bb_rmd_time: float = Field(
        default=100.0,
        description="Regular MD duration (in fs) to determine equilibrium bond length before adding bias potential.",
    )

    bb_boost_atom_list: Union[str, list[int]] = Field(
        default="ALL",
        description="The atoms that will be displaced in the calculation: a comma delimited list of atom indices, e.g. 0,1,2. Default is 'All'.",
    )

    bb_rcut: float = Field(
        default=3.0,
        description="Cutoff distance (in Angstroms) for bonds included in the bond-boost potential.",
    )

    bb_stretch_threshold: float = Field(
        default=0.2, description="Defines the bond-boost dividing surface."
    )
    """
    It should be smaller than the maximum fractional nearest-neighbor bond stretch or compression at any transition state.
    """

    bb_ds_curvature: float = Field(
        default=0.95, description="Curvature near the bond-boost dividing surface."
    )
    """
    It should have a value <= 1. We recommend the value to be 0.9-0.98.
    """


class GPRDimerConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    finite_angle: float = Field(default=0.005)
    converged_angle: float = Field(
        default=0.08,
        description="Initial rotation convergence. The client default is 0.08. This is not the classical dimer angle.",
    )
    relaxation_converged_angle: float = Field(
        default=0.001,
        description="Rotation convergence after relaxation. The client default is 0.001.",
    )
    max_initial_rotation_iterations: int = Field(default=6)
    max_relaxation_rotation_iterations: int = Field(default=10)
    divisor_t_dimer: int = Field(default=10)
    max_outer_iterations: int = Field(default=300)
    max_inner_iterations: int = Field(default=1000)
    max_midpoint_displacement: float = Field(default=0.5)
    rotation_opt_method: str = Field(default="lbfgs")
    translation_opt_method: str = Field(default="lbfgs")
    active_radius: float = Field(default=5.0)
    dimer_separation: float = Field(default=0.01)
    force_threshold: float = Field(default=0.01)


class DistributedReplicaConfig(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    sampling_steps: int = Field(default=500, alias="sampling steps")
    target_temperature: float = Field(default=300.0)
    balance_steps: int = Field(default=500)


class Config(BaseModel):
    model_config = ConfigDict(use_attribute_docstrings=True)

    main: MainConfig
    structure_comparison: StructureComparisonConfig
    akmc: AKMCConfig
    basin_hopping: BasinHoppingConfig
    paths: PathsConfig
    dimer: DimerConfig
    neb: NudgedElasticBandConfig
    soap_neb: SoapNebConfig = Field(default_factory=SoapNebConfig)
    lanczos: LanczosConfig
    davidson: DavidsonConfig
    hessian: HessianConfig
    instanton: InstantonConfig = Field(default_factory=InstantonConfig)
    lineb: LinebConfig = Field(default_factory=LinebConfig)
    line_integral_tunneling: LineIntegralTunnelingConfig = Field(
        default_factory=LineIntegralTunnelingConfig
    )
    communicator: CommunicatorConfig
    process_search: ProcessSearchConfig
    prefactor: PrefactorConfig
    saddle_search: SaddleSearchConfig
    potential: PotentialConfig
    refine: RefineConfig
    kdb: KDBConfig
    dynamics: DynamicsConfig
    parrep: ParallelReplicaConfig
    hyperdyn: HyperdynamicsConfig
    recycling: RecyclingConfig
    coarse_graining: CoarseGrainingConfig
    amsel: AmselConfig = Field(default_factory=AmselConfig)
    optimizer: OptimizerConfig
    distributed_replica: DistributedReplicaConfig
    gprdimer: GPRDimerConfig
    bgsd: BGSDConfig
    artn: ARTnConfig
    ira: IRAConfig
    debug: DebugConfig
    serve: ServeConfig

    @validator("communicator")
    def check_communicator(cls, v, values):
        if v.type == "local":
            assert v.client_path is not None and v.number_of_CPUs is not None, (
                "local communicator requires client_path and number_of_CPUs"
            )
        if v.type == "cluster":
            assert (
                v.script_path is not None
                and v.name_prefix is not None
                and v.queued_jobs is not None
                and v.cancel_job is not None
                and v.submit_job is not None
            ), (
                "cluster communicator requires script_path, name_prefix, queued_jobs, cancel_job, and submit_job"
            )
        return v

    @validator("coarse_graining")
    def check_coarse_graining(cls, v, values):
        if v.superbasin_scheme == "transition_counting":
            assert v.number_of_transitions is not None, (
                "transition_counting scheme requires number_of_transitions"
            )
        if v.superbasin_scheme == "energy_level":
            assert v.energy_increment is not None, (
                "energy_level scheme requires energy_increment"
            )
        if v.use_askmc:
            assert (
                v.askmc_confidence is not None
                and v.askmc_barrier_raise_param is not None
                and v.askmc_high_barrier_def is not None
                and v.askmc_barrier_test_on is not None
                and v.askmc_connections_test_on is not None
            ), (
                "askmc requires askmc_confidence, askmc_barrier_raise_param, askmc_high_barrier_def, askmc_barrier_test_on, and askmc_connections_test_on"
            )
        return v

    @validator("process_search", always=True)
    def update_process_search(cls, v, values):
        optimizer_config = values.get("optimizer")
        if optimizer_config and v.minimization_offset is None:
            v.minimization_offset = optimizer_config.max_move
        return v
