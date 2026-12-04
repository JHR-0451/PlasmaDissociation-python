# PlasmaDissociation-python (fork)

Fork of [RBrook318/PlasmaDissociation-python](https://github.com/RBrook318/PlasmaDissociation-python):
Python code for simulating molecular dissociation after electron impact, with forces from Q-Chem (or PySCF).
Runs are configured with `run/inputs.json` (copied from the example `run/inputs.example.json`) and submitted
with `run/run.py`.
Original code by R. Brook; the changes in this fork are by Jonathan H Reid (University of Leeds), 2026.
This fork (branch `jhr-developments-release`) adds the optional input options below; see `CHANGES.md` for the full
list of changes.

## New releases and upgrading

`run/run.py` prints a notice when a newer release exists.

**Upgrade** (when none of your jobs are queued or running), from the folder of your copy:
```bash
python update.py
```
It stops without changing anything if you have simulation jobs in the Slurm queue or have edited the code.
`run/inputs.json` and your results are not touched. `python update.py --check` only checks. Copies older than
`v2026.12.1` do not have `update.py` yet: run `git pull` once. To see which version you have (record this with
each run): `git describe --tags`.

## Additional input options

All options below are optional and every new key has a default, so an `inputs.json` without the new keys
still runs. With the defaults the code behaves as the original, except where `CHANGES.md` says otherwise
(notably the frequency-job symmetry fix, §4, and the always-logged seed, §10). §16, §17 and §19 change
how jobs run and restart, not the results of a run that is not interrupted; with the default `max_attempts`
(5), repeats that reach the walltime on Aire/Calder are resubmitted automatically.

### `Elec_structure`: Q-Chem symmetry and spin settings

| Key | Default | Meaning |
|---|---|---|
| `Sym_ignore` | `true` | Q-Chem `sym_ignore` in the dynamics (force) calculations |
| `Unrestricted` | `true` | Unrestricted SCF in the dynamics (force) calculations |
| `Sym_tol` | `5` | Q-Chem `sym_tol` in the dynamics (force) calculations |
| `Use_integral_symmetry` | `true` | Q-Chem `symmetry` (integral symmetry) in the force and NAC calculations |
| `Opt_sym_ignore` | `true` | `sym_ignore` for the setup geometry optimisation **and** frequency job |
| `Opt_sym_tol` | `5` | `sym_tol` for the setup geometry optimisation and frequency job |
| `Opt_geom_symflag` | `true` | Q-Chem `geom_opt_symflag` for the setup geometry optimisation |

Note: the NAC (derivative-coupling) input still uses `unrestricted = true` and `sym_ignore = true`
regardless of the keys above; only `Use_integral_symmetry` is passed to it.

### `Molecule_data`: starting geometry and initial conditions

| Key | Default | Meaning |
|---|---|---|
| `Geom_flg: "NIST"` | – | New geometry source: experimental geometry from the NIST CCCBDB (needs internet access at setup) |
| `NIST_CAS` | – | Required with `"NIST"`: CAS number, e.g. `"75-73-0"` (CF4); checksum is validated |
| `NIST_charge` | `0` | Only `0` (neutral) is supported |
| `Init_cond` | `"classical"` | `"classical"`: original sampling (optimised geometry for every repeat, thermal momenta). `"wigner"`: thermal harmonic Wigner sampling of positions **and** momenta per normal mode (includes zero-point motion; each repeat gets its own displaced geometry) |
| `Seed` | none | Integer seed for the initial-condition sampling. If absent, a seed is generated and logged, so every run is reproducible |
| `Random_rotation` | `false` | `true`: each repeat (positions and momenta) is given an independent uniformly random rotation about the centre of mass |

`NIST` with `Molecule` must be a plain formula (e.g. `"CF4"`); the isomer is chosen by `NIST_CAS`.
The NIST request is validated by `run/run.py` before any folders are created or jobs submitted.

### `Propagation`: ground-state pre-equilibration (`GS_prep`)

Before the excited-state dynamics, each repeat can first be propagated on the ground state for a
random number of steps, then switched to the target state.

| Key | Default | Meaning |
|---|---|---|
| `Enabled` | `false` | Turn the pre-equilibration on |
| `Multiplicity` | required if enabled | Multiplicity used during the prep (e.g. `1` for a closed-shell ground state) |
| `Min_steps`, `Max_steps` | required if enabled | Number of prep steps N is drawn uniformly from [Min_steps, Max_steps] per repeat (Min = Max gives a fixed N) |
| `Seed` | none | Seed for drawing N (combined with the repeat number). If absent, one is generated and logged |

At the switch: the multiplicity is set back to `Molecule_data.Multiplicity`, the SCF is restarted from
scratch at the new geometry, and the clock is reset to t = 0. Prep steps are not written to the trajectory
outputs. The prep runs only for a new trajectory. If a job stops during the prep (e.g. at the walltime),
the restarted job resumes the prep from the last completed step (see "Restarts and automatic resubmission").
If `Enabled` is true, a missing `Multiplicity`, `Min_steps` or `Max_steps` stops the run with a `KeyError`.

### `HPC`: memory (Aire / Calder)

| Key | Default | Meaning |
|---|---|---|
| `setup_mem_gb` | `8` | Memory for the setup job, in GB (whole number) |
| `mem_gb` | `4` | Memory for each repeat, in GB (whole number). Larger molecules or basis sets may need more |

### `HPC`: automatic resubmission after the walltime (Aire / Calder)

| Key | Default | Meaning |
|---|---|---|
| `max_attempts` | `5` | Maximum number of runs per repeat, including the first. `1` turns resubmission off (original behaviour) |
| `walltime_margin_min` | `10` | Minutes before the walltime (`hours`) at which `main.py` is stopped so the job can resubmit itself |

### Example

`run/inputs.example.json` is a complete working example using these options (CF4 at 5000 K, NIST geometry,
Wigner sampling, ground-state prep, 10 repeats); edit it for your own runs. It sets `Opt_sym_ignore: false`
(the setting used for our CF4 Wigner + GS-prep run), not the default `true`.
Copy it to `run/inputs.json` and edit the copy: `run/inputs.json` is not tracked by git, so local run
settings are never committed.

### New output files

| File | Written by | Content |
|---|---|---|
| `code_version.txt` | `run/run.py` | Release, commit and any local code changes at the time of submission |
| `setup/seed_used.txt` | setup | `Init_cond`, seed used (from inputs or generated), `Random_rotation` |
| `setup/wigner_checks.txt` | setup (`"wigner"` only) | Expected vs sampled kinetic energy, vibrational energy and RMS displacement |
| `repetitions/rep-N/output/gs_prep.out` | each repeat (`GS_prep` only) | Seed, N, energies per prep step, the switch energy and the geometry at the switch; `# resumed after step k` marks a restart |
| `repetitions/rep-N/output/gs_prep_checkpoint.pkl` | each repeat (`GS_prep` only) | Prep state after the last completed step (for restarts) |
| `repetitions/rep-N/output/orbitals_checkpoint.pkl` | each repeat | SCF guess orbitals and amplitudes of the last trajectory step (for restarts) |
| `repetitions/rep-N/attempts.log`, `.attempt` | job script (Aire / Calder) | Start, end and exit code of each run of the repeat, and any resubmission |
| `repetitions/rep-N/f.all.attemptN` | job script (Aire / Calder) | Q-Chem output log of run N of the repeat (the current run writes `f.all`) |

## Restarts and automatic resubmission

A repeat that is stopped (walltime, node failure) can be restarted by submitting it again; it continues
from its last completed step. During the trajectory the code resumes from `output/xyz.all`,
`momenta.all`, `forces.all` and `molecule.json`, and restores the SCF guess orbitals and full-precision
amplitudes from `output/orbitals_checkpoint.pkl`, so the result is the same as an uninterrupted run.
During the ground-state prep it resumes from `output/gs_prep_checkpoint.pkl`.

On Aire and Calder this happens automatically after the walltime: the job script runs `main.py` with a
time limit `walltime_margin_min` minutes before the walltime and, if the limit is reached, resubmits only
that repeat, up to `max_attempts` runs in total. A repeat is not resubmitted if it has finished, if it has
an `ERROR` file (Q-Chem fatal error), or if `main.py` stopped for any reason other than the time limit.
Node failures stop the whole job script, so such repeats still have to be resubmitted by hand, e.g.
`sbatch --array=17 Plasma_<Runfolder>_1.sh` from the run folder.

## Setting up and running on the Leeds HPC (Aire / Calder)

These are the steps used for our runs on Calder. The environment-creation command is reconstructed:
the environment we used has exactly the package versions in `environment.yml`. Module names on Aire
have not been checked here.

1. **Clone into your home folder**, e.g. `~/PlasmaDissociation-python`. The generated job scripts call
   `code/setup.py` and `code/main.py` of the copy whose `run/run.py` you run (`CHANGES.md` §14), so
   several copies can be used side by side.
   ```bash
   git clone -b jhr-developments-release https://github.com/JHR-0451/PlasmaDissociation-python.git ~/PlasmaDissociation-python
   ```
2. **Create the conda environment `plasma`** from `environment.yml` (pinned versions, Python 3.12):
   ```bash
   module load calder/cpu && module load miniforge3/26.1.1-3    # Calder
   conda env create -f ~/PlasmaDissociation-python/environment.yml
   ```
   The `tools/` folder does not need to be copied into pyqchem for this code (an older README said so).
3. **Q-Chem:** a packed Q-Chem installation must be at `~/qchem.tar.gz`. Every job unpacks it to local
   temporary storage; the licence comes from the University of Leeds licence server (set in the job scripts).
4. **Run** from the `run/` folder, with the environment active. The job scripts do not activate it
   themselves: Slurm passes on the environment you submit from.
   ```bash
   module load calder/cpu && module load miniforge3/26.1.1-3 && conda activate plasma
   cd ~/PlasmaDissociation-python/run
   cp inputs.example.json inputs.json   # first time only
   # edit inputs.json (Runfolder, repeats, molecule and the options above)
   python run.py
   ```
   `run.py` creates the run folder in scratch (Calder: `/scratch-calder/users/<user>/<Runfolder>`) and
   submits a setup job, then an array job for the repeats that starts once the setup job has succeeded.

**Calder specifics.** `run/run.py` recognises Calder by hostname. Each Slurm job unpacks Q-Chem into its
own temporary folder (`mktemp`, removed on exit), so array tasks cannot overwrite each other's Q-Chem
installation. On both Aire and Calder the job scripts request 4 GB per repeat by default (`mem_gb`) and limit arrays to 100
concurrent tasks (`%100`). On Calder the job scripts also set `RES_OPTIONS="rotate timeout:1 attempts:1"`:
the compute nodes list an unresponsive first DNS server, which otherwise adds ~30 s to the Q-Chem licence
check at every step (`CHANGES.md` §16).
