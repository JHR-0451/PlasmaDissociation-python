# Changes in this fork (branch `jhr-developments-release`)

Changes by Jonathan H Reid (University of Leeds), 2026, to the original code by R. Brook.
Based on `RBrook318/PlasmaDissociation-python` `main` at `fbae5d8`. One entry per commit, oldest first.
All new input keys are optional and have defaults; with the defaults the code behaves as the original
except where noted below (§4 frequency-job fix, §10 seeding). §16, §17 and §19 change how jobs run and
restart (automatic resubmission is on by default), not the results of a run that is not interrupted.
See the README section "Additional input options". Old code replaced by the June and August fixes is
kept as comments.

## 1. Derivative-coupling input for more than two states (June 2026) – `code/qchem.py`
Q-Chem expects the `$derivative_coupling` block to contain one line listing all states requested by
`CIS_DER_NUMSTATE` (e.g. `1 2 3`). The previous code wrote one line per state pair, which only works for
two states. The block is now written only when `num_states > 1`.

## 2. NAC parser selects valid state pairs (August 2026) – `code/qchem.py` (`readqchemnac`)
The parser now accepts coupling blocks for any state pair (i, j) within the requested states, instead of
the pair (1, `Start_State`). `Start_State` is the initially populated state and does not determine which
coupling blocks Q-Chem prints. The parser stops after reading one value per atom.
Not yet tested: full multistate (three or more states) dynamics; `prop.py` still uses two-state coupling
terms.

## 3. Configurable Q-Chem symmetry and spin settings (October 2026) – `code/global_vars.py`, `code/qchem.py`
`Unrestricted`, `Sym_ignore`, `Sym_tol` and `Use_integral_symmetry` (new, optional, under `Elec_structure`)
replace values that were hard-coded in the force inputs. Integral symmetry is also passed to the NAC
input. This allows controlled tests of how symmetry handling affects the electronic solution.

## 4. Separate symmetry settings for the setup optimisation and frequency job (October 2026) – `code/setup.py`, `code/qchem.py`
`Opt_sym_ignore`, `Opt_sym_tol` and `Opt_geom_symflag` control the setup geometry optimisation.
`sym_ignore`/`sym_tol` are now also passed to the **frequency** job. Before this change the optimisation
used `sym_ignore = true` but the frequency job used Q-Chem's default (`false`). Q-Chem could then report
the normal modes in its own reoriented frame, and they were applied to the un-reoriented geometry. This
gives wrong initial momenta (e.g. a spurious overall rotation). Runs set up with earlier versions of the
code may be affected.

## 5. NIST geometry source (October 2026) – `code/nist_geometry.py` (new), `code/setup.py`, `run/run.py`
New `Geom_flg: "NIST"`: the starting geometry is taken from the NIST CCCBDB experimental geometry for
`NIST_CAS` (neutral molecules only), then optimised as before. `run/run.py` validates the request before
creating folders or submitting jobs.

## 6. Calder support and per-job Q-Chem folder (October 2026) – `run/run.py`
`run/run.py` recognises the Leeds Calder cluster (scratch at `/scratch-calder/users/<user>`). On Calder,
each job unpacks Q-Chem into its own `mktemp` folder, which is removed when the job ends, so concurrent
array tasks cannot collide in a shared temporary folder.

## 7. Job resources (October 2026) – `run/run.py`
Generated Slurm scripts (Aire and Calder) request `--mem=4G` (was 1G) and limit arrays to 100
concurrent tasks (`%100`).

## 8. Thermal Wigner initial conditions (November 2026) – `code/setup.py`
`Molecule_data.Init_cond: "wigner"` samples positions and momenta of each normal mode from the thermal
Wigner distribution of a harmonic oscillator at `Temp` (includes zero-point motion; `Temp = 0` gives
zero-point sampling). Each repeat starts from its own displaced geometry. Optional `Seed`. Check file
`setup/wigner_checks.txt`. `"classical"` (default) keeps the original sampling.

## 9. Ground-state pre-equilibration (November 2026) – `code/main.py`
`Propagation.GS_prep` runs each new trajectory first on the ground state (`Multiplicity`) for N steps,
N drawn per repeat from [`Min_steps`, `Max_steps`]. It then switches to the target multiplicity with a
fresh SCF and resets the clock to t = 0. Logged in `output/gs_prep.out`; the prep steps are not part of
the trajectory output. Off by default.

## 10. Follow-ups to 8 and 9 (November 2026) – `code/init.py`, `code/main.py`, `code/setup.py`
- With `GS_prep` on a new trajectory, the original step-0 excited-state SCF is skipped (its result was
  discarded by the prep anyway).
- New optional `Molecule_data.Random_rotation`: an independent uniformly random rotation of each repeat
  (positions and momenta) about the centre of mass.
- If no seed is given, one is generated and logged (`setup/seed_used.txt`, `gs_prep.out`), so runs are
  reproducible. This seeds the classical sampling too. Results are statistically equivalent to before
  but not bit-identical to an unseeded run.

## 11. Documentation
README (new input options; setting up and running on the Leeds HPC) and this file.

## 12. Example input
`run/inputs.json` now uses the new options: CF4 at 5000 K with NIST geometry, Wigner sampling and
ground-state pre-equilibration (0–400 steps), 10 repeats, fixed seeds. These are the settings of our CF4
Wigner + GS-prep run, with the run-folder name and number of repeats changed. It replaces the previous
methane example (still available in the history of `RBrook318/PlasmaDissociation-python`).

## 13. SCF retry logging (November 2026) – `code/qchem.py`, `code/main.py`
When the first SCF attempt of a step fails and the code retries (DIIS_GDM, as before), every attempt is
recorded in `output/scf_retries.out`: step, state, whether the previous step's orbitals were the guess,
error type, the Q-Chem failure reason (e.g. "SCF failed to converge") and the outcome (`attempt1_failed`,
`retry_ok`, `retry_failed_exit`). The last 80 lines of each failed Q-Chem output are kept in
`output/scf_failures/`. During ground-state pre-equilibration the same logs are written to
`output/scf_retries_groundstate.out` and `output/scf_failures_groundstate/`. The retry itself is
unchanged. A restarted repeat appends to the existing log, so entries can repeat.

## 14. `run/run.py` uses the code of its own copy (November 2026) – `run/run.py`
The generated Slurm scripts (Aire and Calder) call `setup.py` and `main.py` from the `code/` folder next
to the `run/` folder that `run.py` is in, instead of a fixed `~/PlasmaDissociation-python` path. Several
copies of the repository (e.g. a release and a development copy) can then be used side by side.

## 15. Housekeeping (November 2026)
Compiled Python caches (`__pycache__/`) are no longer tracked and are listed in `.gitignore`. Branch name
in the documentation updated to `jhr-developments-release`.

## 16. Calder job environment: DNS timeout and unbuffered output (December 2026) – `run/run.py`
The Calder compute nodes list an unresponsive first nameserver (10.0.2.3). The FlexLM licence check at the
start of every Q-Chem run makes about six DNS lookups, each of which waited the full 5 s timeout, so every
Q-Chem call took ~31 s although the calculation took < 1 s. The Calder job scripts (setup and repeats) now
set `RES_OPTIONS="rotate timeout:1 attempts:1"`, which reduces this to ~4 s per call; energies are
identical (tested on Calder, 3 runs each). Aire is unchanged (not tested there). All job scripts also set
`PYTHONUNBUFFERED=1`, so messages printed by the code reach the Slurm log even if a job is stopped.

## 17. Trajectory restart restores the SCF guess and full-precision amplitudes (December 2026) – `code/main.py`
After every trajectory step the code saves the orbitals used as the next SCF guess, whether the next step
uses them (not after atom removal), and the amplitudes (`output/orbitals_checkpoint.pkl`). On a restart
they are restored if they belong to the resume step. Before, the first step after a restart had no
previous orbitals, and the amplitudes were read back from `molecule.json` as float64 instead of
complex256, so a restarted trajectory differed from an uninterrupted one in the last digits. The resume
step is also no longer written to `xyz.all`, `momenta.all` and `forces.all` a second time.
Tested: a stub run stopped and restarted (twice mid-trajectory, once mid-prep) is bit-identical to an
uninterrupted run; on Calder the first Q-Chem job after a trajectory restart reads the saved orbitals
(`scf_guess read`) and the total energy is continuous across the restart. Not tested: a control restart
with the previous code on Calder.

## 18. Ground-state prep checkpoint (December 2026) – `code/main.py`
After every prep step the prep state is saved (`output/gs_prep_checkpoint.pkl`: molecule including
orbitals, step reached, N, seed and clock origin). If a job stops during the prep, the restarted job
resumes from the last completed step instead of starting the prep again; N and the seed are taken from the
checkpoint, not drawn again. `gs_prep.out` is cut back to the checkpoint step and marked
`# resumed after step k`. Tested on Calder (8 repeats, up to 4 resumes each): steps contiguous, no
duplicates, total energy continuous across each resume.

## 19. Automatic resubmission after the walltime (December 2026) – `run/run.py`
On Aire and Calder the repeat job script runs `main.py` under `timeout`, stopping it
`HPC.walltime_margin_min` minutes (default 10) before the walltime. If that limit is reached, only this
repeat is resubmitted, up to `HPC.max_attempts` runs in total (default 5; `1` = no resubmission). Not
resubmitted: finished repeats, repeats with an `ERROR` file, and any other exit. Each repeat keeps
`attempts.log` and `.attempt`; the Q-Chem log of each run is kept as `f.all.attemptN`. Tested on Calder:
resubmission, resume in prep and trajectory, and the stop at `max_attempts`.

## 20. Example input as a template (December 2026) – `run/inputs.example.json`, `.gitignore`, README
The example input is now `run/inputs.example.json` (with the two new `HPC` keys); copy it to
`run/inputs.json`, which is no longer tracked by git, so local run settings are not committed. README:
restart and resubmission section, new output files, and step 1 updated for §14 (any clone location works).

Note (unchanged behaviour): a new trajectory writes `Tot_timesteps` + 3 frames to `output/xyz.all`.

## 21. C–C bond labels (December 2026) – `code/setup.py` (`generate_bondarr`)
With `Geom_flg` `NIST` or `Initial`, a C=C bond could be listed twice, as `C=C` and as `C-C`. Each bond now gets
one label, triple bonds are recognised, and the C=C limit is 1.40 Å. Labels only: the dynamics are unchanged.

## 22. Release notice and upgrade command (December 2026) – `update.py`, `run/run.py`, README
`python update.py` upgrades a git clone to the latest release; `run/run.py` prints a notice when there is one.

## 23. Memory settings in `inputs.json` (December 2026) – `run/run.py`, `run/inputs.example.json`, README
The memory of the setup job and of each repeat can be set with `HPC.setup_mem_gb` (default 8) and `HPC.mem_gb`
(default 4). Without these keys the job scripts are unchanged.

## 24. Code version saved with each run (December 2026) – `run/run.py`, README
`run/run.py` writes `code_version.txt` to the run folder: the release, commit, branch and any local code changes at
the time of submission. The simulation is unchanged.

## 25. Example input renamed (December 2026) – `run/example.inputs.json`, `update.py`, README
`run/inputs.example.json` is now `run/example.inputs.json`. Copy it to `run/inputs.json` as before.
