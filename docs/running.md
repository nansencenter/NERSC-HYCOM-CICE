(submit-a-job)=
## Submit a job

The job script `srjob.sh` handles three things automatically:

- **[Atmospheric forcing generation](forcing.md#atmospheric-forcing)** — prepares ERA5
  forcing for the run period, unless `force/synoptic/<IEXPT>/` already has it
- **Stage run files** — runs `expt_preprocess.sh` to stage all files the model needs into
  the scratch directory (`expt_<EXPT_ID>/SCRATCH/`). Specifically, it:
  - Reads and validates settings from `blkdat.input` (time steps, flags, experiment number)
  - Copies the MPI partition file (`topo/partit/depth_R_T.NNNN`, where `NNNN` is the
    MPI task count) to `patch.input` in the scratch directory
  - Symlinks or copies all forcing files (atmospheric, river, kpar, relaxation
    climatologies, diffusion fields, nesting files)
  - Verifies that atmospheric forcing covers the full run period
  - Copies restart files (HYCOM and CICE) from the data directory
  - Copies the `hycom_cice` executable from `build/`
  - Writes the `limits` file with start and stop times via `hycom_limits.py`
  - Moves old output files to `KEEP/`

  It exits with a non-zero code if any required file is missing, aborting the job before
  the model starts.

:::{warning}
As all the files needed are staged into the scratch directory (`expt_<EXPT_ID>/SCRATCH/`), where the model runs, `expt_preprocess.sh` should be run for every new build or change in the files mentioned above. Otherwise, the previous versions of the files remain staged. By default, this step is handled automatically by the job script `srjob.sh`.
:::

  ::::{dropdown} Run manually

  ```bash
  cd $WORK/<CONFIGNAME>/expt_<EXPT_ID>
  ../bin/expt_preprocess.sh ${START} ${END} $INITFLG
  ```

  Use the same `START`, `END`, and `INITFLG` values as in `srjob.sh` (see the table
  below for formats). A successful run prints `No fatal errors. Ok to start model set up in ..`.

  Running `expt_preprocess.sh` manually beforehand is useful to verify that all required
  files are in place before submitting the job. If you do, comment out the
  `expt_preprocess.sh` call in `srjob.sh` to avoid staging the files twice.
  ::::

- **Job submission** — submits the model to the SLURM queue

- **Post-processing** — runs `expt_postprocess.sh` after the model finishes. It moves
  restart files, daily mean archives (`archv.*`), and CICE output from the scratch
  directory to `data/` and `data/cice/`, and writes `log/hycom.stop` with `GOODRUN` or
  `BADRUN` depending on whether the model reached a normal stop. The `data/` directory
  is then ready for analysis with the [MSCPROGS post-processing tools](mscprogs.md).

Open `srjob.sh` in a text editor and update:

| Variable | Value | Description |
|----------|-------|-------------|
| `NMPI` | `"<NMPI>"` e.g. `504` | Update NMPI if needed |
| `START` | `"YYYY-MM-DDT00:00:00"` | Run start time |
| `END` | `"YYYY-MM-DDT00:00:00"` | Run end time |
| `INITFLG` | `""`, `"--init"` or `"--init-ice"` | `"--init"` for a cold start; `""` to restart from files (see note below); `"--init-ice"` for a HYCOM restart with a CICE cold start (see [Initial conditions](forcing.md#initial-conditions)) |
| `#SBATCH --time` | `"HH:MM:SS"` | Wall-clock time limit |

> **`INITFLG="--init"` (cold start):** No restart files are needed.
> Temperature and salinity (T/S) are set directly from the climatological fields in
> `relax/` (see [Climatologies and river forcing](forcing.md#climatologies-and-river-forcing));
> velocities and sea surface height (SSH) start at zero. The model then spins up under realistic atmospheric
> forcing. The start date must be in September (the month of Arctic sea ice minimum).
> See [Initial conditions](forcing.md#initial-conditions) for details on both options.

> **`INITFLG=""` (restart from files):** HYCOM and CICE read from restart files in
> `data/` at the start date. The open boundary forcing is determined by `blkdat.input`,
> not by this flag, so three distinct scenarios share this setting:
>
> - **Continuing a spin-up** (e.g. the previous job hit the wall-time limit): leave
>   `blkdat.input` unchanged. Climatological boundaries remain active. Update `START`
>   to the date of the last restart file in `data/` and resubmit.
> - **Starting a hindcast or forecast from a spun-up state**: update `blkdat.input` to
>   GLORYS settings (`relax=0`, `nestfq=1`, `bnstfq=1`, `lbflag=2`) and stage the
>   GLORYS nesting files before submitting. See
>   [Open boundary forcing](forcing.md#open-boundary-forcing).
> - **Continuing a hindcast or forecast** (e.g. the previous job hit the wall-time
>   limit): leave `blkdat.input` unchanged. GLORYS boundaries remain active. Update
>   `START` to the date of the last restart file in `data/` and resubmit.

:::{note}
For reference when setting `#SBATCH --time`: a 1-year TP2 run with BGC on 4 Betzy nodes (504 cores) takes approximately 5–6 hours of wall time.
:::

Then submit:

```bash
cd $WORK/<CONFIGNAME>/expt_<EXPT_ID>
sbatch srjob.sh
```

Check job status with:

```bash
squeue -u $USER
```

A useful tool for generating SLURM job scripts is available at:
<https://open.pages.sigma2.no/job-script-generator/>


## Check results

When the job finishes, restart files and daily mean files are moved to the `data/` directory.
Confirm successful completion by checking the stop file:

```bash
cat $WORK/<CONFIGNAME>/expt_<EXPT_ID>/log/hycom.stop
```

The file should contain `GOODRUN`. If not, inspect the log files under `log/` for
error messages.

## Restarting after a crash

What happens to output files depends on how the run ended:

- **Model exits with an error but the SLURM job completes normally** (e.g. a model
  error or failed assertion): `expt_postprocess.sh` still runs, so restart and
  archive files are moved to `data/` and `log/hycom.stop` contains `BADRUN`.
  The restart files written before the crash are already in `data/` and can be
  used directly.

- **Job is killed by SLURM** (wall-time limit, out-of-memory, node failure, or
  `scancel`): `expt_postprocess.sh` never runs. Output files remain in `SCRATCH/`.
  Run postprocessing manually before resubmitting:

  ```bash
  cd $WORK/<CONFIGNAME>/expt_<EXPT_ID>
  ../expt_postprocess.sh
  ```

  This moves the restart and archive files written before the crash to `data/`,
  where `srjob.sh` will pick them up on the next run. If you skip this step and
  resubmit directly, `expt_preprocess.sh` will move the files to `SCRATCH/KEEP/`
  instead — they are not lost, but you will need to copy them to `data/` manually.

In both cases, update `START` in `srjob.sh` to the date of the last restart file
written, and set `INITFLG=""` (restart run).

## Cycled spin-up

`srjob_cycle.sh` runs a fixed period with GLORYS boundaries repeatedly (e.g. 1993–1997
five times). At the end of each cycle, `bin/cycle_wrap.py` shifts the restart files
valid at `CYCLE_END` back to `CYCLE_START`, so the next cycle starts from the state at
the end of the previous one. The loop itself is in `bin/cycle_spinup.sh`;
`srjob_cycle.sh` only holds the job settings.

The first cycle starts at `SPINUP_START`, which can lie inside the period (e.g. 1 September
1993). It starts HYCOM from a restart file and cold-starts CICE from `ice_initial.nc`
(`INITFLG="--init-ice"`, set automatically). Build both from GLORYS as described in
[HYCOM restart with CICE cold start](forcing.md#hycom-restart-with-cice-cold-start), and
put the restart into `data/cycle_01/` (with `--outdir data/cycle_01`, or the `$D` you get
after `export SPINUP_CYCLE=01; source EXPT.src`).

Open `srjob_cycle.sh` and update:

| Variable | Example | Description |
|----------|---------|-------------|
| `SPINUP_START` | `"1993-09-01T00:00:00"` | Start of the first cycle; may lie inside the period |
| `CYCLE_START` | `"1993-01-01T00:00:00"` | Start of cycles 2, 3, … |
| `CYCLE_END` | `"1998-01-01T00:00:00"` | End of every cycle (wrap date) |
| `NCYCLES` | `5` | Number of cycles |
| `CYCLES_PER_JOB` | `1` | Number of cycles run in one job before it resubmits itself (see [Restarting a cycled spin-up](#restarting-a-cycled-spin-up)) |
| `ATMO_FORCING` | `"era5+lw"` | Forcing option for `atmo_synoptic.sh`; `""` to never generate atmospheric forcing in the job |
| `HINDCAST_WRAP` | `1` | `1`: after the last cycle, wrap its restarts to `CYCLE_START` in `data/` for the hindcast (see [Starting the hindcast](#starting-the-hindcast)); `0` to skip |

:::{note}
A full cycle must fit within the wall-time limit (`#SBATCH --time`); raise `CYCLES_PER_JOB`
if several fit. TP2 with BGC takes 5–6 h per model year on 4 Betzy nodes, so a 5-year
cycle takes about 25–30 h.
:::

All cycles use the same atmospheric forcing. Before the first cycle, the job calls
`atmo_synoptic_ifneeded.sh` for `CYCLE_START`..`CYCLE_END` (not just
`SPINUP_START`..`CYCLE_END`, because cycles 2, 3, … start at `CYCLE_START`), so the
forcing is only generated if `force/synoptic/<IEXPT>/` does not already cover that
period. Generating several years of forcing inside the job holds all the job's nodes
for a serial task, so you may prefer to run `atmo_synoptic.sh` for
`CYCLE_START`..`CYCLE_END` beforehand (see [Atmospheric forcing](forcing.md#atmospheric-forcing)).

Before submitting, check:

- `blkdat.input` has the GLORYS nesting settings, and the GLORYS nesting files cover
  `CYCLE_START`..`CYCLE_END` (see [Open boundary forcing](forcing.md#open-boundary-forcing)).
- `D` in `EXPT.src` contains `${SPINUP_CYCLE:+/cycle_${SPINUP_CYCLE}}`, so each cycle
  writes to its own `data/cycle_NN/` directory (see
  [Configure EXPT.src](experiment-setup.md#configure-exptsrc)). The job stops if it does not.
- Both models write a restart at the end of every cycle: `rstrfq` in `blkdat.input`
  must be positive and `dump_last = .true.` in `ice_in`.

Then submit:

```bash
cd $WORK/<CONFIGNAME>/expt_<EXPT_ID>
sbatch srjob_cycle.sh
```

### Restarting a cycled spin-up

The job always continues from the latest HYCOM/CICE restart pair in the cycle data
directories, so in most cases you can simply resubmit `srjob_cycle.sh`, without
changing anything.

The resubmitted job finishes the interrupted cycle from that restart. The partial cycle
counts towards `CYCLES_PER_JOB`: with `CYCLES_PER_JOB=1` the job resubmits itself once
the interrupted cycle is done, and the next cycle starts in a new job.

If the job was killed by SLURM, run postprocessing with the number of the interrupted
cycle before resubmitting (see [Restarting after a crash](#restarting-after-a-crash)):

```bash
cd $WORK/<CONFIGNAME>/expt_<EXPT_ID>
SPINUP_CYCLE=<NN> ../bin/expt_postprocess.sh
```

### Starting the hindcast

The hindcast is a separate run in `data/`, not part of the cycles. With
`HINDCAST_WRAP=1`, after the last cycle the job wraps its restarts valid at
`CYCLE_END` (e.g. 1 January 1998 in `data/cycle_05/`) to `CYCLE_START` (1 January 1993)
in `data/`, i.e. `restart.1993_001_00_0000.[ab]` and `cice/iced.1993-01-01-00000.nc`.
If these files are already there, for example when the job is resubmitted after all
cycles are done, the wrap is skipped.

To do the wrap by hand (e.g. if `HINDCAST_WRAP=0`), run from the experiment directory:

```bash
python ../bin/cycle_wrap.py data/cycle_05 data 1998-01-01T00:00:00 1993-01-01T00:00:00 \
       --blkdat blkdat.input --ice-in ice_in
```

Then start the hindcast with [`srjob.sh`](#submit-a-job): set `START` to `CYCLE_START`
and `INITFLG=""`, leave `blkdat.input` unchanged (it already has the GLORYS boundary
settings), and stage the GLORYS nesting files for the whole hindcast period.

## Visualization

If you prefer to work with xarray for analysis and visualization, check out [xhycom](https://xhycom.readthedocs.io/en/latest/index.html).

Otherwise, sample Jupyter notebooks for plotting HYCOM output are also available in the [TP2_setup repository](https://github.com/nansencenter/TP2_setup).

These notebooks read files from `$WORK/<CONFIGNAME>/expt_<EXPT_ID>/data/`.

