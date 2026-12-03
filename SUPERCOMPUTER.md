# Running CubeLFM-IGRF on the supercomputer

Submit this repository's batch scripts to the Slurm partition `hfacnormal01`. Slurm reports 128 CPUs per node across eight sockets with 16 cores each and one thread per core. The cluster reference is `/public/home/binzheng/shxi/mhd/run_opt_base/srun.sh`. It uses a hybrid allocation of 16 MPI ranks with eight OpenMP threads each. CubeLFM-IGRF's supplied jobs use one CPU and one thread per MPI rank, with Open MPI and the placement configured by each batch script.

## 128-grid event smoke test

Run these commands from the CubeLFM-IGRF checkout root. Set `raw` to the OMNI CSV and `work` to a new directory on shared scratch. The checkout and CSV must be readable on both compute nodes. Use your Slurm account if the cluster requires an explicit account.

```bash
repo="$(pwd -P)"
raw=/absolute/path/to/nasa-omni.csv
work=/absolute/path/to/shared/scratch/cubelfm-128-smoke
mkdir "$work" && sbatch --partition=hfacnormal01 --chdir="$work" \
  "$repo/event128/smoke.sbatch" "$repo" "$raw"
```

The smoke test requests two nodes with 96 ranks per node and a two-hour wall time. The job prepares inputs, builds the model, and advances 120 simulated seconds to 04:02 UT. Check `endpoint-result.json` in the work directory for the endpoint verification. To run the full 12-hour event, submit `event128/run.sbatch` with the same arguments and a fresh work directory. The full job requests a 72-hour wall time. The clean-build guide includes the OMNI download command and the compiler, MPI, HDF5, and MKL requirements. [128-grid clean-build guide](event128/CLEAN_BUILD.md)

## 64-grid reference run

Run these commands from the checkout root because the batch script uses `SLURM_SUBMIT_DIR` to locate the runner. Set `CUBELFM_IGRF_OUTPUT` to a new path whose parent already exists on shared scratch and has at least 15 GB available. The runner creates the output directory.

```bash
export CUBELFM_IGRF_OUTPUT=/absolute/path/to/shared/scratch/cubelfm-64-reference
sbatch --partition=hfacnormal01 run_reference.sbatch
```

This job requests one node, 96 ranks, and a six-hour wall time. It checks and uses the archived Sugon executable and inputs listed in [REFERENCE_RUNTIME.json](REFERENCE_RUNTIME.json). The rotating-reference optimization on this branch has a separate native macOS ARM64 build and benchmark procedure. [Earth64 rotating-reference guide](earth64/rotating-reference/README.md)

## Check a submitted job

Add `--account=YOUR_ACCOUNT` to either submission command if needed. Use `squeue -j JOB_ID` for queue status and `sacct -j JOB_ID --format=JobID,State,ExitCode,Elapsed` for the final result. Slurm writes `slurm-JOB_ID.out` in the job's working directory by default. The 64-grid runner also writes `MHD.log` and `IMMEDIATE_PROCESS_WAIT.json` under `CUBELFM_IGRF_OUTPUT`.
