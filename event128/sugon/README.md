# Experimental Earth128 build for Sugon

This recipe stages the source and optimization switches used in job
29731881. It builds the 16 × 24, 24 × 16, and 24 × 24 sweep bundles from
the same Sugon dependencies used by the Earth64 recipe.

Use the GCC 12.3 and Open MPI 4.1.5 environment in the Earth128
clean-build guide. The recipe also uses the archived
`BUILD_DEPENDENCIES.json` locations required by the Earth64 sweep builder.
Run on an allocated compute node with a fresh workspace.

```sh
python3 /path/to/CubeLFM-IGRF/event128/sugon/build.py /path/to/workspace --jobs 8
. /path/to/CubeLFM-IGRF/event128/sugon/enable_optimizations.sh
```

The staged launcher is `workspace/source/event128/run_clean.py` and its
build argument is `workspace/build`. Use the event inputs and the
192-rank launch in the clean-build guide. The original and experimental
builds should use the same MPI and numerical libraries, wind and geometry
inputs, physical CPU pool, and model-time interval.

Job 29731881 measured 192.71 s for `cb1289fb` and 106.43 s for this
candidate between 10 and 120 model seconds, a 1.811× speedup. Ionosphere
and step status records agreed. The saved fields showed small
floating-point differences documented in the performance review.
The 360-model-second comparison is queued as job 29733761.

Recipe build job 29735129 reproduced the tuned sources and linked to
the same MPI, HDF5, and MKL libraries as the benchmark. The executable
hash differs from the original build. Job 29735160 checks numerical
agreement with the archived benchmark outputs.

## Experimental startup batches

Add `--startup-batches` to the build command to include the epoch
batches for edge and face quadrature and the node-local balance path.
The build receipt records the startup patch hash. To exercise all
four paths, source `enable_optimizations.sh` and set these variables
for the candidate launch.

```sh
export CUBE_EARTH128_BATCH_EPOCHS=1
export CUBE_EARTH128_BATCH_TAPERED=1
export CUBE_EARTH128_BATCH_FACES=1
export CUBE_EARTH128_BALANCE_FACES=1
```

The component replays match their scalar or undistributed controls.
Build job 29736072 linked successfully and verified that the staged
startup source files match the component-tested snapshot byte for byte.
The full matched input and core pool benchmarks are still pending.

## One-node Earth128 build

Use `--ranks 96 --startup-batches` to build the one-node configuration.
The staged launcher uses a 4 × 2 × 2 rank grid per panel, with 32 × 24 × 24
cells per rank. It runs the same six 128 × 48 × 48 panels and event inputs
as the 192-rank layout. The matching sweep bundles are 32 × 24, 24 × 32,
and 24 × 24.

Source `enable_optimizations.sh` and enable `CUBE_EARTH128_BATCH_EPOCHS`,
`CUBE_EARTH128_BATCH_TAPERED`, and `CUBE_EARTH128_BATCH_FACES` for the
configuration timed in job 29735889. With the original baseline and
tuned candidate on the same 96 physical cores, that job measured
290.67 to 175.21 s after startup and 1,446.55 to 434.28 s end to end.
Job 29738659 measures the additional balanced and vectorized setup paths.

## Rebuild the 4.835× configuration

Use `--ranks 96 --startup-batches --tuned-flow` to stage the source for
job 29739124. Source `enable_optimizations.sh` and set the additional
switches before launching the candidate.

```sh
export CUBE_EARTH128_BATCH_EPOCHS=1 CUBE_EARTH128_BATCH_TAPERED=1
export CUBE_EARTH128_BATCH_FACES=1 CUBE_EARTH128_BALANCE_FACES=1
export CUBE_REFERENCE_TAYLOR=2 CUBE_EARTH128_PREDICTOR_HISTORY=1
export CUBE_EARTH128_HYDRO_BFIELD_OVERLAP=1 CUBE_EARTH128_PACKED_REFERENCE_ONLY=1
export CUBE_EARTH128_MI_PARALLEL_SETUP=1 CUBE_EARTH128_FACE_RECURRENCE=1
```

For that measurement, both roles used Open MPI `cm` with OFI/PSM2 and
the `ppr:12:numa` rank mapping with core binding on the same 96 physical
cores. The complete Earth128 case took 296.89 s against the baseline's
1,435.40 s. The warm window took 159.15 s against 290.57 s. The launch
uses the same event input and a 120-model-second endpoint.

## Overlapped base exchange and faster output

Add `--fast-output-flow` to the 96-rank tuned build command to stage
the candidate from job 29741075. Set `HDF5_ROOT` to the Sugon
Anaconda 2023.09 installation, which supplies the libdeflate header
and library. The build writes `encode.so` in the workspace.

To rebuild both roles, set `repo` to this checkout and `work` to an
existing absolute workspace directory.

```sh
python="$HDF5_ROOT/bin/python3"
"$python" "$repo/event128/sugon/build.py" "$work/baseline" --ranks 96 --baseline
"$python" "$repo/event128/sugon/build.py" "$work/candidate" --ranks 96 \
    --startup-batches --tuned-flow --fast-output-flow
```

Use one exclusive Slurm node and bind both runs to the same 96 physical
core IDs. Set `inputs` to the directory containing the shared `omni.h5`.
Start from a clean module environment and launch the solver from
`cb1289fb` before setting candidate switches.

```sh
launcher="$repo/event128/sugon/launch_96.sh"
CUBELFM_MPI_LAUNCH="'$launcher' ofi" \
    "$python" "$work/baseline/source/event128/run_clean.py" "$work/baseline/build" \
        "$inputs" "$work/baseline-run" --seconds 120 >"$work/baseline-model.log" 2>&1
mv "$work/baseline-model.log" "$work/baseline-run/model.log"
```

For the candidate, source `enable_optimizations.sh`, set the tuned-flow
switches above, and apply these settings.

```sh
export CUBE_EARTH128_BASE_OVERLAP=1
export CUBELFM_FAST_H5_ENCODER="$work/candidate/encode.so"
export CUBELFM_LIBDEFLATE="$HDF5_ROOT/lib/libdeflate.so"
CUBELFM_MPI_LAUNCH="'$launcher' local" \
    "$python" "$work/candidate/source/event128/run_clean.py" "$work/candidate/build" \
        "$inputs" "$work/candidate-run" --seconds 120 >"$work/candidate-model.log" 2>&1
mv "$work/candidate-model.log" "$work/candidate-run/model.log"
```

The launcher records the effective physical affinity before each rank
starts. Verify that the two runs used the same core IDs and mesh.

```sh
"$python" "$repo/earth64/linux-scale/benchmark_binding.py" "$work/candidate-run" \
    --match "$work/baseline-run" --cores 96 --grid 128 48 48
```

Job 29741075 used the same Earth128 inputs, interval, output cadence
and HDF5 filters across the pair. On 96 matched physical cores, it
measured 1,431.92 s for the baseline and 274.45 s for the candidate,
a 5.217× end-to-end speedup. The 10-to-120-model-second window took
291.84 s and 157.27 s, respectively, a 1.856× speedup.

[Earth128 clean-build guide](../CLEAN_BUILD.md) ·
[Performance review](../../PERFORMANCE_REVIEW.md)
