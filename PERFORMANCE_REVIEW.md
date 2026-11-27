# CubeLFM-IGRF Optimization Plan

Updated: 27 November 2026. Current phase: local macOS and OrbStack ARM64 Linux optimization.

Run the optimization work on this Mac first. Skip the 192-rank Sugon smoke test for this phase. Use the recent Mac benchmark runs as the starting point. Use the recovered records and their profiles to select changes. Repeat a baseline only if the existing records do not support a matched comparison. Give priority to work array reuse and repeated fixed geometry calculations; test step log buffering if logging has a measurable cost.

## Next local steps

1. Record the differences between the existing native and OrbStack Earth64 source trees and this checkout. Preserve the original runs and select the maintained source path for changes.
2. Save reproducible build and run commands for both platforms. Record compiler flags, input hashes and numerical-library thread settings. Use new output directories.
3. Inspect the measured hydro, EMF and guard costs. Test one work-array or fixed-geometry change at a time. Inspect initialization separately because it dominates the short cold-start runs.
4. Compare each candidate with its own platform baseline. Preserve the native cap-solver warning policy and compare numerical fields, residuals and status records. Record accepted and rejected experiments with timings and memory use.

No supercomputer access or 192-rank run is required to complete these steps. Prepare source and build records for later Linux supercomputer tests.

## Baseline and scope

The archived 128-grid event advanced 12 hours of model time in 24.37 hours of wall-clock time across 495,712 steps. It used 192 MPI ranks and one thread per rank. Each panel had an 8 × 2 × 2 rank grid. The clean build compiled and linked, and its short test was cancelled while queued. The archived result applies to the original event build. The earlier review recorded no measured speedup for its proposed changes. The recovered Mac runs below provide baseline timings, not measured gains from these proposed changes.

[Archived event](event128/README.md) · [Case settings](event128/CASE.json) · [Clean-build status](event128/CLEAN_BUILD.md)

## Existing Mac benchmarks: 24–25 November 2026

The runs were found through Codex history and checked against the saved `benchmark.json` files in `/Users/shxi/cubelfm-mac-benchmark/`. A working native macOS build already exists. Reuse it; do not repeat the port or require the 192-rank test.

| Run | Mesh per panel; MPI ranks | Warmed-up sample | Mean / median seconds per step | Full process / initialization seconds |
|---|---|---|---|---|
| Native macOS Earth64 | 64 × 24 × 24; 6 | 249 steps, 49.94 model seconds, 5 M-I updates | 0.16245 / 0.14037 | 475.37 / 423.60 |
| OrbStack ARM64 Linux Earth64 | 64 × 24 × 24; 6 | 249 steps, 49.94 model seconds, 5 M-I updates | 0.17143 / 0.15022 | 448.12 / 396.44 |
| OrbStack ARM64 Linux reduced event | 64 × 16 × 16; 6 | 163 steps, 49.89 model seconds, 5 M-I updates | 0.13121 / 0.07062 | 224.21 / 197.43 |

[Native Earth64 summary](/Users/shxi/cubelfm-mac-benchmark/earth64/macos/run-6-ranks/benchmark.json) · [Linux Earth64 summary](/Users/shxi/cubelfm-mac-benchmark/earth64/run-6-ranks/benchmark.json) · [Reduced event summary](/Users/shxi/cubelfm-mac-benchmark/run-64x16x16/benchmark.json)

Use native Earth64 as the starting point for native Mac performance work. Its launcher uses six ranks, no MPI binding, a 1 × 1 × 1 rank grid per panel, `CUBE_SWEEP_CACHE=1` and `OMP_NUM_THREADS=1`. Its source, build and reconstructed inputs are outside this checkout. Preserve that source tree and compare its differences with this checkout before choosing where to implement a change. The launcher uses a fixed output directory; use new directories for candidate runs.

[Native launcher](/Users/shxi/cubelfm-mac-benchmark/earth64/macos/run.py) · [Native port script](/Users/shxi/cubelfm-mac-benchmark/earth64/macos/prepare.py) · [Native source tree](/Users/shxi/cubelfm-mac-benchmark/earth64/macos/source)

### Numerical limits and timing scope

Both Earth64 runs use reconstructed inputs and the v0.2.0 native LFM cap solver (100 iterations, tolerance 1e-3), not the event128 global PARDISO solver. Their output checks passed, but all 12 cap solves after initialization failed to converge within the iteration limit. Each M-I update reported up to 330 trace failures; the maximum relative residual was about 0.14523. Preserve these records as timing evidence under those conditions. The native case permits finite nonconvergence with a warning and `converged=false`; preserve that policy during performance work. Convergence repair is not a prerequisite for optimization. Require matched comparisons of fields, potential, residuals and status records, including trace failures, before accepting a change. Invalid or nonfinite inputs and mapping or communication errors remain fatal. An unchanged failure count alone does not establish numerical correctness. These timings do not establish new scientific validation.

The reduced event used SIMDe, FFTW and SuperLU in ARM64 Linux under OrbStack, with the original 192 × 97 ionosphere grid. Its maximum global M-I residual was about 0.00019013. It is a different case and backend; retain it as separate evidence. These single runs do not establish an optimization gain or a reliable native-versus-Linux speedup.

The warmed-up intervals exclude initialization and final output. Initialization dominates full-process time, so report it separately and inspect its costs as well as steady-state costs. The native cumulative phase profile records 14.89 s in EMF, 14.06 s in hydro, 11.64 s in guards and 6.46 s in M-I over the full 299 steps. Diagnostics record 0.229 s and output 0.125 s. These counters support inspecting sweep and guard work before logging changes. They are cumulative rank maxima with nested phases; do not sum them or treat them as the 249-step sample.

[Native step timings](/Users/shxi/cubelfm-mac-benchmark/earth64/macos/run-6-ranks/frame-steps.csv) · [Native phase profile](/Users/shxi/cubelfm-mac-benchmark/earth64/macos/run-6-ranks/frame-profile.csv)

Before a candidate run, record the executable and source hashes, effective compiler flags, numerical-library thread settings and input hashes from the existing build. Reuse the existing mesh, backend and launch settings for matched tests. Use the old runs for baseline context and run only the additional matched pairs and numerical checks needed for acceptance. The current Mac has an arm64 CPU, 10 logical CPUs and 32 GiB of memory.

## Current local scope and future Linux tests

There is no supercomputer access at present. Complete the current optimization work on this Mac, using native macOS for local performance tests and the existing OrbStack ARM64 Linux build for Linux build, numerical and performance checks. Keep Linux supercomputer support as a design requirement. Remote access, cluster jobs and 192-rank tests are not completion requirements for this local phase. Target-system performance remains unmeasured until access becomes available.

1. Recover the source differences and build settings from both existing local builds. Put shared optimization changes in the maintained source and regeneration path. Keep platform-specific library, SIMD and linker changes separate. Check regenerated event sources where applicable, so a rebuild retains the optimization.
2. Test portable changes first: reuse work arrays, reuse fixed geometry with checked invariants, and reduce measured packing or allocation costs. Compare baseline and candidate on native macOS. Check the same change in OrbStack with its own matched baseline and numerical backend. Do not require identical timings or bitwise results across operating systems or backends; define and check justified numerical tolerances.
3. Record each candidate revision, patch, input hashes, build commands, effective flags, library versions, launch commands and comparison results. Keep native Earth64 cap-solver evidence separate from global-solver event evidence. A change accepted locally remains a candidate for the target system.

The following steps are future work, conditional on access. Do not schedule or wait for them during the local phase.

4. When the supercomputer is available, identify its CPU architecture, compiler, MPI, numerical libraries, node layout and filesystem. Build the unchanged baseline and candidate with the same target toolchain. Run the short coupled test there, then collect target phase profiles. Use the intended production mesh and solver for final acceptance. Do not infer target costs from the six-rank Earth64 profile.
5. Run at least three alternating baseline and candidate pairs on the same allocated nodes with fixed rank placement and thread settings. Record initialization, steady-state time, full-process time and memory. Check numerical outputs, M-I status and restart continuity. Confirm gains in a longer paired run with production output and checkpoints. Check a representative smaller allocation and the intended production allocation to detect communication or memory costs that grow with rank count.
6. Use target profiles to select further work on rank placement, NUMA placement, halo exchange, collective reductions, filesystem output and the production solver backend. Measure compiler or architecture-specific changes separately. Accept a production optimization only after numerical checks pass and the target timing gain exceeds run-to-run variation. Retain a build option or omit a change on a platform where it causes a measured regression.

OrbStack can check the ARM64 Linux build and code paths. It does not reproduce the target MPI network, node memory layout, production filesystem or an x86-64 AVX2 path. Check those on the supercomputer if they apply. Select the production rank count from the intended case; use 192 ranks for the archived Earth128 layout when that is the production target.

## First experiments

### 1 Reuse sweep work arrays and fixed geometry

The clean launcher already enables the sweep cache. Record and preserve the sweep-cache setting used in the recent Mac runs. The advance still allocates face guard and directional sweep work arrays on each step. Test persistent storage with separate buffers for the current and predicted states. Inspect the hot loops for repeated fixed geometry calculations. Keep rotating IGRF and predictor data tied to their model-time inputs. Measure peak memory per rank and total process memory.

[Driver and profiles](event128/compiled/cube_lfm.f90) · [Evolution and diagnostics](event128/compiled/lfm_cube_evolution.f90) · [Clean launcher](event128/run_clean.py)

### 2 Buffer the step log and measure diagnostics

Rank zero flushes the log every step. Every rank also scans state arrays and takes part in three diagnostic MPI reductions per step. Test periodic flushes and a final flush at normal exit. A process failure can leave the last batch unwritten. If diagnostics still cost significant wall-clock time, test fewer array passes or a combined reduction. Compare all diagnostic values and keep the CFL and failure checks.

### 3 Measure local MPI costs

Use per-rank pack, transfer and unpack measurements to find communication costs and rank imbalance. Keep the selected decomposition fixed for each baseline and candidate pair. Test other valid rank counts only after the first local baseline passes the numerical checks. Measure the effect of the Mac CPU layout and MPI binding where supported. Multi-node placement and the 192-rank test are deferred.

## Further experiments and acceptance

### 4 Later global-solver tests: reuse sparse setup if M-I cost is significant

This experiment applies to the global-solver event path, not the native Earth64 cap solver. Do not replace the Earth64 solver to test it. The reference global PARDISO solve builds and sorts the sparse matrix structure, runs analysis and factorization, and releases the solver state on every call. Measure the corresponding phases separately in the selected global-solver backend, including the production Linux backend during the supercomputer phase. If analysis is significant, test reuse of the sparse structure, work arrays and symbolic analysis. Verify the matrix pattern and analysis assumptions as conductance changes. Recompute numerical factors and check the full residual, potential and wall response.

[Sparse direct solver](event128/ports/yinyang_igrf/events/20021023/global_mi/yyg/tensor_direct.inc)

### Compiler checks and output

Check the effective compiler flags for the units that use the most wall-clock time. Some profiles include Fortran bounds checks, signaling NaN initialization and floating-point traps. If a hot unit uses these options, measure their cost in a separate build and apply the numerical checks. If output dominates a test interval, measure frame writes and checkpoint writes separately. Do not change output cadence within a baseline and candidate pair.

[Compile profiles](event128/native/units.json)

## Evidence from GAMERA YinYang

On Sugon, the separate edge-normal and face primitive cache experiments reduced median step wall-clock time by 3.22% and 2.43%. The parallel legacy adapter reduced it by 6.52% with 16 MPI ranks and eight OpenMP threads per rank. These are results from another code and platform. Use them to select experiments, not to predict Mac gains.

GAMERA-YinYang rejected adjacent-k face batching, a single constrained transport parallel region and parallel state copies. A separate study rejected generic GCC interprocedural optimization after a numerical comparison failed.

[Corrected Sugon results](../GAMERA-YinYang/docs/PERFORMANCE_LINUX_TO_MAC_HANDOVER.md) · [IPO results](../GAMERA-YinYang/docs/PERFORMANCE_IPO.md)

## Benchmark and numerical checks

Use three alternating baseline and candidate pairs for each tested platform on this Mac. Compare native macOS runs with native macOS runs, and OrbStack runs with OrbStack runs. Count existing pairs when their settings and run conditions support the comparison, and run only missing pairs. For new runs, connect to power, use the same power mode and avoid competing heavy work. Allow temperature to settle between runs. Keep the input, mesh, model-time interval, numerical settings, backend, MPI layout, thread counts, and output and checkpoint cadences fixed. Select the timed interval after the baseline so that startup does not dominate steady-state measurements. Include M-I updates in that interval. Report median wall-clock time per step, model seconds per wall-clock second, run-to-run variation and peak memory. Keep full-process time separate from steady-state time.

Use per-rank phase counters to locate work and waiting. Phase maxima can come from different ranks, so keep them separate from total step wall-clock time. Record numerical tolerances before candidate tests. Compare step sizes, magnetic divergence, conservation diagnostics, M-I potential and residual, and restart continuity. Confirm the best candidate in a longer paired test that includes production output and checkpoints. Accept a change only when numerical checks pass and its timing gain exceeds run-to-run variation.

The Sugon result remains historical context. Local gains apply to the tested Mac configuration. The local phase is complete when the selected changes pass matched numerical and performance checks on native macOS and OrbStack, and their source, build instructions and results are recorded. Report gains separately for each tested configuration. Qualification on the intended production allocation is conditional future work. It is required before claiming a supercomputer gain, but does not block completion of the local phase.

[HPC handbook, sections 4 and 16](../GAMERA-YinYang/docs/kaiju_hpc_simulation_handbook.md)
