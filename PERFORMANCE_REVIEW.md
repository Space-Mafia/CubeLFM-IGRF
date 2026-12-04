# CubeLFM-IGRF Optimization Plan

Updated 30 November 2026 for the Linux server handoff. The results below cover the macOS and OrbStack ARM64 Linux experiments.

The qualified native Earth64 primitive halo build reached **1.645–1.651× real time after startup** over 219.876 model seconds. It used 133.171–133.627 wall-clock seconds, 23.233–23.689 seconds above the 2× limit. See [primitive halo receive order](#primitive-halo-receive-order). In the current trial session, the 16-row rotating magnetic reference reached **1.505–1.516×** and saved 0.73–1.68% against its fresh paired controls. It matched the archived numerical results bit for bit. The fastest run used 145.004 wall-clock seconds, 35.066 seconds above the 2× limit. See [native Earth64 2× throughput trials](#native-earth64-2-throughput-trials).

In the earlier 60-model-second benchmark, the best qualified native build reached **1.625× real time after startup**. It advanced 49.937 model seconds in a median of 30.730 wall-clock seconds across three exact-match comparisons. The matched control reached 1.224× real time. The best qualified OrbStack result is 1.334×. The native Earth64 build recipes are in `earth64/`. The benchmark inputs and run records are outside this checkout.

## Linux server handoff

Use branch `perf/earth64-rotating-reference` for the next optimization round.

| Role | Git commit or archived build |
|---|---|
| Repository source baseline | `cb1289fb4f235f9cbd9f30d24bf705780330af93`, the clean-build source commit before this optimization series. The Earth64 model source and manifest come from v0.2.0 (`bcb00abda9aeab24a0831f8afbafab15fc352980`). The benchmark port also uses the native build inventory and fixed geometry files from the clean-build source. |
| Archived numerical baseline | The local `baseline-long` run used the macOS Earth64 port built from that source base. Its executable SHA-256 is `0763d142def3e9ce4beb76dd41a2c4e3f6ecccbaf79d61992325ca317bf805fc`. The port includes platform changes, reduced M-I dimensions, and reconstructed inputs outside Git. |
| Control for the primitive halo test | `70cf7632aa0b3ea217a5da82820a44a85a85886d` adds the qualified two-block rotating reference build recipe. The paired halo controls used this evaluator. |
| Starting code for new Linux optimizations | `90a3309bd7b03f1e28b6736e38d83acfa20998b0` adds the optional primitive halo build on top of the two-block evaluator. Use this commit to pin the inherited code. Build and validate it on the server before you use it as a timing control. |

| Optimization | Measured result and status |
|---|---|
| Plane packing, BFIELD geometry reuse, ordered stencils, work-array reuse, fixed halo metadata checks, and MPI distribution of volume-cache rows | The combined OrbStack ARM64 Linux build reached a median **1.334×** against **1.167×** for its control, a **12.6%** reduction in paired wall-clock time over steps 50–299. It passed exact dense-output and checkpoint-restart checks. The build and patches are in the benchmark tree. |
| Direct reads in `HIGH` and `HIGH2` and plane-specific array layouts | The qualified native macOS build with narrow planes reached a median **1.625×** against **1.224×** in the same short window, a **24.7%** reduction in paired wall-clock time for the full set of changes. It passed exact dense-output and checkpoint-restart checks. These changes are in the native benchmark build that the optional recipes use. |
| Two-block rotating magnetic reference | Reduced the median rank reference phase by **49.81–50.18%** in the two native run orders over steps 100–1194. The full simulation took slightly longer in those pairs. It passed exact cold-start and restart checks with the sweep cache on and off. [Build recipe](earth64/rotating-reference/README.md) |
| Primitive halo direct receive | Mapped stencil donors to receive slots during setup and removed one sample copy per exchange. The paired native runs used **1.71–2.93%** less wall-clock time and reached **1.645–1.651×** over steps 100–1194. Both runs matched the archive and fresh controls bit for bit. Dense-output and restart checks also passed. [Build recipe](earth64/primitive-halo/README.md) |

The 16-row evaluator matched exactly and saved **0.73–1.68%** in the latest pairs. HYDRO loop fusion changed the numerical results and ran slower. The corrected GCC magnetic-wall trial matched exactly and took **5.39%** more wall-clock time in one pair. These experiments stay in the benchmark tree. The **2×** target remains open. [Trial results](#native-earth64-2-throughput-trials)

The two optional recipes use a native macOS ARM64 build tree. For the Linux handoff, transfer the Earth64 benchmark sources and patches, build and launch records, reconstructed inputs, and comparison scripts with the Git checkout. The absolute evidence paths in this report refer to the Mac. For the separate 192-rank 128-grid event, use the Linux x86-64 [clean-build guide](event128/CLEAN_BUILD.md).

On the Linux server, build the control and candidate with the same compiler, MPI, flags, inputs, rank placement, and thread settings. For the six-rank Earth64 benchmark, use the **64 × 24 × 24** grid per panel, one OpenMP thread per rank, and `CUBE_SWEEP_CACHE=1`. Start the measurement at step 100 and stop at step 1194. The window covers **219.876239 model seconds**. The 2× limit is **109.938120 wall-clock seconds**. Exclude startup and record it separately. Reverse the run order for a repeat. Compare numerical step records, MHD fields, M-I potential and status, and checkpoint payloads against the Linux control. Run dense-output and checkpoint-restart checks before you adopt a change. Keep changes that differ beyond roundoff for separate review. The Mac profile points to direction 1 BFIELD plane preparation and M-I wall-voltage refresh as the next work to measure on Linux.

## Local benchmark plan

1. Record the differences between the existing native and OrbStack Earth64 source trees and this checkout. Preserve the original runs and select the maintained source path for changes.
2. Save reproducible build and run commands for both platforms. Record compiler flags, input hashes and numerical-library thread settings. Use new output directories.
3. Inspect the measured hydro, EMF and guard costs. Test one work-array or fixed-geometry change at a time. Inspect initialization separately because it dominates the short cold-start runs.
4. Compare each candidate with its own platform baseline. Preserve the native cap-solver warning policy and compare numerical fields, residuals and status records. Record accepted and rejected experiments with timings and memory use.

No supercomputer access or 192-rank run is required to complete these steps. Prepare source and build records for later Linux supercomputer tests.

## Baseline and scope

The archived 128-grid event advanced 12 hours of model time in 24.37 hours of wall-clock time across 495,712 steps. It used 192 MPI ranks and one thread per rank. Each panel had an 8 × 2 × 2 rank grid. The clean build compiled and linked, and its short test was cancelled while queued. The archived result applies to the original event build. The earlier review recorded no measured speedup for its proposed changes. The recovered Mac runs below provide baseline timings, not measured gains from these proposed changes.

[Archived event](event128/README.md) · [Case settings](event128/CASE.json) · [Clean-build status](event128/CLEAN_BUILD.md)

### Earth128 Sugon baseline

The fresh benchmark uses the six-panel 128 × 48 × 48 event, global
PARDISO coupling, and 192 physical cores with one MPI rank per core. Each
panel uses an 8 × 2 × 2 rank grid. The baseline is `cb1289fb`. The two
baseline runs used different node pairs. Each candidate is compared with
the baseline run on its own physical core pool.

| Baseline run | Steps 100–1257 wall time | Full process |
|---|---:|---:|
| Job 29731194, nodes 72 and 213 | 193.24 s | 805.72 s |
| Job 29731195, nodes 247 and 269 | 189.64 s | 822.76 s |

Both runs advanced from 9.552914 to 120 model seconds in the timed
window. All 1,258 numerical step records and 13 ionosphere records
matched after excluding timer columns. On nodes 72 and 213, the
rank-maximum warm counters were 45.77 s for the rotating reference,
28.78 s for BFIELD sweeps, and 20.10 s for corotation. The phase
counters overlap and can peak on different ranks.

Job 29731194 also ran working-branch tip `90ef0d2` on the same
192 physical core IDs. The two revisions built byte-identical Earth128
executables. The tip used 192.42 s in the timed window versus 193.24 s
for `cb1289fb`, a 1.004× ratio. Full process times were 805.74 and
805.72 s. The numerical series and all 990 HDF5 datasets in the grid,
frames, and checkpoint matched exactly.

Job 29731195 combined four-owner rotation work with AVX2 face
preparation. The same-pool timed window went from 189.64 to 171.22 s,
a 1.108× speedup. Full process time went from 822.76 to 786.89 s.
Both numerical series and all 990 HDF5 datasets matched exactly.
The rank maxima for on-demand corotation and magnetic wall work fell
from 19.87 and 11.06 s to 0.38 and 1.25 s. The new rotation worker
phase reached 8.47 s, and the CFL phase rose from 3.44 to 10.37 s.
The rotating-reference counter stayed near 46 s. These overlapping
counters show why removing the serial boundary computation produced
a smaller whole-model gain.

Job 29731196 combined Taylor reference evaluation with the rotation
and SIMD face changes. Over 10–120 model seconds on the same 192 cores,
the baseline took 191.03 s and the candidate took 196.62 s, a 0.972×
ratio. The rank-maximum audit counter including MPI waits grew from
9.82 to 55.33 s. Guard, HYDRO and EMF counters fell. Ionosphere
iterations, convergence, and trace-failure records matched. The largest
peak-normalized differences were 6.27 × 10⁻⁸ in saved FP32 primitives,
4.74 × 10⁻¹¹ in saved CT flux, and 4.01 × 10⁻¹⁰ in FP64 checkpoint
state. The maximum global potential difference was 7.73 × 10⁻⁸ V.

Job 29731739 tested a degree-five magnetic-wall flux series over all
368,640 wall points on the 24 Earth128 inner tiles. It used the event
geometry and compared with the prepared flux at 51 epochs. On one core,
calibration took 2.14 s, direct evaluation took 9.01 s, and fitted
evaluation took 0.056 s. The worst tile-normalized difference was
3.63 × 10⁻¹⁵. The solver candidate uses local evaluation to bypass the
wall exchange after the original startup checks.

Job 29731772 replayed the Earth128 quadrature scatter for 16 × 24 × 24
tiles. The single-pass kernel wrote the full quadrature, the pressure
correction, and the directional sweep planes from the same input bank.
All 582,561 output words matched. On one physical core, median
component time fell from 0.904 to 0.179 s over 600 refreshes.

Job 29731649 screened ordered AVX2 primitive interpolation and direct
receive buffers over all 2,752,512 Earth128 halo target cells. The
bounded and unbounded results matched the scalar route word for word.
The rank-maximum samples overlapped. The captured donor counts show
that assigning panels 0, 2, and 4 to one node and the remaining panels
to the other reduces cross-node primitive payload from 57,987,072 to
43,490,304 bytes per exchange, a 25% reduction. Job 29731811 tested the
placement on the same 192 physical cores with alternating runs.
Every placement trial matched the scalar numerical oracle and reused the
same core IDs. The adjacent-panel placement increased median elapsed
time from 1.037 to 1.101 s for the scalar route and from 0.988 to 1.053 s
for the ordered route. The timing suite retains the default placement.

Job 29738437 compares the default panels with a radial placement
that groups tile indices 0, 1, 6, and 7 of every panel on one node
and indices 2 through 5 on the other. The captured primitive routes
put 28,053,504 bytes per exchange across nodes under this assignment,
down from 57,987,072. Directed cross-node peer pairs fall from
1,408 to 768 and the largest send volume per rank falls from
475,904 to 292,224 bytes. The sums of archived rotating-reference
rank times assigned to the two nodes differ by 7.1% of their mean.
The replay alternated layouts on the same physical core IDs and
matched the scalar oracle across all 2,752,512 targets. Median
ordered-route elapsed time fell from 1.000 to 0.926 s.
[Placement model](/public/home/binzheng/runs/cubelfm-earth128-radial-placement-miwrLu/placement-model.json)

Job 29731833 replayed the three native geometry operators across all
eight radial tile positions on the Earth128 mesh. Every CT flux,
recovered field, CFL timestep, and CFL diagnostic word matched its
original operator. Median same-core component times fell from
3.370 to 0.878 s for direct CT, 5.516 to 4.027 s for cached field
recovery, and 2.388 to 1.831 s for direct CFL.

### Matched Earth128 optimization results

Each row compares the same input files and 192 physical core IDs within
one allocation. The exact compact-sweep pair uses steps 100–1257. The
other rows use 10–120 model seconds so the timed interval stays fixed
when floating-point changes shift intermediate step times.

| Job | Cumulative changes | Baseline | Candidate | Speedup |
|---|---|---:|---:|---:|
| 29731204 | Distributed rotation, SIMD faces and compact sweeps | 193.38 s | 157.53 s | 1.228× |
| 29731604 | Combined sweep, Taylor and fitted corotation changes | 184.42 s | 131.91 s | 1.398× |
| 29731604 | Added plane packing and persistent staggered guards | 184.42 s | 125.98 s | 1.464× |
| 29731793 | Added local magnetic-wall flux and single-pass reference scatter | 188.05 s | 121.61 s | 1.546× |
| 29731881 | Added direct owner transfers, ordered halos, and native geometry changes | 192.71 s | 106.43 s | 1.811× |

The compact-sweep pair matched all 990 HDF5 datasets and both
numerical series exactly. The fastest candidate matched all discrete
step and ionosphere records. Its peak-normalized differences reached
4.52 × 10⁻⁸ in saved FP32 primitives, 4.74 × 10⁻¹¹ in CT flux and
2.42 × 10⁻¹⁰ in FP64 checkpoint fields. The maximum global potential
difference was 9.58 × 10⁻⁸ V. The final global residual was
1.14030 × 10⁻⁴ for the baseline and 1.12337 × 10⁻⁴ for the candidate.

For job 29731881 the full cold-start process took 816.56 s for the
baseline and 711.62 s for the candidate. The candidate's warm rank-max
counters reached 53.24 s for guards, 42.78 s for HYDRO and 17.43 s for
EMF. These counters overlap. The 5× warm target on this pool is
38.54 s, a further 67.88 s reduction from the best measured candidate.
For the same 120-model-second run, a 5× end-to-end speedup requires
163.31 s total. The candidate spent 43.80 s outside its setup and
warm window. At the warm target and with that remainder held fixed,
setup would need to fall from 561.39 s to about 80.97 s. Report the
warm and end-to-end ratios separately. Measure a fresh startup for
the cold-start ratio and report reusable startup cache timings with
their capture cost.

The per-rank counters from steps 100–1257 in job 29731881 show where
the guard time remains. Summing base primitives, predictor primitives,
face guards, rotating reference, and rotation-worker refresh on each
rank before taking the maximum gives 80.97 s for the baseline and
49.25 s for the candidate. Candidate radial tiles 1 and 2 spend a
median 22.91–23.49 s in the rotating reference. Tiles 6 and 7 spend
15.40–15.76 s in face guards. In a subtraction model that freezes all
other measured counters, removing all predictor primitive time alone
leaves 41.92 s as the maximum across ranks for these subphases.
Removing both primitive counters leaves 31.90 s. Removing just the
rotating reference leaves 34.98 s. These are guard-subphase budgets
over the sampled steps. They include waits and do not predict the
whole timestep. The 38.54 s warm goal requires HYDRO work to shrink
along with the guard paths, so measure the combined halo changes
and the HYDRO sweep and exchange profile separately.

The archived fastest run spent 14.82 s between its final step
timestamp and the final profile timestamp. That interval includes
the endpoint frame and checkpoint writes. On one physical core,
replay 29738281 reduced median checkpoint publication time from
6.72 s with gzip level 4 to 6.21 s with level 1 over three runs per
setting. All restored native checkpoint members matched by SHA-256.
The file grew from 184,254,742 to 186,039,908 bytes (0.97%). The
0.51 s saving is for checkpoint publication in the replay.
[Replay results](/public/home/binzheng/runs/cubelfm-earth128-checkpoint-compression-A7YxjA/slurm-29738281.out)

Replay 29740999 used libdeflate to write the same shuffled DEFLATE
chunks and Fletcher32 checksums from the verified 96-core checkpoint.
The standard HDF5 reader restored all eight native files byte for
byte on every pass. Across three alternating passes per codec on one
bound core, median publication time fell from 8.159 to 3.711 s.
The output size fell from 184,100,042 to 183,795,409 bytes. Replay
29741010 matched all 496 datasets in the initial grid and both saved
frames, including partial chunks and the ionosphere data. Median
publication time for those three files fell from 8.328 to 6.066 s.
Job 29741075 uses the encoder in the full 96-core simulation and
compares it with the original baseline on the same physical cores.
It keeps the same output cadence, HDF5 filters, and checkpoint format.
The completed pair used the same 96 bound physical cores on
`node309`, with rank-for-rank matching CPU bindings. Both roles had
the same four input hashes and reached 120 model seconds in 1,257
steps on six 128 × 48 × 48 panels.

| Job 29741075 | Baseline `cb1289fb` | Tuned candidate based on `90ef0d2` | Speedup |
|---|---:|---:|---:|
| Setup | 1,087.03 s | 86.22 s | 12.61× |
| Warm, from 10 to 120 model seconds | 291.84 s | 157.27 s | 1.856× |
| End to end, from launch to exit | 1,431.92 s | 274.45 s | **5.217×** |

The 5× end-to-end threshold was 286.38 s, 11.94 s above the
candidate time. All discrete step and ionosphere fields matched.
Peak-normalized differences reached 4.52 × 10⁻⁸ in saved primitives,
6.84 × 10⁻¹² in CT flux, and 2.64 × 10⁻¹⁰ in checkpoint fields. The
largest global potential difference was 8.08 × 10⁻⁸ V. A separate-session
audit against the archived baseline on the same cores gave 5.230×
end to end and 1.848× warm.

The recorded I/O time was 12.31 s in the faster-output run and
17.47 s in the archived tuned run on `node309`. Their launch-to-exit
times differed by 22.44 s, including a 14.78 s difference between
the final profile record and process exit. The alternating replays
isolate the cost of the codec.

Against the previously verified candidate on the same core
IDs, all compared numerical metrics were identical. Job 29741798
compared the files with the same HYDRO-overlap executable using the
original encoder. All 504 datasets and their attributes matched byte
for byte after decoding, along with their filter and chunk settings.
Restoration produced identical SHA-256 hashes for all eight native
checkpoint files. Job 29741805 checks that a run resumed from the
fast-encoded checkpoint produces the same continuation as the
uninterrupted run on the same physical core IDs. Build job 29741801
compiled the repository recipe. Its source comparison stopped on
Python bytecode generated by the integrity job. The follow-up check
excluded those files and verified byte-identical staged sources and
encoder, plus the expected solver symbols.
Build job 29741854 rebuilt both the baseline and the candidate
from the repository recipes. Both staged source trees matched
the timed builds byte for byte, as did the candidate encoder.
[Checkpoint encoder replay](/public/home/binzheng/runs/cubelfm-earth128-checkpoint-deflate-kfB7Uc/result.json)
[Matched benchmark comparison](/public/home/binzheng/runs/cubelfm-earth128-96-fast-output-wZsT7t/pair/comparison.json)
[Separate-session audit](/public/home/binzheng/runs/cubelfm-earth128-96-fast-output-wZsT7t/archived-baseline-audit-R2OwIB/comparison.json)
[Full-run output integrity](/public/home/binzheng/runs/cubelfm-earth128-fast-output-integrity-qwFWFN/result.json)
[Recipe verification](/public/home/binzheng/runs/cubelfm-earth128-96-fast-output-recipe-UJmiOE/verification.txt)
[Paired recipe build](/public/home/binzheng/runs/cubelfm-earth128-fast-pair-recipe-sPSXlb/slurm-29741854.out)

Replay 29741259 widened libdeflate chunks to at most 256 KiB, with
contiguous inner rows. All 496 datasets and their attributes matched.
Median publication time for the initial grid and both frames fell
from 5.894 to 4.919 s, and the combined size fell from 161,565,709
to 152,835,011 bytes.
[Chunk geometry replay](/public/home/binzheng/runs/cubelfm-earth128-frame-chunk-shape-Qe4qYq/slurm-29741259.out)

Job 29737377 tests computing the CT face audit correction directly
from the received shared faces. It removes the full flux-array copy
and difference on ordinary steps while retaining the finite-value
check and failure diagnostics. The pair checks the correction bit
for bit against the original audit on sampled steps and compares
the saved Earth128 outputs on the same 192 physical cores.

Job 29733761 repeats the fastest pair in reverse run order through
360 model seconds. The comparison verifies the physical core IDs and
recorded 596.16 to 344.78 s warm (1.729×) and 1,210.80 to 967.68 s
end to end (1.251×) on nodes `node383` and `node384`, with matching
discrete step and ionosphere fields. For this repeat, the combined
comparison, and the one-node pair, it also verifies each launch
receipt against its executable and the shared case input hashes.
If the step counts differ, it
still compares the final frames and checkpoints at 360 model seconds
and flags the step difference in the qualification result.

### Retesting Earth64 optimizations on Earth128

The 96-core Earth64 layout uses 16 × 12 × 12 cells per rank. The
192-core Earth128 layout uses 16 × 24 × 24, so each rank processes
four times as many interior cells. A change that removes a
volume-sized temporary can save more memory traffic per rank.
Different MPI exchange and wait times can also change how much of
that saving reaches the whole timestep.

The fused HYDRO flux-divergence and primitive update is an example.
On Earth64 it reduced the isolated 800-update median from 93.77 ms
to 29.11 ms. The full paired run took 34.93 s with the optimized
control and 34.80 s with fusion, with exact numerical agreement.
Replay 29736241 tests the same fused kernel on the 16 × 24 × 24
and 32 × 24 × 24 Earth128 tiles with the production padded volumes.
Both shapes matched all output words. Cache-resident kernel timing
improved 5.11× on both shapes. With a separate 64 MiB memory pass
between divergence and the primitive update, the gains fell to
1.70× and 1.41×, saving 0.54 ms and 0.72 ms per update. The memory
pass was outside the kernel timing. These are one-core replay
figures. Job 29736933 measures the fused update against the tuned
Earth128 control in the same executable on the same 192 physical
cores. The candidate compares the update word for word on early
and power-of-two steps and checks all saved outputs against the
control.
Job 29735188 measures divergence, native sweeps, and MPI exchanges
individually on Earth128. Its report groups the counters by radial
tile and sums phases within each rank before finding the slowest
rank. Exchange timings include peer waits. These measurements help
establish whether fusion targets a
significant share of the timestep. Any timing test of fusion should
use the same tuned control, Earth128 inputs, and physical core IDs
within the pair.

The fastest Earth128 run's guard profile records median cumulative
primitive halo counters of 1.79 s for packing, 9.41 s for exchange,
and 6.10 s for interpolation through step 1257. Exchange time
includes waits for peers. Trial 29735223 tests keeping the two most
recent base-time donor buffers and reconstructing the predictor at
the receiver. This removes the predictor exchange on consecutive
steps after the history is populated. Restart invalidates the cache.
The trial compares reconstructed and communicated donor words at
early and power-of-two steps, then compares the complete saved
outputs on the same 192 physical core IDs.

Restart job 29735387 runs the predictor-cache build continuously
through 40 model seconds and restores from the first natural
checkpoint crossing after 20 seconds. Both runs use the same
Earth128 inputs, ten-second frame cadence, and 192 physical core
IDs. The check requires all ranks to rebuild their donor history
and compares the post-restart numerical series, frames, and final
checkpoint word for word.

Rank-level counters from the same run cover steps 100–1257
(9.553–120 model seconds). The optimized rotating reference reached
23.97 s on a tile starting at radial index 32. Its median was 23.49 s
at radial index 16 and 9.29 s at index 96. The face-guard counter
peaked at 19.52 s on an index-96 tile, with a 15.76 s median at that
index. These counters include any waits within their respective
phases. Trial 29735308 posts the current-state primitive halo before
evaluating the rotating reference and completes it immediately
afterward. It uses the same nonblocking MPI transfers and donor
interpolation as the control. The pair checks for use on all 192 ranks,
the same physical core IDs, and exact saved numerical outputs.

An ideal redistribution model for these counters averages the measured
rotating-reference time across the 48 ranks on each physical socket.
With fixed work and zero transfer cost, the highest socket average is
18.42 s, compared with the observed rank maximum of 23.97 s. Reaching
these averages would move work equivalent to about 23 full rank
workloads between ranks on the same socket, summed over all four
sockets. This estimates a phase limit.
The warm timing benefit also depends on communication and on whether
the reference work is already hidden by halo exchange.

The combined trial, 29735410, overlaps the current-state exchange
with reference evaluation and later reconstructs predictor donors
from the completed exchange. The implementation waits for MPI
before rotating the receive buffers into donor history. The matched
pair starts after both individual trials pass their numerical checks
and measures the combined change against the tuned control.

Trial 29735337 ports Earth64's mixed-precision Taylor storage to
Earth128. It stores powers four through six as FP32, converts them
back to FP64 for evaluation, and keeps the lower four powers in FP64.
The same binary runs the FP64 control and mixed-storage candidate
on identical Earth128 inputs and physical core IDs. The solver checks
the rotating reference against the harmonic sum at sampled steps.
The comparison reports numerical differences in saved states, CT
flux, and ionosphere results, and checks discrete records for equality.

The Earth128 timestep calls directional HYDRO with a zero timestep
argument and uses the face fluxes to compute divergence after ownership
reconciliation. It discards the directional accumulator. Fixture
29735363 skipped the two accumulator loops after the face fluxes
were computed. All 1,056,768 flux and accumulator words matched for
each timestep setting, across all three plane shapes. On the same
physical core on node71, zero-timestep medians were 0.800→0.803 s
for 16 × 24, 0.740→0.761 s for 24 × 16, and 1.246→1.224 s for
24 × 24. The inconsistent timing gains keep this change out of the
full Earth128 candidate.

Trial 29735766 overlaps both rounds of the HYDRO face-flux exchange
with BFIELD. It sends local fluxes before the BFIELD sweeps, posts
the reconciled replies after the first direction, and installs them
before the primitive update. The candidate checks the whole flux
volume against the blocking route on the first step. The matched
pair uses identical Earth128 inputs and 192 physical core IDs and
compares saved outputs exactly.

One-node replay 29735806 used the full Earth128 grid, a 4 × 1 × 1
rank grid per panel and 24 distinct physical cores. It interleaved
a global reduction and an edge exchange with the two flux-message
rounds on separate communicators. All 182,552,832 flux words,
22,819,104 edge words, and the reduction results matched the
blocking order exactly.

### Earth128 cold-start harmonic evaluation

Reference initialization evaluates the planetary field and vector
potential at 21 rotation phases. Build and fixture job 29735271
tests computing the fixed Legendre recurrence coefficients once
per configuration and each longitude's sine and cosine once per
harmonic order and field evaluation. The candidate keeps the
original summation order and uses the same taper and coefficients.
The fixture matched all 96,768 field and potential words for both
taper and field options over all 21 phases. For the uncut full field,
the median of four alternating-order samples on one bound core
fell from 0.312611 to 0.160104 s, or 1.953× for this operation.
Job 29735272 measures setup, warm elapsed time and full process
time with the same Earth128 inputs and physical core IDs.

Fixture 29735456 shared the spatial terms of the harmonic evaluation
across all 21 epochs for a point and matched all 96,768 words in both
the scalar and batch modes. Reusing radial powers, Legendre values,
and Cartesian projection terms reduced the median on one bound core
from 0.151711 to 0.072349 s compared with the candidate from job
29735271. Job 29735494 tests this in startup quadrature for uncut
induction edges. Both launches use the same executable, inputs, and
192 physical core IDs. The batch checks its edge-integral words
against the scalar calculation on each rank with eligible edges.

Job 29735525 extends the epoch batch to tapered edge quadrature.
It preserves the physical curl correction in the taper region and
compares the batched line integral and all three field components
with scalar GINT at all 21 epochs on each rank. Its matched pair
keeps the uncut-edge batch enabled in both launches to measure
the incremental startup and memory effects of the tapered batch.

Job 29735555 applies epoch batching to the 144-point startup face
quadrature and pressure correction. The two paths retain their
original coordinate arithmetic and reuse a field evaluation only
when the resulting point coordinates match bit for bit. On a
12-face-per-rank sample from the archived grid, 320,879 of 331,776
quadrature points matched this way. Each rank checks one face against
scalar quadrature at all 21 epochs. Both launches keep the edge
batches enabled and use the same Earth128 inputs and physical core IDs.
One-core replay 29735618 used 288 archived faces from all six panels
and eight radial tile positions. All 66,528 output words matched the
original scalar G2INT and pressure correction. Across four alternating
orders on the same core, median quadrature time fell from 3.936876 s
to 0.607203 s, a 6.484× speedup for the replayed operation.

Job 29735639 compares the tuned build with all three startup batches
enabled directly against `cb1289fb` in reverse run order. The pair
uses identical Earth128 inputs and 192 physical core IDs and reports
setup time, warm time, and total time through 120 model seconds.

The archived mesh has 2,392,512 of 5,566,464 face instances whose
vertex bounding boxes lie entirely outside the magnetic taper.
The three innermost radial tile positions have no such faces, so
skipping zero field work alone leaves the maximum at 28,992 faces per
rank. Distributing the remaining work within each node would reduce
the ideal maximum to about 16,914 faces per rank under a uniform
per-face cost assumption. Returning the computed coefficients would
move about 2.33 GB during setup across both nodes, with no cross-node
transfers in that model. Replay 29735657 checks the zero shortcut
against scalar and batched quadrature on the archived face sample.
Skipping 127 of 288 test faces matched all 66,528 output words and
reduced the one-core median from 0.556454 to 0.307042 s over six
alternating-order passes. The shortcut needs load redistribution to
reduce work on the innermost ranks.

The node-local balance candidate sends active face geometry to worker
ranks and returns the resulting coefficient blocks in the original
owner order. It keeps ownership and subsequent reference evolution
unchanged. Replay 29735698 checks that the control and redistributed
paths match on archived faces, including ranks with no active faces.
On eight physical cores, all 37,191 output words matched. The peak
rank workload fell from 55 to 21 faces, and median rank-maximum time
including transfers fell from 0.121827 to 0.046639 s.
Earth128 pair 29735705 waits for that replay and the local face-batch
comparison, then measures setup and verifies saved outputs on the same
192 physical core IDs.

### Combined startup and timestep comparison

Job 29736213 compares the experimental combined build directly with
`cb1289fb`. The candidate includes node-local startup face balance,
primitive halo overlap, predictor donor reuse, and HYDRO flux overlap
with BFIELD. The pair waits for the independent numerical comparisons
and checks that every path runs on the intended ranks. It records warm
and full process times through 120 model seconds with identical inputs
and a matched 192-core physical pool.

### One-node Earth128 comparison

Job 29735889 uses the same six 128 × 48 × 48 panels and event inputs
on one node, with a 4 × 2 × 2 rank grid per panel. Both launches
use the same 96 physical core IDs. A local baseline port allows
the 96-rank layout and updates the rank-dependent launcher and
output checks. The candidate includes the three startup batches and
adds the 32 × 24 and 24 × 32 sweep bundles for the larger local
tile. Fixture 29735890 checks the new sweep shapes against the
original kernel. The 32 × 24 shape matched all 638,640 output words,
and the 24 × 32 shape matched all 641,712. The one-node comparison
has its own baseline timing.

The baseline launch on `node315` recorded 96 distinct physical
cores and reported the requested 32 × 24 × 24 local tile. Its first
profile row records 1,096.46 s of setup, including 2.16 s of M-I
setup. Joining each pair of archived 192-rank tiles along the radial
axis reproduced the initial 96-rank output bit for bit across
5,940,000 grid coordinates, 14,155,776 primitive words, and 5,940,000
CT flux words. The duplicate radial interface coordinates and normal
CT fluxes matched before joining. Slurm completed the matched pair
on `node315` with the same 96 physical core IDs, identical case input
hashes, and matching process receipts. Both runs reached 120 model
seconds in 1,257 steps and matched all discrete step and ionosphere
records. The initial and final frames, grid, and checkpoint passed
structural comparison. Peak-normalized differences reached
6.27 × 10⁻⁸ for saved primitives and 2.90 × 10⁻¹⁰ for checkpoint
fields. The maximum potential difference was 7.73 × 10⁻⁸ V. The
final global residual was 9.64521 × 10⁻⁵ for the baseline and
1.17310 × 10⁻⁴ for the candidate.
[One-node baseline profile](/public/home/binzheng/runs/cubelfm-earth128-one-node-PTJnrV/pair/baseline/frame-profile.csv)

| Time on the same 96 physical cores | Baseline | Candidate | Speedup |
|---|---:|---:|---:|
| Setup | 1,096.46 s | 212.10 s | 5.170× |
| Warm, from 10 to 120 model seconds | 290.67 s | 175.21 s | 1.659× |
| End to end, from launch to exit | 1,446.55 s | 434.28 s | 3.331× |

The setup reduction accounts for 884.36 of the 1,012.27 seconds saved
end to end. The three startup batch paths ran, with tapered edge and
face bit checks on all 96 ranks. The warmed candidate rank-max
counters reached 86.75 s for guards, 63.35 s for HYDRO, and 27.14 s
for EMF. On this pool, 5× requires 58.13 s warm and 289.31 s end to
end. The candidate spent 46.97 s outside setup and the warm window.
If the warm target is met and that remainder holds steady, setup
must fall to 184.21 s or less to reach 5× end to end.
[One-node comparison](/public/home/binzheng/runs/cubelfm-earth128-one-node-PTJnrV/pair/comparison.json)

Follow-up pair 29738659 adds node-local face balancing and vector
static face and edge quadrature to the verified 96-rank stack.
It reuses the baseline executable and runs the candidate first,
with both roles bound to the same physical cores. Build 29738658
compiled and linked those changes on the tested 96-rank configuration.
The pair checks numerical and status records through 120 model seconds and
checks that all 96 ranks ran the face balance path.
The candidate finished on `node250` in 370.56 s, with 141.31 s of
setup and 175.34 s from 10 to 120 model seconds. All 96 ranks reported
face balancing. The highest owned count was 57,408, while the worker
counts were 32,729 or 32,730 on every rank. The longest balance timer,
including transfers, was 65.03 s. The baseline finished setup in
1,089.05 s. The completed pair on `node250` used identical physical
core IDs and shared inputs. It measured 291.06 to 175.34 s warm
(1.660×) and 1,434.00 to 370.56 s end to end (3.870×). Setup improved
7.71×. All discrete step and ionosphere fields matched.
An exact output comparison against the previously verified 96-rank
candidate matched all 504 HDF5 datasets, 1,258 step rows, and 13
ionosphere rows after excluding timers and the checkpoint fingerprint.

Job 29738731 profiles the same 96-rank startup stack through one model
second. It checks phase coverage on every rank and separates static
quadrature, balanced rotating faces, edge quadrature, MPI recovery,
coefficient transforms, and bank setup. The job completed with all
96 ranks reporting. The longest setup rank took 135.72 s. Rotating
reference reached 97.37 s, including 66.71 s for balanced face work.
Tapered edge work reached 15.14 s and uncut edge work 9.29 s.
The static quadrature phase reached 16.64 s and ionosphere setup
18.00 s. These are phase maxima and may occur on different ranks.
The first build stopped at the input manifest because its
baseline-source link was missing. Build 29738730 supplied the link
and completed successfully.
[96-rank startup phase report](/public/home/binzheng/runs/cubelfm-earth128-96-startup-profile-ZaghU6/startup-phases.json)

The ionosphere sampler originally builds all 49,152 interpolation
targets on rank zero. The distributed candidate assigns contiguous
target ranges to ranks and gathers donor indices and weights in the
original order. It also replaces the wall vertex's linear key search
with direct indexing while preserving the first-seen vertex order
and duplicate coordinate check. Replay 29739013 alternates the two
paths on the same 12 physical cores. All 5,308,416 donor indices,
1,327,104 weights, and 55,884 wall map and coordinate words matched.
Across four alternating-order passes, median sampler time including
the gather fell from 16.352 to 1.454 s. Median wall map setup fell
from 0.126 to 0.017 s. Build 29738999 compiled and linked the change.
Job 29739000 compares both paths using the same 96-core Earth128
case and checks exact numerical outputs through 120 model seconds.
[Ionosphere sampler replay](/public/home/binzheng/runs/cubelfm-earth128-mi-setup-replay-mnF46A/slurm-29739013.out)

Over steps 100–1257 of the completed 96-core pair, the candidate's
rotating reference reached 44.07 s on one rank. Its median at the
innermost radial tile was 40.53 s. The median sum of the base and
predictor primitive guard calls was 22.72 s across ranks. Job
29738743 tests computing two adjacent Taylor epochs in one coefficient
pass using the same executable and startup path. The cached result
requires a matching step and exact model-time word. At the Taylor
window boundaries the solver uses single-epoch evaluation. It swaps
the cached arrays into the current calculation without copying their
contents, checks sampled outputs against the single-epoch path, and
checks both runs' saved numerical outputs for exact equality on the
same 96 physical core IDs. Build 29738740 compiled and linked the
pair path. A generated bank with an inactive block and a partial
vector tail matched 96,712 words against the single-epoch path over
627 pairs and two single epochs from the archived model-time series.

Combined pair 29738778 adds predictor donor reuse and HYDRO/BFIELD
exchange overlap to the paired-Taylor and startup stack. Both roles
advance the same 96-rank Earth128 case on the same physical cores,
with the original baseline port running second. The candidate checks
blocking and overlapped flux words on every rank, exercises predictor
donor reuse, and checks saved outputs and discrete records. Its
baseline gives a direct end-to-end comparison for the 5× target.

Pair 29739124 adds the face recurrence, distributed ionosphere setup,
and packed-only HYDRO reference scatter to that combined candidate.
Build 29739123 compiled and linked successfully.
The candidate runs first and the original baseline port runs second
with identical inputs and physical core IDs. It checks use of all
new paths and compares saved outputs and discrete records through
120 model seconds. A one-model-second smoke job, 29739152, exercises
those paths together on the full 96-rank mesh and verifies its endpoint
checkpoint. The smoke and full pair both completed.

| Job 29739124 on the same 96 physical cores of `node309` | Baseline | Candidate | Speedup |
|---|---:|---:|---:|
| Setup | 1,091.92 s | 86.67 s | 12.60× |
| Warm, from 10 to 120 model seconds | 290.57 s | 159.15 s | 1.826× |
| End to end, from launch to exit | 1,435.40 s | 296.89 s | 4.835× |

Both roles used identical input hashes and reached 120 model seconds
in 1,257 steps with matching discrete step and ionosphere records.
Peak-normalized differences reached 4.52 × 10⁻⁸ in saved primitives,
6.84 × 10⁻¹² in CT flux, and 2.64 × 10⁻¹⁰ in checkpoint fields. The
maximum global potential difference was 8.08 × 10⁻⁸ V. Final global
residuals were 9.65 × 10⁻⁵ and 9.90 × 10⁻⁵. The 5× end-to-end target
on this pool is 287.08 s, 9.81 s below the measured candidate time.
[All-phases paired comparison](/public/home/binzheng/runs/cubelfm-earth128-96-all-phases-JtzASN/pair/comparison.json)

Profile job 29739134 instruments the verified 96-rank startup stack
and advances to 35 model seconds. It measures base-state exchange,
primitive packing and seam work, normal field preparation, native
HYDRO, scatter, flux exchange, and divergence. It checks coverage on
all 96 ranks. All 367 step rows before the shortened endpoint step
and all four ionosphere rows matched the archived candidate. From
step 100 through the profile endpoint, the maximum rank sum for
HYDRO was 14.23 s. Base exchange reached 6.62 s including peer waits,
while the native kernel reached 2.87 s and flux exchange 1.70 s.
[96-rank HYDRO profile](/public/home/binzheng/runs/cubelfm-earth128-96-hydro-profile-KwbTAb/hydro-phases.json)

Replay 29739177 compares the production PSM2 transport with Open MPI's
node-local shared-memory transport. It uses the full 96-rank Earth128
halo geometry and alternates transports on the same cores with the
same rank binding. Both matched the scalar halo oracle for all
1,966,080 target cells. The ordered-route median fell from 1.375 to
1.300 s across 144 exchanges. Job 29740752 uses the local transport
in the full candidate and also starts the two-round HYDRO base
exchange before CFL. It overlaps replies with rotating-reference
evaluation and checks every reconciled donor word on the first step.
The original baseline runs on the same physical cores and uses the
same Earth128 inputs and timing window.
The candidate on `node247` reached the endpoint in 1,257 steps and
finished in 294.66 s. All 96 ranks passed the first-step base exchange
word check. A comparison against the candidate from job 29739124
matched all 504 saved HDF5 datasets, the 1,258 step rows, and the
13 ionosphere rows after omitting timers and the checkpoint fingerprint.
The matched pair completed with identical input hashes and the same
96 physical core IDs on `node247`. Both roles took 1,257 steps and
matched all discrete step and ionosphere fields. End-to-end wall time
fell from 1,437.94 to 294.66 s (**4.880×**). From 10 to 120 model
seconds, wall time fell from 292.04 to 157.28 s (**1.857×**).
The 5× end-to-end target on that allocation is 287.59 s.
[HYDRO base overlap comparison](/public/home/binzheng/runs/cubelfm-earth128-96-base-overlap-SofktI/pair/comparison.json)
[Transport replay](/public/home/binzheng/runs/cubelfm-earth128-96-local-transport-Yo786r/comparison.json)

### Earth128 warm-window target

#### Round results

Job 29742609 measured **1.946×** from 10 to 120 model seconds on
the same 96 physical core IDs of `node446`. The `cb1289fb` baseline
took **291.02 s** and the combined candidate took **149.56 s**.
Both used identical input hashes and reached 120 model seconds in
1,257 steps. The 5× threshold on this allocation is 58.20 s,
leaving 91.36 s to save. The previous fully verified pair measured
1.856×. The combined job also measured 5.172× end to end.

All discrete step and ionosphere records matched in job 29742609.
Peak-relative differences were 4.52 × 10⁻⁸ in saved primitives,
1.60 × 10⁻¹¹ in CT flux, and 2.91 × 10⁻¹⁰ in checkpoint values.
The maximum global potential difference was 7.38 × 10⁻⁸ V.
[Combined warm comparison](/public/home/binzheng/runs/cubelfm-earth128-96-warm-combined-aytLO3/pair/comparison.json)

| Same-pool screen against the tuned solver | Control | Candidate | Warm change |
|---|---:|---:|---:|
| Quartic rotating reference | 158.56 s | 154.36 s | −4.21 s |
| Direct halo installation | 158.01 s | 155.09 s | −2.92 s |
| Solar-wind monitor cache | 158.32 s | 155.54 s | −2.78 s |
| One-hop HYDRO | 157.58 s | 155.57 s | −2.01 s |
| Magnetic-reference overlap | 158.09 s | 156.97 s | −1.12 s |
| BFIELD edge packer | 158.22 s | 157.73 s | −0.49 s |
| Combined staggered exchange | 158.02 s | 157.55 s | −0.47 s |
| CFL overlap | 157.59 s | 157.74 s | +0.14 s |
| NUMA remapping | 157.47 s | 158.85 s | +1.38 s |

These are individual measurements with different allocations across
rows. The 96-rank direct-HYDRO replay matched 190,080,000 flux words
and 12,976,128 base-state words. The CFL timeline control attributed
27.33 s of latest-rank progress to rotating reference, 25.65 s to
HYDRO sweeps, and 21.42 s to BFIELD sweeps. CFL overlap had no
measured warm benefit in its paired screen.
[HYDRO replay](/public/home/binzheng/runs/cubelfm-earth128-96-direct-hydro-bha1cr/fixture.log)
[Rank timeline](/public/home/binzheng/runs/cubelfm-earth128-96-cfl-timeline-in0q76/pair/warm-timeline.json)

The six-node pair 29742705 completed both solver launches on the
same 96 physical cores, matched preflight affinities rank for rank,
and advanced both roles through all 1,257 steps. Its post-run
script stopped at a missing native shape-dispatch log marker.
Running the saved-output and affinity comparisons separately
passed and measured 373.87 to 203.39 s (**1.838×**) over 10–120
model seconds. The one-node run remains the fully qualified result.
[Six-node saved-output comparison](/public/home/binzheng/runs/cubelfm-earth128-96-warm-six-nodes-FqqpN8/pair/comparison.json)

The separate angular-edge, fused-update and wider-output combination
in job 29741783 produced a checkpoint that failed Fletcher32
validation and remains excluded from the qualified results.
Restart job 29741805 for the previous fast-output configuration
matched 504 datasets, 209 post-restart steps, and two ionosphere
updates with the uninterrupted run.
[Rejected combination](/public/home/binzheng/runs/cubelfm-earth128-96-combined-xS56fT/pair/comparison.json)
[Restart continuation](/public/home/binzheng/runs/cubelfm-earth128-96-fast-output-restart-mXhCol/result.json)

#### Experiment notes

The 5× target uses elapsed wall time from 10 to 120 model seconds.
Job 29741075 measured 291.84 s for `cb1289fb` and 157.27 s for the
tuned solver on the same 96 physical cores. That sets the target on
this allocation at 58.37 s, 98.90 s below the tuned result. All pairs
for this target use six 128 × 48 × 48 panels and matching inputs and
physical core IDs.

The tuned rank-local counters in the window had median and maximum
times of 29.23 and 42.03 s for the BFIELD sweep, 20.20 and 29.08 s
for rotating reference, and 15.95 and 25.83 s for face guards.
The primitive interpolation counter, including donor screening and
scatter, had a 13.16 s median and 16.81 s maximum over the complete
advance. The face-guard counts include MPI waiting. These counters
overlap and identify different ranks as slowest.

Build 29742341 adds separate counters for preparation, native BFIELD
kernel, and edge stores in each direction, plus shared-edge
synchronization. Pair 29742346 uses that instrumentation to compare
the existing Fortran edge reference gather with a contiguous plane
packer. The candidate preserves the two additions in order and
compares the actual packed edge words on every rank. The two repeats
use the same binary, inputs, and cores, with a full 10–120 window
and exact step, ionosphere, frame, and checkpoint comparisons.
[BFIELD screen](/public/home/binzheng/runs/cubelfm-earth128-96-warm-bfield-rju03Y/pair.sbatch)

Build 29742352 adds direct installation of the ordered AVX2 halo
results into the primitive field, using offsets validated during
halo plan setup. It retains the donor checks and compares sampled
full field words with the scalar calculation. Pair 29742353
isolates the change against the tuned implementation in the same
binary and verifies exact results on the full warm window.
[Halo scatter screen](/public/home/binzheng/runs/cubelfm-earth128-96-warm-halo-fhQzDu/pair.sbatch)

Kernel check 29742354 passed 178,800 edge-packing word comparisons
across all three Earth128 sweep directions. The halo kernel matched
163,840 scattered words, preserved 163,840 untouched words, and
matched 10,169 positive-channel fallbacks. These are component
checks. The full simulation results are in the round summary.
[Kernel check results](/public/home/binzheng/runs/cubelfm-earth128-warm-kernel-check-tatyDH/result.json)

Replay 29742360 alternated the original edge gather and the C packer
on one physical core with a 32 × 24 × 24 local tile. Summing the
three per-direction medians over 6,000 sweeps per direction gave
1.036 s for the gather and 0.586 s for the packer. The standalone
saving scales to about 0.09 s over the warm window at the replay's
per-step cost. The coupled job also measures the larger BFIELD
preparation, kernel, and communication costs.
[Edge packing replay](/public/home/binzheng/runs/cubelfm-earth128-bfield-edge-cost-SDEYSu/timing.txt)

The tuned run's staggered guard MPI counter through step 1257 had a
13.33 s median on tiles starting at radial index 64. The corresponding
median was 1.52 s on the outer tiles at index 96, which spent 11.99 s
in outer face work. The MPI counter includes waiting for that work.
Job 29742390 combines the current and predictor staggered faces into
one existing persistent two-field route. It checks both complete
guard fields against two one-field exchanges on sampled steps. Job
29742401 independently caches the solar-wind monitor velocity and
front speed at each epoch. It retains the spatial delay and delayed
sample for each boundary point.
Replay 29742406 sampled 15,000 outer-face vertices over 65 epochs
from the Earth128 warm window with the archived solar-wind input.
All 7,800,000 output words matched. On one physical core, median
sampler time fell from 0.215 to 0.127 s over alternating passes.
Replay 29742409 also reused the previous delayed sample's time
bracket when it still enclosed the new sample, with binary search
on a miss. It matched the same 7,800,000 words and reduced median
time from 0.133 to 0.116 s against the monitor-epoch cache alone.
[Staggered exchange screen](/public/home/binzheng/runs/cubelfm-earth128-96-staggered-pair-BRNhoU/pair.sbatch)
[Solar-wind screen](/public/home/binzheng/runs/cubelfm-earth128-96-wind-epoch-NhGjPD/pair.sbatch)
[Solar-wind sampler replay](/public/home/binzheng/runs/cubelfm-earth128-wind-epoch-replay-tv1qLZ/timing.txt)
[Delayed-bracket replay](/public/home/binzheng/runs/cubelfm-earth128-wind-bracket-replay-Mikf1a/timing.txt)

Job 29742375 starts the common magnetic-reference reduction after
the rotating reference is available, advances it during the HYDRO
sweeps, and waits before BFIELD. It checks the reduction words
against the original blocking collective on sampled steps, records
the cost of posting, polling and waiting, and compares the full run
against the blocking implementation on the same physical cores.
[Magnetic reduction screen](/public/home/binzheng/runs/cubelfm-earth128-96-magnetic-overlap-rfVHlf/pair.sbatch)

Replay 29742426 ports the earlier Earth64 native BFIELD geometry cache
to the exact Earth128 sweep shapes 32 × 24, 24 × 32 and 24 × 24.
Every output byte matched across 48 distinct planes per shape. In the
combined HYDRO/BFIELD fixture, the sum of the per-shape medians rose
from 8.85 to 9.61 s on one core. The first isolated replay ended in
XBHI before producing timing. Replay 29742437 initialized the native
stencil through HYDRO before starting the BFIELD timer and alternated
both kernels on one bound core. Median BFIELD times for 32 × 24,
24 × 32 and 24 × 24 changed from 1.293, 1.269 and 1.004 s to
1.317, 1.163 and 1.008 s. The combined fixture and the inconsistent
per-shape gains leave coupled pair 29742428 on hold.
[Geometry-cache replay](/public/home/binzheng/runs/cubelfm-earth128-bfield-fixed-geometry-HnpsRH/slurm-29742426.out)
[Isolated BFIELD timings](/public/home/binzheng/runs/cubelfm-earth128-bfield-geometry-isolated-hArJZh/timing.txt)

The 96-core placement model uses the measured primitive-halo
donor graph, keeps each four-rank angular block together, and
balances the recorded rotating-reference and outer-face work
across eight NUMA domains. Its chosen rank mapping reduces
projected inter-socket payload from 46.27 to 14.03 MB per exchange
and inter-NUMA payload from 79.04 to 72.41 MB. The maximum summed
rank-work estimate per domain falls from 297.88 to 295.32 s.
Replay 29742452 alternates rank mappings with the same effective
96-core pool and checks the full Earth128 donor route. The
dependent pair 29742456 compares the two mappings on the same
binary, inputs, and physical cores over the complete warm window.
[Placement model](/public/home/binzheng/runs/cubelfm-earth128-96-numa-plan-cySjF5/plan.json)
[Placement pair](/public/home/binzheng/runs/cubelfm-earth128-96-numa-pair-UYO3zc/pair.sbatch)

The rotating-reference trial ports the earlier mixed-storage quartic
evaluator to Earth128. It keeps four coefficients in FP64 and the
degree-four term in FP32, reducing storage per active lane from 56
to 36 bytes. It evaluates adjacent epochs with fused multiply-add
inside eight-second half intervals. The paired evaluator and its
single-epoch witness fall back to separate evaluations at interval
boundaries as needed.

Job 29742467 replays archived Earth64 coefficient values expanded
to the four actual Earth128 bank sizes using the archived Earth128
model times. It compares sampled values with the original harmonic
sum and alternates both evaluators on one physical core. Build
29742473 and full pair 29742474 depend on the replay. The full pair
uses the original FP64 degree-six Taylor evaluator as its control
on the same 96 physical cores. It checks the actual Earth128
reference banks with the existing 5 × 10⁻¹⁵ harmonic error limit
and compares the coupled outputs and warm wall time.
The maximum harmonic peak-relative error across the 16 replay banks
was 1.15 × 10⁻¹⁵. The sum of the per-bank median times fell from
44.16 to 24.53 s (1.80×), including coefficient regeneration.
These timings cover the evaluator on one physical core.
[Quartic component replay](/public/home/binzheng/runs/cubelfm-earth128-quartic-reference-cpFNid/result.json)
[Quartic simulation pair](/public/home/binzheng/runs/cubelfm-earth128-96-quartic-reference-g32jk4/pair.sbatch)

The tuned solver sends all HYDRO base states and oriented fluxes
through a hash owner, which sends a second round of replies. In
the earlier Earth128 replay 29734196, a direct route matched
195,840,000 flux words and 16,515,072 base-state words on 192 ranks.
The slowest-rank median for 200 exchanges fell from 0.531 to
0.074 s for fluxes and from 0.532 to 0.075 s for base states.
Those measurements compare blocking exchange implementations.

Build 29742487 adapts that direct route to the 96-core solver's
current overlap schedule. HYDRO receives each paired seam's two
oriented fluxes and averages them in the original order. For base
states, the matching neighbor replaces the locally packed value
on paired seams, and other entries keep their local state. The
direct route needs one MPI round per exchange with the same
posting and finishing points as the current overlap path.

Job 29742498 passed on the whole Earth128 mesh with a 12-rank
decomposition. The first submission stopped while linking the
fixture because it was missing the two exchange wrappers. The
corrected fixture matched 179,786,880 flux words and 6,488,064
base-state words. For 80 exchanges, the slowest-rank median fell
from 0.244 to 0.098 s for fluxes and from 0.242 to 0.136 s for
base states. The 96-rank replay 29742488 and full pair 29742489
keep the 4 × 2 × 2 rank grid per panel. The replays compare both
direct exchange outputs word for word with the current route and
exercise a world collective while point-to-point requests are
active. The full pair compares the two routes in the same executable
with identical inputs and physical core IDs for 10–120 model seconds.
[Earlier direct-route replay](/public/home/binzheng/runs/cubelfm-earth128-hydro-routes-M0ts0z/slurm-29734196.out)
[12-rank overlap replay](/public/home/binzheng/runs/cubelfm-earth128-96-direct-hydro-bha1cr/fixture-small.log)
[Direct-route simulation pair](/public/home/binzheng/runs/cubelfm-earth128-96-direct-hydro-bha1cr/pair.sbatch)

Build 29742580 posts the global CFL minimum before reconstructing
the current-state magnetic faces. Reconstruction reads the old
state. The outer ghost writes, staggered exchange, wall updates,
and predictor stay in their original order. The overlap checks the
minimum bit for bit against the blocking reduction on sampled steps.
Pair 29742606 uses the same executable, Earth128 inputs and 96 physical
cores for both roles and requires exact numerical results.

The pair records 28 timestamps per timestep and rank using the same
node monotonic clock. The analysis weights the recorded intervals over
10–120 model seconds and separates rank arrival spread from time
after the last arrival for blocking collectives. The CFL span in
the overlapped candidate includes the local reconstruction. It is
an elapsed span and includes computation. The analyzer's indexing,
warm-window weights, and rank aggregation passed a synthetic-clock
check. Runtime timeline coverage will be checked by the queued pair.
[CFL and timeline screen](/public/home/binzheng/runs/cubelfm-earth128-96-cfl-timeline-in0q76/pair.sbatch)

Full pair 29742609 compares the original `cb1289fb` port and a
combined candidate with the quartic rotating reference, one-hop
HYDRO, overlapped CFL, and solar-wind monitor cache. Build 29742608
uses the same shape bundles and libraries as the previous tuned
solver. The pair checks the activated paths, records process and
core-affinity receipts, and compares the full saved fields,
checkpoint, and ionosphere records. Its primary timing is the
same 10–120 model-second window on the same 96 physical cores.
[Combined warm benchmark](/public/home/binzheng/runs/cubelfm-earth128-96-warm-combined-aytLO3/pair.sbatch)

Job 29742705 uses the same two executables on six shared nodes with
16 allocated physical cores and one complete panel per node. Both
roles use Slurm PMIx and PSM2. The MPI preflight passed and
recorded all 96 physical bindings. Each solver launch must match
the preflight rank for rank and pass the input and output comparisons.
This pair tests lower rank density and inter-node communication in
a separate allocation from the one-node result.
The captured primitive donor graph places 69.41 MB per exchange
between nodes with one panel per node. A modeled six-node remapping
of four-rank blocks reduced total remote payload to 67.42 MB, while
raising the largest per-node payload from 11.57 to 12.07 MB. The
benchmark uses the original one-panel-per-node layout.
[Six-node pair](/public/home/binzheng/runs/cubelfm-earth128-96-warm-six-nodes-FqqpN8/pair.sbatch)
[Six-node placement model](/public/home/binzheng/runs/cubelfm-earth128-96-warm-six-nodes-FqqpN8/rank-traffic-placement.json)

The Sugon recipe supports the proven one-node layout via
`--ranks 96 --startup-batches`. Recipe job 29738793 matched the
staged launcher, endpoint verifier, plane packer, and dispatch source
against job 29735889's source archive and linked all three sweep
shapes. The recipe build also includes the optional balance path.
[Recipe build receipt](/public/home/binzheng/runs/cubelfm-earth128-96-recipe-EAu8FS/workspace/receipt.json)

Adding `--tuned-flow` to that recipe stages the candidate measured
in job 29739124. Applying the four patches to the pinned source
reproduces its source files byte for byte. Build job 29740781
completed and verified the staged tree and linked symbols on Sugon.
[Tuned-flow build instructions](event128/sugon/README.md#rebuild-the-4835-configuration)

Replay 29738847 tested writing only the cached HYDRO sweep planes and
reading the normal and pressure correction from the existing raw
reference values. It matched 688,896 words on the 32 × 24 × 24 tile.
Across three alternating-order samples of 600 updates on one bound
core, the median fell from 0.945 to 0.215 s. The replay measures the
scatter and checks the consumer values. This estimates about 1.4 s
of local work over 1,157 advances at the sampled cost, before memory
contention and MPI waits. The change remains in the replay.
[Packed reference replay](/public/home/binzheng/runs/cubelfm-earth128-packed-reference-only-19zlLZ/slurm-29738847.out)

Replay 29738859 removed the discarded vector-potential calculation
at face quadrature points in the constant-weight regions of the taper.
Every one of the 2,250,045 field words matched the original batch on
35,715 points drawn from archived Earth128 faces over 21 epochs.
Across six alternating-order passes on the same physical core, the
median fell from 0.425 to 0.400 s. The taper transition still needs
the potential for the curl correction. This change remains in the replay.
[Field-only replay](/public/home/binzheng/runs/cubelfm-earth128-field-only-quadrature-VT4nEV/slurm-29738859.out)

Replays 29738899 and 29738955 use a sine/cosine recurrence to form
all longitude orders from the first. Peak-normalized field and
potential differences reached 3.05 × 10⁻¹⁶ over 21 rotation epochs
with both taper settings. The full face quadrature and pressure
replay compared 66,528 values from archived faces. Peak-normalized
differences reached 5.92 × 10⁻¹⁵ overall and 1.63 × 10⁻¹⁶ for the
stored stress numerators. Median replay time fell from 0.556 to
0.262 s on the same physical core. Job 29738969 applies the change
only during balanced face work, compares it to the original
trigonometric orders in the same executable, and uses matched inputs
and the same 96 physical core IDs. It checks sampled face values and
the full simulation outputs.
[Face recurrence replay](/public/home/binzheng/runs/cubelfm-earth128-order-recurrence-faces-cFiuUH/slurm-29738955.out)

Edge replay 29740788 extends the recurrence to line integrals and
vector averages over 21 rotation epochs. It preserves the original
tapered result at epoch zero word for word. Across six alternating
passes on one core, median uncut time fell from 1.745 to 0.783 s
and tapered time from 1.999 to 0.960 s. The largest peak-normalized
difference across the 96,768 values checked per mode was
2.64 × 10⁻¹⁶. The full run in pair 29740793 passed its tapered
epoch-zero word check, then stopped at its per-edge integral
check. Replay 29741450 reproduced the failure on 14 of 168 sampled
edges, all tapered radial edges. Cancellation in the projected
potential raised the largest per-edge relative integral difference
to 8.38 × 10⁻⁷. The largest normalized field component difference
was 3.16 × 10⁻¹⁶.
[Edge recurrence replay](/public/home/binzheng/runs/cubelfm-earth128-order-recurrence-edges-AoOlxT/slurm-29740788.out)
[Radial edge diagnosis](/public/home/binzheng/runs/cubelfm-earth128-first-edge-recurrence-11GIh1/slurm-29741450.out)

Replay 29741756 checked 168 angular edge instances. Epoch zero
matched word for word and the largest per-edge relative integral
difference was 2.96 × 10⁻¹⁶. Pair 29741765 restricts recurrence to
angular edges, uses the original calculation when the peak projected
line integral is below 0.1% of the sum-of-magnitudes bound, and keeps
the original calculation on radial edges. It also reuses the
reference transform weights. The pair uses the existing edge
tolerance, checks saved results, and matches physical core IDs and
inputs against the original baseline.
[Angular edge replay](/public/home/binzheng/runs/cubelfm-earth128-angular-edge-replay-hXDooD/slurm-29741756.out)

The 96-rank follow-up combines the edge recurrence with the fused
primitive update and direct CT face audit. The fused path skips the
temporary divergence field in both blocking and overlapped HYDRO
modes. The audit computes the correction from received faces and
retains the original failure diagnostics. Build 29740949 completed.
Smoke job 29740951 is on hold because this build includes the
all-edge recurrence that failed in 29740793. Full pair 29740953
depends on that smoke job.

The replacement integrates the angular-only recurrence, fused
primitive update, direct CT audit, HYDRO base overlap, local MPI
transport, and the wider output chunks. Build 29741775 linked
successfully. Smoke job 29741776 checks the startup and first
steps on all 96 ranks, and full pair 29741783 depends on that
smoke passing. The full job compares the same 120-model-second
Earth128 case against the baseline on identical physical core IDs.
[Combined job and verification](/public/home/binzheng/runs/cubelfm-earth128-96-combined-xS56fT/pair.sbatch)

Startup profile 29738014 instruments the Earth128 candidate with
all startup batches and node-local face balance enabled. It records
geometry, MPI plan setup, initial static quadrature, rotating
reference, initial state and sweep preparation, ionosphere setup,
and rotation-worker setup on every rank. The rotating-reference
timers break out face work, tapered and uncut edge work, exchange
and recovery, transforms, and bank setup. The job compares the
saved results with the verified tuned Earth128 archive.

One-core replay 29738117 reduced static axisymmetric field preparation
to order zero, which is the only order used in that field's summation.
The scalar and batched implementations each matched 96,768 words across
all 21 epochs, both field options, and both taper settings. For the
axisymmetric tapered field, median scalar time fell from 0.087375 to
0.075607 s across six runs on the same core. The measured effect is
limited to the field evaluator.

Replay 29738190 used one vector field call per integration point in
the static face quadrature and pressure correction. It matched all
3,168 output words across 288 archived Earth128 faces with the
released startup field settings. Across six alternating-order
samples on one core, the median fell from 1.623441 to 0.548142 s,
a 2.96× speedup for the replayed work.
Job 29738212 tests that change in the full solver against the
balanced startup build. The comparison keeps all startup batches
enabled in both launches, uses identical Earth128 inputs and 192
physical core IDs, and checks exact saved outputs. It waits for
the node-local face balance comparison to finish.

Replay 29738238 used one vector callback per GINT point for the
initial vector-potential and static magnetic edge integrals. All
8,064 output words matched, including the signed line integral,
across 1,152 edge instances from the archived Earth128 faces.
Median one-core timing fell from 2.394894 to 0.815720 s over six
alternating-order passes, a 2.94× replay speedup.
Job 29738259 tests the vector edge integrals in the full solver
against the vector static-face build. Both launches retain the
same batched startup and use identical Earth128 inputs and 192
physical core IDs. The pair checks exact saved outputs and reports
the startup, warm, and full process timings.

The rotating tapered-edge batch can skip edges whose entire segment
lies outside the taper. Replay 29738322 preserved the sign of the
zero line integral using the original projection order and matched
all 96,768 output words over 21 epochs and 1,152 archived edge
instances. It skipped 511 edges. Median single-core time across six
alternating-order passes fell from 1.572 to 0.952 s.
The full mesh scan found 2,532,712 eligible instances out of 5,836,800
(43.4%). The maximum remains 30,400 active edges on the innermost
ranks. With the observed rank placement and uniform per-edge work,
node-local redistribution could bring that maximum to 17,607. A
plan that transfers only the above-target excess would send about
0.95 GB across both nodes combined, with traffic confined to each
node. Applying the replay cost per active edge to that workload
difference gives roughly two seconds of compute per slowest rank,
before transfer costs. This estimate favors measuring the larger
startup phases before extending the redistribution to edges.
[Edge replay](/public/home/binzheng/runs/cubelfm-earth128-zero-edge-replay-NescY6/slurm-29738322.out)

Replay 29738384 evaluates the harmonics once per epoch at edge
quadrature points inside the taper transition. It derives the
untapered field and both potential values from that evaluation,
retaining the original taper and unit-conversion order. It matched
all 96,768 batch output words. Median time for six alternating-order
passes on the same core fell from 1.580 to 1.423 s (9.95%). The
archive mesh places 11,257,668 of 70,041,600 edge quadrature points
inside the transition. Rank counts range from zero to 314,976.
At the sampled per-point saving, the largest local reduction is
about 3.2 s before MPI waits. The change remains in the replay.
[Shared harmonic replay](/public/home/binzheng/runs/cubelfm-earth128-single-taper-eval-lvYdfI/slurm-29738384.out)

The startup reference transform repeats the same trigonometric work
for every cell, edge, and face record. Replay 29738407 reused the
sine and cosine weights for 21 epochs while preserving the original
multiplication, division, and summation order. It matched 4,741,632
coefficient words across the three- and eleven-channel banks,
including signed-zero inputs, and matched a nine-epoch fallback case.
Across six alternating-order passes on one physical core, the median
fell from 0.983 to 0.109 s for the three-channel bank and from 1.141
to 0.324 s for the eleven-channel bank. Scaling the measured cost
per record to the startup arrays gives about 1.5 s of local compute
saved on the 192-core layout or 2.7 s on the 96-core layout. The
timing applies to the replay with generated inputs.
[Reference transform replay](/public/home/binzheng/runs/cubelfm-earth128-reference-transform-ARhzmS/slurm-29738407.out)

## Existing Mac benchmarks: 24–25 November 2026

The runs were found through Codex history and checked against the saved `benchmark.json` files in `/Users/shxi/cubelfm-mac-benchmark/`. A working native macOS build already exists. Reuse it; do not repeat the port or require the 192-rank test.

| Run | Mesh per panel and MPI ranks | Warmed-up sample | Wall-clock seconds in sample | Real-time factor | Mean / median seconds per step | Full process / initialization seconds |
|---|---|---|---:|---:|---:|---:|
| Native macOS Earth64 | 64 × 24 × 24, 6 ranks | 249 steps, 49.94 model seconds, 5 M-I updates | 40.45 | 1.235× | 0.16245 / 0.14037 | 475.37 / 423.60 |
| OrbStack ARM64 Linux Earth64 | 64 × 24 × 24, 6 ranks | 249 steps, 49.94 model seconds, 5 M-I updates | 42.69 | 1.170× | 0.17143 / 0.15022 | 448.12 / 396.44 |
| OrbStack ARM64 Linux reduced event | 64 × 16 × 16, 6 ranks | 163 steps, 49.89 model seconds, 5 M-I updates | 21.39 | 2.333× | 0.13121 / 0.07062 | 224.21 / 197.43 |

[Native Earth64 summary](/Users/shxi/cubelfm-mac-benchmark/earth64/macos/run-6-ranks/benchmark.json) · [Linux Earth64 summary](/Users/shxi/cubelfm-mac-benchmark/earth64/run-6-ranks/benchmark.json) · [Reduced event summary](/Users/shxi/cubelfm-mac-benchmark/run-64x16x16/benchmark.json)

Both Earth64 launchers use six ranks, no MPI binding, one rank per panel, `CUBE_SWEEP_CACHE=1` and `OMP_NUM_THREADS=1`. They start from the reconstructed inputs and advance to 60 model seconds. M-I updates occur at 10-model-second intervals. The scheduled output cadence is 120 model seconds and the checkpoint cadence is 3,600 model seconds. The driver also writes initial and final output and a final checkpoint. The runs use an Apple M4 with four performance cores, six efficiency cores, and 32 GiB of memory. The source, build and inputs are outside this checkout. Use new output directories for candidate runs.

[Native launcher](/Users/shxi/cubelfm-mac-benchmark/earth64/macos/run.py) · [Native port script](/Users/shxi/cubelfm-mac-benchmark/earth64/macos/prepare.py) · [Native source tree](/Users/shxi/cubelfm-mac-benchmark/earth64/macos/source)

The OrbStack port uses SIMDe for four C translation units. The macOS port adds symbol changes for the native linker and an IEEE check for Apple ARM64. Both ports use the Earth64 native M-I source set and reconstructed inputs. Keep these platform changes separate from the performance patches. [OrbStack port script](/Users/shxi/cubelfm-mac-benchmark/earth64/prepare.py) · [Source hash comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/source-comparison.json)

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

Earth128 trial 29735248 isolates the cost of Fortran `-fcheck` in
the shaped HYDRO and BFIELD kernels, timestep evolution, native
geometry, and MPI halo routines. It compares against the fastest
verified tuned build with the same event inputs and 192 physical
core IDs. Both builds retain floating-point traps, explicit
solver checks, the original arithmetic flags, and the same output
cadence. The pair checks numerical series and saved HDF5 values
for exact agreement.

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

## Earth64 throughput experiments

Compare each candidate with the baseline from the same platform before it can enter the model source. Aim for exact agreement in the numerical step records, MHD fields, M-I potential and residuals, convergence and trace status, and checkpoint payloads and restart continuation. The comparator checks all logged numerical and status values, saved snapshots, and checkpoint payloads. It excludes wall-clock fields and the executable-dependent checkpoint fingerprint. Snapshot and checkpoint comparisons cover the saved model steps. If there is a numerical difference, report its size and location and check it against a justified roundoff bound. Keep any candidate with a difference beyond roundoff in the experiment directory for review, regardless of its speed.

The 2× real-time target allows 24.97 wall-clock seconds for the 49.94 model seconds in the selected window. Earth64 timing starts at the logged step at or after 10 model seconds (step 50, 10.06334 s) and ends at step 299 (60 s). Divide the model-time difference by the wall-clock difference between these records. The five intervals between M-I updates gave 1.218× to 1.237× real time in the fresh native control and 1.150× to 1.180× in the saved OrbStack control. The fresh native control advanced the 249 steps in 40.66 wall-clock seconds for 1.228× real time. Initialization took 427.69 s and the full process took 476.94 s. Its numerical step records, M-I status and potential, MHD fields, and checkpoint payloads match the saved native run exactly after the comparison excludes timing fields. [Fresh native control](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/baseline-native-01/benchmark.json)

The experiment directory contains separate builds for the existing plane packers on Earth64, BFIELD geometry reuse, ordered stencil evaluation, and hydro reference array copies. Each patch starts from the saved Earth64 sources. The native and OrbStack BFIELD kernel checks matched 15,500 EMF words each. The native ordered stencil check matched 46,155 output words, including signed-zero inputs. Use the full coupled comparisons to decide which changes to keep. [Experiment directory](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization)

The combined Earth64 builds use plane packing, BFIELD geometry reuse, ordered stencils, work-array reuse, fixed halo metadata validation, and MPI volume-cache row distribution. All six patch hashes match the staging record. The eleven source files changed by these patches match byte for byte across the two benchmark ports. The checkout retains the archived v0.2.0 and v0.3.0 source and hash manifests. [Patch list and hashes](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-native-follow-up/patches.txt) · [Changed source hashes](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-native-follow-up/candidate-sources.sha256) · [Native build log](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-clang-units-native/build.log) · [OrbStack build and launch commands](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-linux-follow-up/commands.json)

The validation runner repeats the cold start with snapshots and checkpoints every 10 model seconds. It checks the expected files at each output point, checks the launch hashes, and compares the intermediate states with the control. Each executable then restarts from its own midpoint checkpoint. The runner compares each replay with its continuous run and compares the two replays. Use the benchmark output cadence for throughput measurements and for the separate 240-model-second comparison. [Validation runner](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/validate-pair.py)

The native dense control agreed exactly with the standard-cadence control for all shared artifacts and numerical CSV records. The combined native build with two Clang objects also matched the dense control. Both dense runs produced seven MHD and M-I snapshot points and six complete checkpoint sets. Their checkpoint payloads include the M-I potential, residuals, convergence flags, and trace status at each point. [Output cadence comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/baseline-dense/standard-cadence-comparison.log) · [Dense native comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-clang-units-native/dense/comparison.log)

The native control and candidate each restarted at step 150 (30.17989 model seconds) and continued through step 299 (60 model seconds). Each replay matched its own continuous run exactly. The two replays also matched each other in numerical step records, MHD fields, M-I potential and status, and checkpoint payloads. Both replays produced four snapshot points and three complete checkpoints. [Native restart checks](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-clang-units-native/dense-restart/validation.json)

The OrbStack dense control agreed exactly with the standard-cadence control for all shared numerical records and artifacts. The combined OrbStack build also matched the dense control across seven MHD and M-I snapshot points and six complete checkpoint sets. In OrbStack, each step-150 restart matched its own continuous run through step 299, and the two replays matched each other. [OrbStack output cadence comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/baseline-linux/baseline-dense/standard-cadence-comparison.log) · [Dense OrbStack comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-linux-follow-up/dense/comparison.log) · [OrbStack restart checks](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-linux-follow-up/dense-restart/validation.json)

The four initial candidates build in the saved OrbStack ARM64 image. The staged Linux control has the same executable SHA-256 as the saved Linux control. The combined native test build also passed the 15,500-word BFIELD kernel check. An additional native candidate reuses the current and predicted face buffers and the advance work arrays. Its build passed. These checks precede full coupled throughput and numerical comparisons. [Experiment directory](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization)

| Native screen | Wall-clock seconds, 10–60 model seconds | Real-time factor | Exact cold-start comparison |
|---|---:|---:|---|
| Fresh control | 40.66 | 1.228× | Matches saved control |
| Plane packing | 38.03 | 1.313× | Pass |
| BFIELD geometry reuse | 39.33 | 1.270× | Pass |
| Ordered stencil evaluation | 40.06 | 1.247× | Pass |
| Fewer hydro reference array copies | 40.68 | 1.227× | Pass |
| Reused advance and face-guard work arrays | 40.39 | 1.236× | Pass |
| Fixed halo donor metadata validation at setup | 38.96 | 1.282× | Pass |
| MPI volume-cache row distribution | 40.43 | 1.235× | Pass |
| Combined source changes with GCC | 35.88 | 1.392× | Pass |
| Combined with Clang for packing and halo C files | 34.61 | 1.443× | Pass |

The individual plane-packing and halo builds used Apple Clang for their changed C files. The control and the first combined build used GCC. Rebuilding the original plane-packing, halo and volume-cache objects with GCC reproduced their archived SHA-256 values. Report the individual packing and halo timings as combined compiler and source effects. A separate combined build changed only the two packing and halo C objects from GCC to Clang. It passed the exact native cold-start comparison and used 1.27 fewer wall-clock seconds than the combined GCC build. It used 14.9% less wall-clock time than the fresh control, giving 1.175× its throughput. Initialization used 426.52 seconds and the full process used 469.10 seconds. The 2× target needs a further 9.64-second reduction. [Compiler comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/native-compiler-comparison.json) · [Compiler-only build](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-clang-units-native/compiler-choices.json) · [Native Clang benchmark](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-clang-units-native/screen-01/benchmark.json) · [Exact native Clang comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-clang-units-native/screen-01/comparison.log)

The combined GCC build passed the exact cold-start comparison. The 35.88-second warm interval was 11.7% shorter than the fresh control, giving 1.133× its throughput. The full process took 469.13 wall-clock seconds, including 424.45 seconds of initialization. This screen leaves 10.92 wall-clock seconds to save for the 2× real-time target. Between steps 100 and 200, its hydro and EMF counters increased by 4.36 and 3.70 seconds. The guard counter increased by 3.72 seconds and the M-I counter by 2.13 seconds. These overlapping rank maxima show which phases still need work. The total elapsed interval was 14.48 seconds. [Combined benchmark](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-native-follow-up/follow-up-01/benchmark.json) · [Phase records](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-native-follow-up/follow-up-01/frame-profile.csv) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-native-follow-up/follow-up-01/comparison.log)

The fresh OrbStack control matched the saved OrbStack run exactly. It used 42.80 wall-clock seconds for the warm window, giving 1.167× real time. The full process used 452.20 wall-clock seconds, including 400.24 seconds of initialization. The two OrbStack control windows differ by 0.12 seconds. The combined OrbStack build also passed its exact cold-start comparison. It used 37.42 wall-clock seconds in the warm window, giving 1.334× real time and 1.144× the throughput of the fresh control. The 12.6% wall-clock reduction leaves 12.46 seconds to save for 2× real time. The full process used 444.23 wall-clock seconds, including 398.35 seconds of initialization. [Fresh OrbStack benchmark](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/baseline-linux/follow-up-01/benchmark.json) · [Combined OrbStack benchmark](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-linux-follow-up/follow-up-01/benchmark.json) · [Exact OrbStack comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-linux-follow-up/follow-up-01/comparison.log)

All three paired native warm-window tests passed the exact comparison. The control used 40.66 to 41.10 wall-clock seconds and had a median of 1.226× real time. The candidate used 34.54 to 34.61 seconds, for a median of 1.444× real time with a range of 1.443× to 1.446×. The median paired speedup was 1.178×, equivalent to a 15.1% reduction in wall-clock time. The median candidate run was 9.60 seconds above the 2× target. Initialization used 424.94 to 426.52 seconds and the full process used 467.05 to 469.10 seconds across the three candidate runs. The median wall-clock time per step within individual runs ranged from 0.11705 to 0.11744 seconds for the candidate and from 0.14073 to 0.14206 seconds for the control. [Native timing pairs](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-clang-units-native/repeat-pair-results.json)

The native launcher's reported maximum resident set was 1.35 to 1.38 GiB for the candidate and 1.30 to 1.36 GiB for the control. This metric does not give the simultaneous memory use of all ranks. The OrbStack launcher did not record peak memory. [Native launcher](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/run-native.py) · [First native control log](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/baseline-native-01/run.log) · [OrbStack launcher](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-linux-follow-up/run-linux.py)

All three paired OrbStack warm-window tests passed the exact comparison. The control used 42.78 to 43.51 wall-clock seconds and had a median of 1.167× real time. The candidate used 37.42 to 37.47 seconds, for a median of 1.334× real time with a range of 1.333× to 1.334×. The median paired speedup was 1.144×, equivalent to a 12.6% reduction in wall-clock time. The median candidate run was 12.46 seconds above the 2× target. Initialization used 398.35 to 413.28 seconds and the full process used 444.23 to 458.95 seconds across the three candidate runs. The median wall-clock time per step within individual runs ranged from 0.13018 to 0.13024 seconds for the candidate and from 0.15065 to 0.15279 seconds for the control. [OrbStack timing pairs](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-linux-follow-up/repeat-pair-results.json)

Across the five intervals between M-I updates in each of the three candidate runs, the real-time factor ranged from 1.423× to 1.462× on native macOS and from 1.310× to 1.346× in OrbStack. The whole-window factors include all five M-I updates. [Native timing pairs](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-clang-units-native/repeat-pair-results.json) · [OrbStack timing pairs](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-linux-follow-up/repeat-pair-results.json)

The native 240-model-second pair passed the exact comparison across 1,194 steps. Both runs produced the initial MHD and M-I snapshots, the snapshots at the 120-model-second crossing, and the final snapshots and checkpoint. The warm window advanced 229.94 model seconds and included 23 M-I updates. The control used 186.83 wall-clock seconds and the candidate used 159.20 seconds. These correspond to 1.231× and 1.444× real time. Full-process wall-clock times were 620.99 and 593.42 seconds. [Long native comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-clang-units-native/long/comparison.log)

The OrbStack 240-model-second pair passed the same exact comparison across 1,194 steps, three snapshot points, and the final checkpoint. The control used 198.58 wall-clock seconds and the candidate used 172.72 seconds for the warm window with 23 M-I updates. These correspond to 1.158× and 1.331× real time. Full-process wall-clock times were 606.97 and 578.10 seconds. [Long OrbStack comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-linux-follow-up/long/comparison.log) · [Qualification results](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/qualification-results.json)

The first complete plane-packing run took 6.5% less wall-clock time in the selected window. All six ranks passed 88,768,512 packing word comparisons per rank. The final numerical outputs and checkpoint payloads also match the fresh control. This is a single screening pair. The repeated timings, dense output checks, and restart checks apply to the combined build. [Plane-packing screen](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-packing-native/run-02/benchmark.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-packing-native/run-02/comparison.log)

The separate BFIELD geometry run took 3.3% less wall-clock time in the selected window. Its numerical step records, MHD and M-I outputs, and checkpoint payloads match the fresh control exactly. The full process took 478.38 s, including 429.85 s of initialization. [BFIELD screen](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/bfield-geometry-native/run-01/benchmark.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/bfield-geometry-native/run-01/comparison.log)

The ordered stencil run took 1.5% less wall-clock time in one screen and passed the exact cold-start comparison. The full process took 476.53 s, including 426.61 s of initialization. The single pair gives limited evidence for the size of the throughput gain. [Ordered stencil screen](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/ordered-stencil-native/run-01/benchmark.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/ordered-stencil-native/run-01/comparison.log)

Writing the hydro sweep backgrounds directly passed the exact cold-start comparison. The timed window took 0.03 wall-clock seconds longer than the control. Keep this patch separate from the throughput candidates. [Hydro reference screen](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/reference-copy-native/run-01/benchmark.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/reference-copy-native/run-01/comparison.log)

Reusing advance and face-guard work arrays saved 0.26 wall-clock seconds in one screen. The two native controls differ by 0.21 seconds, so the single comparison gives limited evidence of a gain. The candidate passed the exact cold-start comparison. [Work-array screen](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/work-arrays-native/follow-up-01/benchmark.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/work-arrays-native/follow-up-01/comparison.log)

Over all 299 steps, plane packing reduced the cumulative EMF rank maximum from 14.95 to 12.94 s and the hydro rank maximum from 14.27 to 13.44 s. The guard rank maximum was 11.46 s and the M-I rank maximum was 6.64 s after the change. The timed benchmark window still needs to save 13.06 wall-clock seconds to reach 2× real time. [Control profile](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/baseline-native-01/frame-profile.csv) · [Plane-packing profile](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-packing-native/run-02/frame-profile.csv)

The follow-up runner uses the same Mac in sequence. It tests work-array reuse and validates fixed halo metadata during plan setup. It combines the candidates that pass the native exact comparison and improve the screening time, then runs a fresh OrbStack control against the leading native candidate. A combination must independently pass the exact comparison. These runs select candidates for repeated timing and restart validation. [Follow-up runner](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/follow-up.py)

The halo candidate retains the ordered interpolation, the per-exchange donor value checks, and the positivity fallback. It moves validation of fixed donor indices and weights into halo plan setup. Both platform builds passed. A native kernel fixture with Earth64 donor and target counts produced 229,376 exact output matches and 28,381 matching fallback decisions. The prepared kernel took 1.41 ms of CPU time per call in that fixture, compared with 4.64 ms for the control. The coupled native screen saved 1.69 wall-clock seconds in the selected window, or 4.2%, and passed the exact cold-start comparison. Across all 299 steps, the cumulative interpolation rank maximum decreased from 3.01 to 0.98 seconds and the guard rank maximum decreased from 11.58 to 9.67 seconds. [Halo fixture](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/halo-metadata-native/check-halo.log) · [Halo screen](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/halo-metadata-native/follow-up-01/benchmark.json)

The M-I wall refresh used 4.59 wall-clock seconds in the fresh control window. An isolated candidate assigns complete longitude rows to ranks in rotation across the radial and colatitude range. It retains the point calculations and restores the original array order after the MPI exchange. A six-rank fixture used the Earth64 tracer and a test potential function. The control and candidate had identical cache files at all seven model-time points in three control-first pairs. The candidate saved 0.13 to 0.18 wall-clock seconds across the five refreshes in the fixture window. The coupled native run passed the exact cold-start comparison and reduced the same counter to 4.44 seconds. Its total measured gain was 0.22 seconds, close to the 0.21-second spread between the native controls. [M-I records](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/baseline-native-01/frame-mi-updates.csv) · [MPI volume-cache patch](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/volume-balance.patch) · [Fixture and coupled results](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/follow-up-results.json)

A separate volume-cache fixture forced trace and potential failures after a successful refresh. The return statuses, unresolved counts, and cache files matched on all ranks with both five and six ranks. [Failure fixture](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/volume-balance-native/check-volume-errors.sh)

### Larger sweep opportunity

Each plane in a direction writes a separate hydro flux or EMF slice. This permits a parallel plane-loop experiment with the same arithmetic order in each plane. Give every worker private work arrays and private legacy `COMMON`, `SAVE`, and dimension state. Protect the frame-validation cache and report worker failures on the MPI thread. Six ranks with two workers each would use 12 workers on a Mac with 10 cores.

The plane-packing run advanced 20.11 model seconds between steps 100 and 200 in 15.31 wall-clock seconds. Its hydro and EMF counters increased by 4.47 and 4.28 seconds. If both counter increases were cut in half and all of the savings reduced elapsed wall-clock time, the interval would reach about 1.84× real time. This estimate uses rank maxima and assumes zero thread overhead. It gives the scale of the sweep work that remains. [Plane-packing phase records](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-packing-native/run-02/frame-profile.csv)

In the combined native build with the two Clang objects, the same interval used 13.78 wall-clock seconds. The hydro and EMF counters increased by 4.27 and 3.67 seconds. The ideal calculation gives about 2.05× real time for this interval if the sweep counters fall by half. The combined build therefore puts the target within this estimate. The actual gain depends on rank balance, processor use, and thread overhead. [Combined phase records](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-clang-units-native/screen-01/frame-profile.csv)


### Additional native compiler screen

A separate build added `-flto -mtune=apple-m3` to five Fortran sweep files and to the link. It kept the existing floating-point settings and checks. The standard post-startup window advanced 49.93666 model seconds in 34.48 wall-clock seconds, or 1.448× real time. The numerical step records, MHD and M-I fields, status records, and checkpoint payloads matched the native control exactly. The result was 0.09 seconds faster than the qualified native median and 9.51 seconds above the 2× target. The linker warned about different type declarations of the legacy `/SCRACH/` overlay under LTO. This compiler build remains separate from the qualified build. [Compiler screen](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/sweep-lto-native/screen/benchmark.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/sweep-lto-native/screen/comparison.log) · [Build log](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/sweep-lto-native/build.log)

A second native compiler screen used Apple Clang for the direct and lossless reference evaluators. The build retained the original source, `-ffp-contract=off`, and `-fno-fast-math`. A SHA-256 comparison confirmed that only the two selected object files changed. The standard window took 34.47 wall-clock seconds, or 1.449× real time. The cold-start calculation matched the native baseline exactly, and all six ranks passed the plane-word checks. This single screen was about 0.10 seconds faster than the qualified native median. Between steps 100 and 200 it was 0.05 seconds slower than the first qualified run even though all six ranks spent slightly less wall-clock time on the reference update. The build remains separate pending repeated evidence of a gain. [Compiler choices](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/clang-ordered-reference-native/compiler-choices.json) · [Benchmark](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/clang-ordered-reference-native/screen/benchmark.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/clang-ordered-reference-native/screen/comparison.log)

### Native plane threading

The first runnable OpenMP build used one sweep worker per rank. It passed the plane-packing word checks on all six ranks and advanced 49.93666 model seconds in 34.82 wall-clock seconds, or 1.434× real time. It failed the coupled comparison. The initial face flux matched, but the initial cell magnetic field differed by up to 3.47e-18 in the stored values. By 60 model seconds, the maximum absolute differences in the stored state and face flux reached 0.0176 and 818.4, respectively. The final M-I fields and checkpoint payloads also differed. The build remains isolated. [Benchmark](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/threaded-sweeps-native-r2/one-worker/benchmark.json) · [Comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/threaded-sweeps-native-r2/one-worker/comparison.log)

The first differences occur during initialization, before parallel sweep work. Recompiling the serial metric routine with OpenMP changed its generated floating-point instructions. The next build reuses the qualified serial metric and BZZ objects byte for byte and gives the sweep kernels separate thread-local scratch blocks. Its two-worker screen depends on an exact one-worker comparison. [Revised patch](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/threaded-sweeps-native-r3/threaded-sweeps.patch)

The revised build passed the exact one-worker comparison against the native baseline. Its plane checks matched 532,611,072 words across the six ranks. A separate hydro fixture matched 355,584 words across all three plane shapes. The post-startup window took 34.87 wall-clock seconds, or 1.432× real time. Initialization took 426.19 wall-clock seconds. [One-worker benchmark](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/threaded-sweeps-native-r3/workers-1/benchmark.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/threaded-sweeps-native-r3/workers-1/comparison.log) · [Plane checks](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/threaded-sweeps-native-r3/workers-1/verification.log) · [Hydro fixture](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/threaded-sweeps-native-r3/hydro-fixture.log)

The revised two-worker build matched both the native baseline and the one-worker build exactly. The plane check again matched 532,611,072 words. The timed window took 37.33 wall-clock seconds, or 1.338× real time. It took 2.46 seconds more than the one-worker screen and exceeded the 2× wall-clock limit by 12.36 seconds. These cold-start screens checked the initial and final snapshots and the final checkpoint. [Two-worker benchmark](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/threaded-sweeps-native-r3/workers-2/benchmark.json) · [Baseline comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/threaded-sweeps-native-r3/workers-2/comparison.log) · [Worker-count comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/threaded-sweeps-native-r3/workers-2/one-worker-comparison.log)

Between steps 100 and 200, the two-worker run took 14.91 wall-clock seconds compared with 13.97 seconds in the one-worker run. The hydro counter increased from 4.41 to 4.78 seconds and the EMF counter increased from 3.72 to 4.22 seconds. The M-I counter was about 2.08 seconds in both runs. The counters are rank maxima and can overlap. With six MPI ranks, two workers per rank can give 12 active sweep workers on 10 cores. The measurements show a regression with this configuration. The separate costs of worker placement and OpenMP synchronization are unknown. The threaded builds remain isolated. [One-worker phase records](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/threaded-sweeps-native-r3/workers-1/frame-profile.csv) · [Two-worker phase records](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/threaded-sweeps-native-r3/workers-2/frame-profile.csv)

A separate screen used the same revised executable with two sweep workers on ranks 0–3 and one on ranks 4–5. The ten-worker layout took 36.17 wall-clock seconds, or 1.381× real time. It saved 1.16 seconds against the twelve-worker screen and used 1.30 seconds more than the six-worker screen. The mixed run matched the native baseline and the one-worker run exactly, and all six ranks passed the plane-word checks. Between steps 100 and 200, hydro and EMF took 4.63 and 4.05 seconds by the rank-max counters. Both counters also fell between the one- and two-worker results. This screen tested one rank assignment. The native Open MPI build uses `hwloc`, which reports no process or thread CPU binding support on this Mac. [Native affinity support](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/threaded-sweeps-native-r3/native-affinity-support.txt) · [Worker map and launch](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/threaded-sweeps-native-r3/workers-mixed-first4/launch.json) · [Benchmark](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/threaded-sweeps-native-r3/workers-mixed-first4/benchmark.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/threaded-sweeps-native-r3/workers-mixed-first4/comparison.log)

The build used as a reference for these screens reached 1.444× real time on native macOS. Both compiler screens saved about 0.1 wall-clock seconds in single runs. The Fortran screen gave a type-mismatch warning. The revised sweep threading preserved the numerical results, and the six-worker screen was the fastest of the three threaded configurations.

### Native sweep profile after startup

The separate profiling build used the qualified native configuration. The standard window covered 49.936659 model seconds in 34.908 wall-clock seconds, or 1.431× real time. Across its five M-I intervals, the real-time factor ranged from 1.393× to 1.446×. The build passed the exact comparison against the native control for the numerical step records, M-I status and potential, field snapshots, and checkpoint payloads. All six ranks passed the plane-word check. The build adds wall-clock measurements and is for diagnosis. [Timing record](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/sweep-profile-native/screen/benchmark.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/sweep-profile-native/screen/comparison.log) · [Input and output coverage](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/sweep-profile-native/screen/verification.log)

The interval between the step 100 and step 200 records covered 20.110 model seconds and two M-I updates in 13.902 wall-clock seconds. The median HYDRO adapter cost across ranks was 2.182 seconds. The median BFIELD adapter cost was 1.550 seconds. The corresponding plane preparation costs were 0.908 and 1.179 seconds. Each adapter measurement includes validation, workspace setup, copies, the legacy solver call, and output conversion. The rank medians describe separate measured sections. Use the values for each rank when calculating its total. [Per-rank sweep measurements](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/sweep-profile-native/screen/subphase-summary.json)

The adapter profile measured the same interval in 13.921 wall-clock seconds. Both solver calls used their qualified native objects. The complete run passed the exact comparison and the six plane-word checks. MPI output interleaved some timer lines. The summary recovered BFIELD records with intact rank, step, and counter values from their split lines. It excludes the incomplete HYDRO record for rank 0. The medians use five ranks for HYDRO and six for BFIELD. [Adapter timing and rank coverage](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/adapter-profile-native/screen/subphase-summary.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/adapter-profile-native/screen/comparison.log)

| Adapter section | HYDRO median wall-clock seconds | BFIELD median wall-clock seconds |
|---|---:|---:|
| Validation and setup | 0.324 | 0.102 |
| Copies and workspace preparation | 0.372 | 0.321 |
| Solver call | 1.319 | 1.127 |
| Output conversion and checks | 0.159 | 0.011 |

The solver call took the most wall-clock time in each adapter. The two copy and workspace medians total 0.69 seconds for these 100 steps. These measurements give limited scope for changes to the adapter copies alone. The sweep profile also recorded a median of 1.52 wall-clock seconds per rank in the update of the rotating magnetic reference fields. This counter includes evaluation and preparation of the field arrays used by the sweeps.

### Direct reads in HIGH and HIGH2

The native test build removed scratch-array copies from HIGH and HIGH2 and kept the interpolation order. The three plane shapes matched exactly in the HYDRO and BFIELD fixtures. The coupled Earth64 run matched the native control in the numerical step records, M-I status and potential, fields, and checkpoint payloads. The six ranks passed the plane-word check over 532,611,072 words. The standard window took 34.833 wall-clock seconds, or 1.434× real time. That was 0.260 seconds slower than the qualified native median. The test build remains separate. [Benchmark](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/ordered-high-native/screen/benchmark.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/ordered-high-native/screen/comparison.log) · [Plane-word check](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/ordered-high-native/screen/verification.log)


### Earth64 plane-specific array layout

A separate native build uses `LI=24, LJ=64` for the `24 × 24` and `24 × 64` planes. It uses the prior layout for the `64 × 24` plane. Each family has its own scratch and dimension state and uses the shared stencil coefficients. The ghost limits, arithmetic and numerical methods remain the same. The startup metric and BZZ objects match the previous qualified build byte for byte. The mixed-shape fixtures matched exactly over 711,168 HYDRO words and 31,000 BFIELD words. The coupled run matched the native control in the numerical step records, M-I status and potential, fields, and checkpoint payloads. All six ranks passed the check of 532,611,072 plane words. [Builder](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/build-native-plane-layout.py) · [Fixture results](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/kernel-check.log) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/screen/comparison.log)

The standard window took 30.733 wall-clock seconds, or 1.625× real time. This single run saved 3.840 seconds against the prior qualified median and leaves 5.765 seconds to reach 2×. Between steps 100 and 200, the HYDRO counter decreased from 4.266 to 3.435 seconds and the EMF counter decreased from 3.669 to 2.968 seconds. The guard and M-I counters differed by less than 0.03 seconds each. [Benchmark](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/screen/benchmark.json) · [Phase records](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/screen/frame-profile.csv) · [Qualification log](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/qualification.log)

All three native timing pairs passed the exact comparison. The first pair reused the recorded control and candidate screen. The other two reversed the launch order and recorded AC power before and after each run. The candidate used 30.593 to 30.733 wall-clock seconds, with a median of 30.730 seconds and a real-time factor of 1.625× to 1.632×. The control used 40.657 to 41.407 seconds, with a median of 40.806 seconds and a median real-time factor of 1.224×. The median paired throughput gain over the original native control was 1.328×, a 24.7% reduction in wall-clock time. This gain includes the earlier qualified optimizations and the narrow layout. The candidate took 424.599 to 426.674 seconds to initialize. Its full-process wall-clock time ranged from 461.999 to 464.485 seconds. [Native timing pairs](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/repeat-pair-results.json)

The dense native run compared snapshots and checkpoints every 10 model seconds. It matched the native baseline at seven MHD and M-I snapshot points and six checkpoint sets. This run used 31.390 wall-clock seconds in the standard window, with the additional output and checkpoint writes. [Dense verification](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/dense/verification.log) · [Dense comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/dense/comparison.log)

The midpoint restart at step 150 matched both the continuous candidate run and the native baseline restart through step 299. Each comparison covered the continuation records, four snapshot points, and three complete checkpoint sets. [Continuous-run comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/dense-restart/continuous-candidate.log) · [Baseline restart comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/dense-restart/cross-replay.log) · [Restart output coverage](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/dense-restart/verification.log)

The 240-model-second native run matched the baseline in the logged numerical values for all 1,194 advances, three saved snapshot points, and the final checkpoint set. From step 50 to step 1,194, the candidate advanced 229.937 model seconds with 23 M-I updates in 140.615 wall-clock seconds, or 1.635× real time. The control used 186.825 wall-clock seconds, or 1.231× real time. Full-process wall-clock times were 572.387 and 620.987 seconds, respectively. [Long run comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/long/comparison.log) · [Output coverage](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/long/verification.log) · [Candidate step records](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/long/frame-steps.csv) · [Control step records](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/baseline-long/frame-steps.csv)

A separate build reduced both array dimensions to match each of the three plane shapes. The HYDRO and BFIELD fixtures passed. In the coupled run, the maximum magnetic field differed at step 1 and the step size differed at step 2. At step 299, the candidate had advanced 33.23 model seconds and the baseline had advanced 60. The test stopped after the numerical difference was confirmed. The build and the proposed variants based on it are separate experiments. [Rejected build and results](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-exact-native/screen/rejection.json)

A separate fixed-loop-bound build kept the same array capacity for the narrow planes. The coupled run passed the exact native comparison and the check of 532,611,072 plane words on six ranks. Its standard window took 30.831 wall-clock seconds, or 1.620× real time. The first narrow-layout run took 30.733 seconds. The compiler also reported that `bound_mix(j)` could exceed its declared size in a legacy BFIELD boundary branch. The specialized adapter used `ISWEEP=0`, which skipped that branch. The fixed-loop-bound build remains separate. [Benchmark](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-narrow-constant-native/screen/benchmark.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-narrow-constant-native/screen/comparison.log) · [Build log](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-narrow-constant-native/build.log)

### Steady-state timing cross-check

The standard window excludes the M-I update at step 50 and includes the updates at steps 100, 150, 199, 249, and 299. A second calculation starts at step 100. For the previous combined build and its control, the later-window medians were 1.445× and 1.223×. The later window includes four M-I updates. Across the three narrow-layout pairs, the later window gave a median of 1.623× for the candidate and 1.224× for the control. The narrow-layout median in the standard window was 1.625×. [Narrow-layout timing pairs and step-record directories](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/repeat-pair-results.json) · [Previous native timing pairs and step-record directories](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-clang-units-native/repeat-pair-results.json)

### Remaining opportunities

The narrow-layout median needs a further reduction of 5.762 wall-clock seconds, or 18.7% of the standard window, to reach 2× real time. In the first narrow-layout run, the M-I wall-voltage refresh counter increased by 4.43 seconds between steps 50 and 299. The guard counter increased by 3.21 seconds between steps 100 and 200. In the previous qualified build, the M-I solve counter increased by 0.66 seconds in the standard window. The counters have different scopes, and rank maxima can overlap. They do not give an additive estimate of elapsed wall-clock savings. [Narrow-layout M-I counters](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/screen/frame-mi-updates.csv) · [Narrow-layout phase counters](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/screen/frame-profile.csv) · [Previous M-I counters](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/combined-clang-units-native/screen-01/frame-mi-updates.csv)

The narrow-layout per-rank counters identify where to look inside the guard phase. Over steps 100 to 200, the medians across six ranks were 1.511 wall-clock seconds for rotating magnetic reference preparation, 0.444 seconds for the current-state guards, 0.411 seconds for the predictor guards, and 0.496 seconds for face-guard calls. The phase includes both reference preparation and guard work. Use the rank records before estimating any potential reduction. [Per-rank counters](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/screen/run.log:177) · [Advance sequence](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/plane-layout-native/build/units/event/lfm_cube_evolution/lfm_cube_evolution.f90:1548)

For the M-I wall refresh, measure field-line tracing, potential sampling, and MPI exchange separately before changing the workload distribution again. For guard and sweep preparation, check which fixed geometry and index calculations still repeat, and measure their cost before adding a cache. Any cache must preserve the original field values, update cadence, operation order, and restart results. The measured copy and compiler changes were too small to close the gap on their own. Logging and output are also small costs in the steady-state window.

A separate six-rank native fixture tested direct use of the degree from the frozen IGRF coefficient table in the tracer. The seven volume-cache files matched byte for byte. Across the five refreshes at 20 through 60 model seconds, the candidate used 5.113 wall-clock seconds and the control used 4.750 seconds. The candidate stayed in the fixture stage. [Fixture and timing records](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/tracer-degree-native/fixture-summary.json)


### Native Earth64 phase measurements

The instrumented narrow-layout build used six MPI ranks, one rank per panel, one OpenMP thread per rank, and no MPI binding. It advanced 49.937 model seconds in 30.661 wall-clock seconds (1.629×) from step 50 to step 299. Initialization took 426.653 wall-clock seconds. The later window from step 100 to step 299 gave 1.632×. The instrumented run matched the original native baseline exactly in numerical step records, M-I status and potential, saved fields, and checkpoint payloads. The timers are in a separate benchmark build. [Launch settings](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/remaining-phase-screen-native/screen/launch.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/remaining-phase-screen-native/screen/original-baseline-comparison.log)

The fresh uninstrumented control used 30.557 wall-clock seconds (1.634×) in the same standard window. The instrumented run used 0.104 seconds more in this pair. This difference includes run-to-run variation. The two runs matched exactly. The volume-cache fixture also matched byte for byte at seven epochs. [Volume-cache comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/remaining-phase-screen-native/volume-comparison.log) · [Paired timings](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/remaining-phase-screen-native/paired-results.json) · [Paired comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/remaining-phase-screen-native/screen/fresh-control-comparison.log)

| Work | Window | Wall-clock seconds |
|---|---|---:|
| M-I wall-voltage refresh, rank-zero counter | Steps 50–299, five updates | 4.340 |
| M-I local trace-and-sample loop, rank median | Steps 50–299, five updates | 4.254 |
| Rotating magnetic reference preparation, rank median | Steps 50–299 | 3.795 |
| Cell guards, rank median | Steps 100–200 | 0.862 |
| Face guards, rank median | Steps 100–200 | 0.495 |

- **M-I wall-voltage refresh.** The sparse timer sample estimated 0.034 seconds for potential interpolation. The rest of the local loop, mainly RK4 tracing, took about 4.22 seconds. Buffer setup, unpacking, and the validity scan each took less than 0.003 seconds. The slowest rank in the local loop spent 0.36–0.51 ms per update inside `MPI_Allgatherv`. Other ranks spent up to 59 ms there, including time waiting for ranks to arrive. The slowest rank changed across the five updates. The sum of the per-update differences between the slowest rank and the rank mean was 0.077 seconds. Put the tracer ahead of row redistribution and buffer reuse.
- **Rotating magnetic reference.** Direct harmonic evaluation took 3.115 seconds, including 1.885 seconds for the quadrature bank. Conversion took 0.301 seconds and copying to sweep buffers took 0.375 seconds. Weight calculation took less than 0.001 seconds. Test ordered quadrature evaluation first. Preserve the order of the 21 terms for each output.
- **Guards.** Over steps 100–200, the current-state and predictor primitive halo calls took 0.271 and 0.288 seconds. Their physical boundary work took 0.134 and 0.073 seconds. The finite and positivity checks took about 0.047 seconds each. Face guards spent 0.213 seconds on the magnetic wall, 0.172 on ghost-face reconstruction, 0.071 on constrained transport face installation, and 0.039 on outer face work. With one rank per panel, the same-panel staggered exchange had zero measured cost. Use the primitive halo calls and the magnetic wall as the first places to investigate. The cell guard window uses boundaries after M-I coupling at both ends and includes the current-state guard calls made by M-I.

All phase figures are medians across the six ranks unless specified. The phase counters have different scopes and the MPI timer includes arrival wait. Use the whole-window wall-clock time to measure speed gains. [Per-rank and per-update results](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/remaining-phase-screen-native/phase-results.json) · [Timer build](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/build-native-remaining-profile.py) · [Raw profile](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/remaining-phase-screen-native/screen/run.log)

### Rotating magnetic reference evaluator screen

The full reference phase must use at most 1.897 wall-clock seconds at the median rank to reach the 50% reduction target against the measured 3.795-second control. The target includes all four harmonic banks, conversion, and sweep-buffer copies.

The qualified ARM64 GCC loop repeatedly loads and stores its accumulation vectors on the stack. Two experimental NEON loops keep the same lossless coefficient storage and the same order of the 21 FP64 multiplications and additions. The GCC variant keeps the accumulation vectors in registers through the term loop. The Clang variant reduces stack traffic to one temporary product in the FP64 branch. A rank-zero capture supplied all four banks. The capture run matched the qualified cold-start numerical records, M-I status and potential, saved fields, and checkpoint payloads exactly. Each variant matched all 535,005,882 output words over 249 Earth64 model epochs. Across four single-rank replays, the median evaluation durations were 2.066 seconds for the qualified evaluator, 1.137 seconds for NEON Clang, and 1.160 seconds for NEON GCC. The NEON Clang result was a 45.0% reduction in evaluation duration in this replay. The six-rank paired screen is needed to measure the full reference phase. [Capture comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/capture-comparison.log) · [Evaluation replay](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/replay.log)

The quadrature bank contains 62,208 all-zero rows inside active blocks on rank zero. Its other 926,432 active rows all have distinct coefficient words. Removing all-zero rows can reduce evaluation and coefficient reads. Grouping duplicate nonzero quadrature rows offers no gain on this rank. [Coefficient coverage](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/coefficient-coverage-expanded.log)

Two further rank-zero replays removed all-zero rows. Both matched all 535,005,882 words exactly. Packing the live rows and restoring the output spans reduced coefficient storage by about 11%. In one four-replay set it reduced the median from 1.441 seconds to 1.409 seconds. A version that wrote contiguous tiles directly took 1.458 seconds in a separate set, against its 1.428-second NEON control. The six-rank control was in startup during these replays. The next coupled screen keeps the plain NEON evaluator and stores quadrature results in sweep order. It also computes the fixed area term once and combines conversion with the sweep-buffer write. [Packed-row replay](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/replay-compact-under-load.log) · [Direct-write replay](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/replay-direct-compact-under-load.log)

The first three banks use the same FP32 suffix in 93% to 99% of active rank-zero blocks. The evaluator can process the consecutive FP64 terms, then the consecutive FP32 terms, with the same ordered FP64 arithmetic. It uses the original term loop for other masks. This split version matched every replay word and took a median of 1.393 seconds over four replays during Earth64 startup. Plain NEON took 1.475 seconds in the same set. [Storage masks](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/coefficient-masks.log) · [Precision-run replay](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/replay-precision-runs-under-load.log)

The six-rank NEON Clang run matched its fresh control in numerical step records, M-I status and potential, saved fields, and checkpoint payloads. Over steps 50–299, the median rank used 3.953 wall-clock seconds for the full reference phase, down 2.6% from 4.058 seconds. Harmonic evaluation used 3.243 seconds, down from 3.368 seconds. Whole-window wall-clock time fell from 33.549 to 33.149 seconds for 49.937 model seconds, or from 1.488× to 1.506× real time. These figures are from one pair. The 45.0% reduction in the single-rank evaluator replay did not carry over to the six-rank run. [Paired measurements](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/neon-pair-01-results.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/neon-pair-01-candidate/comparison.log)

A two-epoch evaluator replayed the same 249 model epochs with one coefficient pass per pair. It kept a separate ordered FP64 sum for each epoch and matched all 535,005,882 output words. During Earth64 startup, four single-rank replays gave a median of 1.248 seconds for the paired evaluator and 1.490 seconds for plain NEON, a 16.2% reduction. The coupled test must use the saved values only at the original reference update, when both the step count and the model-time word match. The replays do not measure this integration or the full reference phase. [Two-epoch replay](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/replay-epoch-pair-under-load.log)

The six-rank packed and fused screen matched the same control in numerical step records, M-I status and potential, saved fields, and checkpoint payloads. Over steps 50–299, the full reference phase fell from 4.058 to 3.459 wall-clock seconds, a 14.8% reduction. Harmonic evaluation used 3.009 seconds. Conversion and sweep-buffer writes together used 0.440 seconds, compared with 0.316 seconds for conversion and 0.387 seconds for copying in the control. Whole-window wall-clock time was 33.559 seconds for 49.937 model seconds (1.488× real time). The whole-window time was 33.549 seconds in the control. [Packed and fused measurements](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/packed-fused-screen-01-results.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/packed-fused-screen-01/comparison.log)

A second two-epoch replay used explicit, separate ARM64 vector multiply and add instructions to reduce temporary stores. It matched all 535,005,882 output words. Across four single-rank replays during startup, the median evaluation duration was 1.226 seconds with explicit instructions and 1.273 seconds with intrinsics. [Instruction replay](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/replay-epoch-pair-nospill-under-load.log)

The six-rank two-epoch screen with packed quadrature matched the control exactly in numerical step records, M-I status and potential, snapshots, and checkpoint payloads. Each rank recorded 124 paired builds and 124 uses of the saved epoch in the 249-advance window. The final advance evaluated one epoch because it reached the requested stop. The full reference phase fell from 4.058 to 2.322 wall-clock seconds, a 42.8% reduction. The 50% target for this control is 2.029 seconds. The same 49.937 model seconds took 31.161 wall-clock seconds, compared with 33.549 for the control. This gives 1.603× real-time throughput, up from 1.488×. [Paired measurements](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/epoch-pair-screen-01-results.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/epoch-pair-screen-01/comparison.log)

The sweep-layout screen kept the pressure correction in the packed quadrature array and used the normal component from the active sweep buffer. It also used the explicit ARM64 evaluator. The full reference phase took 2.059 wall-clock seconds over steps 50–299, a 49.3% reduction from the 4.058-second control. Conversion and sweep writes took 0.175 seconds, down from 0.379 seconds in the packed two-epoch screen. The full window took 30.064 wall-clock seconds for 49.937 model seconds, or 1.661× real time. Numerical step records, M-I status and potential, snapshots, and checkpoint payloads matched exactly. [Sweep-layout measurements](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/epoch-pair-sweep-only-01-results.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/epoch-pair-sweep-only-01/comparison.log)

Two further single-rank evaluator replays matched all 535,005,882 output words. Processing consecutive storage precisions separately took a median of 1.064 seconds, compared with 1.026 seconds for the explicit evaluator in the same set. Using the two vector lanes for separate model epochs took 1.101 seconds, compared with 1.078 seconds in its set. Both replays ran during Earth64 startup. The coupled candidate uses the faster explicit evaluator. [Precision-run replay](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/replay-epoch-pair-precision-runs-under-load.log) · [Epoch-lane replay](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/replay-epoch-pair-epoch-lanes-under-load.log)

The vector conversion screen checked 60,318,720 converted quadrature and pressure words across six ranks at eight model epochs and passed the exact coupled comparison. Its full reference phase took 2.057 wall-clock seconds, a 49.3% reduction from the 4.058-second control. Conversion took 0.174 seconds, about the same as the previous sweep-layout screen. The full window took 30.332 wall-clock seconds, or 1.646× real time. This single screen gives no clear speed gain from the vector converter. The 50% target for this control remains 2.029 seconds. [Vector conversion measurements](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/vector-conversion-screen-01-results.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/vector-conversion-screen-01/comparison.log)

The 16-row evaluator screen reduced the full rotating magnetic reference phase from **4.058139 to 1.857792 wall-clock seconds**, a **54.22% reduction**. This meets the 50% target against both the instrumented control and the historical 3.794644-second measurement. The Apple M4 run used six MPI ranks, one OpenMP thread per rank, no MPI binding, and the sweep cache. The measurement uses the median of the six rank totals between steps 50 and 299. These 249 advances represent 49.936659 model seconds after startup. The full window fell from 33.549226 to 30.084183 wall-clock seconds, or from **1.488× to 1.660× real time**.

Numerical step records, M-I status and potential, saved fields, and checkpoint payloads matched the instrumented control and archived native baseline exactly. Each rank built 124 epoch pairs and used 124 saved epochs in the window. The final advance evaluated one epoch at the requested stop. These results are from one six-rank screening pair. [Timing results](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-screen-01-results.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-screen-01/comparison.log)

With the sweep cache enabled, the dense 16-row run matched all 60,318,720 checked conversion and pressure words across six ranks. The numerical step records, M-I status and potential, seven saved output points, and six checkpoint payloads matched the archived native baseline exactly. The restart at step 150 (30.179893 model seconds) matched both the continuous candidate and the archived native restart through step 299. [Dense comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-qual-01-dense-cache-1/comparison.log) · [Restart comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-qual-01-restart-cache-1/cross-replay.log)

With the sweep cache disabled, the dense 16-row run matched all 60,318,720 checked conversion and pressure words across six ranks. It also matched the original executable with the sweep cache disabled. The exact comparison covered the numerical step records, M-I status and potential, seven saved output points, and six checkpoint payloads. The first comparison used a baseline with the sweep cache enabled and produced different saved fields. The matching comparison used the same geometry, initial potential, solar-wind inputs, MPI rank count, and thread settings. [Cache-disabled comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-qual-01-dense-cache-0/matched-cache-comparison.log)

With the sweep cache disabled, the candidate also restarted from step 150 (30.179893 model seconds) and advanced through step 299. Its numerical step records, M-I status and potential, saved fields, and checkpoint payloads matched both the continuous candidate and the original executable restarted with the same setting. [Continuous comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-qual-01-restart-cache-0/continuous-candidate.log) · [Restart comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-qual-01-restart-cache-0/cross-replay.log)

A second matched benchmark, with the candidate first, cut the full reference phase from **4.059317 to 1.920312 wall-clock seconds**, a **52.69% reduction**. Steps 50–299 again covered 49.936659 model seconds. The full simulation window took 33.609504 wall-clock seconds with the control and 30.767136 with the candidate, or **1.486× and 1.623× real time**. Both runs used AC power. Launch arguments, physical input hashes, and thread settings matched. The candidate matched the paired control and archived native baseline exactly. [Timing results](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-timing-pair-2-results.json) · [Exact comparisons](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-timing-pair-2-candidate/comparison.log)

The third matched benchmark, with the control first, cut the full reference phase from **3.971930 to 1.875431 wall-clock seconds**, a **52.78% reduction**. The full simulation window went from **1.522× to 1.629× real time**. Both runs used AC power. All three pairs used matching launch settings and physical inputs within each pair. The candidate matched its paired control and the archived native baseline exactly in all three pairs. The median phase reduction was **52.78%**, with a range of **52.69% to 54.22%**. [Three timing pairs](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-timing-pairs.json) · [Exact comparisons for pair three](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-timing-pair-3-candidate/comparison.log)

The clean candidate executable passed the dense cold start with the sweep cache enabled. It used the archived dense baseline launch settings and physical inputs. Its numerical step records, M-I status and potential, seven snapshot points, and six checkpoint payloads matched exactly. [Clean cold-start comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-clean-01-dense-cache-1/comparison.log)

With the sweep cache enabled, the clean executable restarted at step 150 (30.179893 model seconds) and advanced through step 299 at 60 model seconds. The numerical step records, M-I status and potential, saved fields, and checkpoint payloads matched both the continuous clean run and the archived baseline restart exactly. [Continuous comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-clean-01-restart-cache-1/continuous-candidate.log) · [Restart comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-clean-01-restart-cache-1/cross-replay.log)

The clean executable passed the dense cold start with the sweep cache disabled. The baseline used the same cache setting, launch settings, and physical input hashes. The numerical step records, M-I status and potential, seven snapshot points, and six checkpoint payloads matched exactly. [Cache-disabled clean cold-start comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-clean-01-dense-cache-0/comparison.log)

With the sweep cache disabled, the clean executable restarted at step 150 (30.179893 model seconds) and advanced through step 299. The numerical step records, M-I status and potential, saved fields, and checkpoint payloads matched both the continuous clean run and the baseline restart with the same cache setting. [Continuous comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-clean-01-restart-cache-0/continuous-candidate.log) · [Restart comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-clean-01-restart-cache-0/cross-replay.log)

The clean executable reached 240 model seconds at step 1194 and matched the archived baseline exactly for the numerical step records, M-I status and potential, three snapshot points, and checkpoint payloads. Over steps 100–1194, which cover 219.876239 model seconds after startup, the median rank reference phase took **8.397019 wall-clock seconds**. The archived control took **16.487767 wall-clock seconds**, a **49.07% reduction**. The full window ran at 1.598× real time in the clean candidate and 1.635× in the archived control. The archived control ran in a separate session. [Exact long comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-clean-01-long/comparison.log) · [Archived-control timing](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-clean-01-long/native-phase-results.json)

A fresh clean control on November 29, 2026, matched the archived baseline and the clean candidate exactly. The candidate ran first, followed by the control. Both used six MPI ranks, one OpenMP thread per rank, no rank binding, and the sweep cache on. Steps 100–1194 covered 219.876239 model seconds. The median rank reference phase fell from **17.388123 to 8.397019 wall-clock seconds**, a **51.71% reduction**. Whole-window throughput rose from **1.525× to 1.598× real time**. The same candidate measured 49.07% against the older control, so a second clean pair runs with the control first to check the effect of run order and session load. [Fresh control comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-clean-01-long/comparison-fresh-control.log) · [Fresh timing](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-clean-01-long/matched-native-phase-results.json)

A second clean pair ran with the control first. Both runs used the same Earth64 launch settings and physical inputs as the first pair. Over steps 100–1194, the median rank reference phase fell from **16.960893 to 9.151792 wall-clock seconds**, a **46.04% reduction**. Whole-window throughput went from **1.556× to 1.484× real time**. The candidate reached 240 model seconds and matched both the fresh control and the archived baseline exactly for numerical step records, M-I status and potential, saved fields, and checkpoint payloads. This pair fell below the 50% target. [Repeat timing](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-clean-02-long-retry/matched-native-phase-results.json) · [Paired comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-clean-02-long-retry/comparison-fresh-control.log)

The six rank reductions were **51.22%–52.10%** in the first long pair and **45.57%–46.71%** in the second. In the second pair, the candidate also used more wall-clock time for the magnetic sweep phase in both later intervals. Over steps 400–800, its median rank sweep time was **10.088 seconds**, compared with **8.886 seconds** for the control. Over steps 800–1194, the corresponding times were **10.142 and 8.935 seconds**. The late slowdown affected both phases and all ranks of the reference phase. Its cause is unconfirmed. The acceptance measure remains the full reference phase over steps 100–1194. [Second control log](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-clean-02-long-control/run.log) · [Second candidate log](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-clean-02-long-retry/run.log)

The positive-zero-column experiment skipped arithmetic for a column only when all its coefficient words were positive zero and the ARM64 floating-point control register selected the default arithmetic modes. The candidate passed the saved word replay over 249 model epochs. Its 240-model-second run matched the second fresh control and the archived baseline exactly for numerical step records, M-I status and potential, saved fields, and checkpoint payloads. The median rank reference phase took **9.186303 wall-clock seconds** over steps 100–1194, down **45.84%** from the same 16.960893-second control. Whole-window throughput was **1.478× real time**. The earlier candidate took 9.151792 seconds against that control. These measurements show no speed gain from skipping those columns. [Exact word replay](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/clean-zero-stage.yrn8fX/replay.log) · [Full measurement](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-zero-clean-long/matched-native-phase-results.json)

Two narrower-block tests preserved every checked output word over 249 saved model epochs. Taking the whole-zero shortcut at 16 rows reduced median rank-zero replay time by **0.46%**. Using 8-row storage blocks with that shortcut reduced it by **4.15%**. Evaluating two adjacent 8-row blocks in one harmonic loop gave a further **0.78%** median replay reduction against the single-block 8-row evaluator, with exact outputs. These replays use the saved rank-zero banks, including the older quadrature layout. The coupled Earth64 run uses the current sweep-ordered quadrature layout and measures the full reference phase on six ranks. [16-row replay](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block-width-pilot/zero-block16.log) · [8-row replay](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block-width-pilot/zero-block8.log) · [Two-block replay](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block-width-pilot/dual-block8.log)

The two-block evaluator reached step 1194 at 240 model seconds. Its numerical step records, M-I status and potential, saved fields, and checkpoint payloads matched both the archived baseline and the second six-rank control exactly. Over steps 100–1194, the median rank reference phase used **8.512557 wall-clock seconds** against **16.960893 seconds** for the control. The **49.81% reduction** missed the 50% target by **0.032111 wall-clock seconds**. The full window covered 219.876239 model seconds, with throughput of **1.542× real time** for the candidate and **1.556×** for the control. The executable SHA-256 was `55d7740627eda86cbb8f7b206b1c8e5a12f556f42457169783bdb14b59cd57a7`. [Timing](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/dual-block8-clean-long/matched-native-phase-results.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/dual-block8-clean-long/comparison-fresh-control.log)

The startup records for the current packed layout report 24 coefficient banks across six ranks. The two-block evaluator reduced total encoded coefficients and descriptors from **1,082,041,088 to 1,045,434,432 bytes** (3.38%). The quadrature banks alone fell from **669,945,408 to 664,742,144 bytes** (0.78%). They account for **63.59%** of the two-block evaluator's encoded storage. The other banks used 7.62% less storage. These are allocated byte counts from startup. The timed reference phase also includes arithmetic and output writes. [16-row startup records](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-clean-02-long-retry/run.log) · [Two-block startup records](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/dual-block8-clean-long/run.log)

A fresh pair ran the same two-block executable first and the control second. Both reached step 1194 at 240 model seconds. The numerical step records, M-I status and potential, saved fields, and checkpoint payloads matched exactly. Over steps 100–1194, the median rank reference phase used **8.606061 wall-clock seconds** for the candidate and **17.274352 seconds** for the control, a **50.18% reduction**. The full window ran at **1.523× real time** for the candidate and **1.531×** for the control. Across the two run orders, dividing the sum of the candidate phase durations by the sum of the control phase durations gives a **49.997% reduction**. The paired reductions are on opposite sides of the target. [Reverse-order timing](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/dual-block8-reverse-long/matched-native-phase-results.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/dual-block8-reverse-long/comparison-fresh-control.log)

The two-block evaluator passed the dense cold-start comparison with the sweep cache on. The run reached step 299 at 60 model seconds. It matched the baseline bit for bit for numerical step records, M-I status and potential, saved fields, and checkpoint payloads. The run verifier checked seven snapshot points and six complete checkpoints. The executable SHA-256 matched both long benchmark runs. [Cold-start comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/dual-block8-qualified-dense-cache-1/comparison.log)

A separate word comparison called the same two-block evaluator object for all bank sizes from 1 through 96 rows, with three coefficient and activity patterns per size. The patterns covered equal and mixed storage masks, whole-zero blocks, inactive groups, signed zero, and subnormal coefficients. All 288 calls used the paired path and matched the native evaluator for both epochs. The output guards stayed intact, and the paired path returned the fallback status before it wrote any output under downward rounding. [Test source](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block-width-pilot/boundaries/check.c) · [Test result](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block-width-pilot/boundaries/dual-block8.log)

The shared-mask prototype uses one storage-mask test per harmonic term when two adjacent 8-row blocks have equal masks. It keeps the original two-block path for unequal masks. The prototype passed the same 288 boundary and rounding checks against the native evaluator. The packed-bank replay and full Earth64 test were canceled before timing. [Prototype boundary results](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block-width-pilot/boundaries/shared-mask.log)

Over steps 100–1194, the median rank magnetic sweep counter increased from 24.434 to 26.676 wall-clock seconds in the baseline-first pair and from 24.814 to 26.999 seconds in the candidate-first pair. Each of the three measured guard counters also increased in both pairs. The full window used 1.257 and 0.725 more wall-clock seconds, respectively. The phase counters measure rank-local intervals. Their medians cannot show how much work each phase adds to the elapsed wall-clock time of the full run. [Baseline-first candidate log](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/dual-block8-clean-long/run.log) · [Baseline-first control log](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block16-clean-02-long-control/run.log) · [Candidate-first candidate log](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/dual-block8-reverse-long/run.log) · [Candidate-first control log](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/dual-block8-reverse-long-control/run.log)

With the sweep cache on, the two-block evaluator restarted at step 150, at 30.179893 model seconds, and reached step 299 at 60 model seconds. The continuation matched both the continuous candidate and the baseline restart bit for bit for numerical step records, M-I status and potential, saved fields, and checkpoint payloads. The run verifier checked four snapshot points and three complete checkpoints. [Comparison with the continuous candidate](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/dual-block8-qualified-restart-cache-1/continuous-candidate.log) · [Comparison with the baseline restart](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/dual-block8-qualified-restart-cache-1/cross-replay.log)

A second prototype shares the first accumulation between the two model epochs. Both first harmonic weights are one in the Earth64 caller. The prototype retains the first FP64 addition and all later operations in order. It returns the fallback status if either first weight differs from one. Both epochs matched the native evaluator in 288 boundary cases with negative zero in the first term. The output guards stayed intact, and the prototype returned the fallback status before it wrote output under downward rounding or a non-unit first weight. The packed replay and full Earth64 test were canceled before timing. [Boundary results](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block-width-pilot/unit-weight/boundaries.log)

The two-block evaluator also passed the dense cold-start comparison with the sweep cache off. The run reached step 299 at 60 model seconds. It matched the cache-off baseline bit for bit for numerical step records, M-I status and potential, saved fields, and checkpoint payloads. The run verifier checked seven snapshot points and six complete checkpoints. [Cold-start comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/dual-block8-qualified-dense-cache-0/comparison.log)

With the sweep cache off, the two-block evaluator also restarted at step 150, at 30.179893 model seconds, and reached step 299 at 60 model seconds. The numerical step records, M-I status and potential, saved fields, and checkpoint payloads matched both the continuous candidate and the baseline restart bit for bit. [Comparison with the continuous candidate](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/dual-block8-qualified-restart-cache-0/continuous-candidate.log) · [Comparison with the baseline restart](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/dual-block8-qualified-restart-cache-0/cross-replay.log)

A combined prototype applies first-harmonic sharing in both the shared-mask loop and the loop for unequal masks. The combined prototype passed the same 288 exact boundary cases. These tests verify arithmetic and output bounds. They give no wall-clock measurement for the combined prototype. [Boundary results](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/rotating-reference-earth64/block-width-pilot/mask-unit/boundaries.log)

The near-50% reduction closes the rotating magnetic reference study. The repository's native Earth64 benchmark builder uses the two-block evaluator. The repository build produced the same C object and patched Fortran source as the qualified build. The Fortran machine instruction bytes also matched before linking. The build paths differ in the embedded Fortran diagnostics, so the executable hashes differ. The shared-mask, first-harmonic, and combined prototypes have exact boundary results. Their speed is unverified, and they remain candidates for later review. [Native Earth64 build instructions](earth64/rotating-reference/README.md)

## Primitive halo receive order

The optional native Earth64 build maps each active stencil donor to its MPI receive slot during halo plan setup. Each exchange receives directly into the sample array and removes one copy. The map keeps the order and weights of each stencil. The build keeps the donor checks, bounded interpolation, fallback, and word checks. [Build instructions](earth64/primitive-halo/README.md)

The benchmark used an Apple M4, a 64 × 24 × 24 grid per panel, six MPI ranks, one OpenMP thread per rank, no MPI binding, and the sweep cache on. The control used the qualified two-block rotating reference. The candidate changed one Fortran object. Each run reached step 1194 at 240 model seconds. The measured interval used the step 100 and step 1194 records and covered 219.876 model seconds after startup. The pairs ran in sequence and reversed the run order.

| Run order | Control wall-clock seconds | Candidate wall-clock seconds | Wall-clock reduction | Control real-time factor | Candidate real-time factor |
|---|---:|---:|---:|---:|---:|
| Control first | 137.196 | 133.171 | 2.93% | 1.603× | 1.651× |
| Candidate first | 135.952 | 133.627 | 1.71% | 1.617× | 1.645× |

Across the full advance after setup, the median rank primitive halo total fell from 7.477 to 6.720 wall-clock seconds in the first pair and from 7.319 to 6.729 seconds in the second. The sample unpack counter fell from 0.552 and 0.543 seconds to zero. These rank-local measurements and the elapsed simulation measurement cover different intervals. [Paired measurements](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/primitive-halo-native-9OsQYK4z/coupled-results.json)

Four alternating six-rank fixture pairs measured calls 25–112 by rank maximum. The median paired wall-clock reduction was 9.68%, with a range of 4.89–16.04%. The output bytes matched on all ranks. A 12-rank radial decomposition exercised one-donor stencils, and a five-channel fixture exercised generic interpolation. Their outputs also matched. [Fixture results](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/primitive-halo-native-9OsQYK4z/fixture-results.json)

Both 240-model-second runs matched their fresh controls and the archived baseline bit for bit in numerical step records, M-I status and potential, saved fields, and checkpoint payloads. The dense cold start also matched the archive. The restart from step 150 at 30.179893 model seconds matched the continuous candidate and the archived restart through step 299 at 60 model seconds. The comparisons omit timing fields and normalize the checkpoint build fingerprint. [Dense cold-start comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/primitive-halo-native-9OsQYK4z/dense/comparison-baseline.log) · [Restart comparison with the continuous run](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/primitive-halo-native-9OsQYK4z/restart/comparison-continuous.log) · [Restart comparison with the archive](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/primitive-halo-native-9OsQYK4z/restart/comparison-baseline.log)

## Native Earth64 2× throughput trials

The native Apple M4 trials use a 64 × 24 × 24 grid per panel, six MPI ranks, one OpenMP thread per rank, no MPI binding, and the sweep cache on. Each trial starts from the same physical inputs and advances to step 1194 at 240 model seconds. The benchmark uses the step 100 and step 1194 records in `frame-steps.csv`. The window starts at 20.123761 model seconds after startup, covers 219.876239 model seconds, and includes 22 M-I updates. A real-time factor of 2× requires at most 109.938120 wall-clock seconds in that window. The control combines the two-block rotating magnetic reference with the qualified primitive halo. Each trial runs separately. The fresh two-block control matches the earlier qualified primitive halo executable in its machine instructions, constants, and C strings. Use the controls from each pair to measure the effect of a change. [Control executable sections](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/control-executable-sections.json) · [Control launch settings](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/1-dual8/launch.json)

The 16-row evaluator and the control use the same primitive halo object. The evolution objects have matching instructions, constants, and symbolic relocations. The HYDRO trial combines three passes over each plane while keeping the operation order within each cell. Its fixture matched 5,689,344 output bytes across the three plane shapes. The magnetic-wall trial calculates the fixed ghost-to-source face area ratio during setup and keeps the final normalization division in the guard call. A separate profiling build measures each sweep direction and the components of face-guard work. [Build records](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/build.json) · [Evolution object comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/evolution-object-check.json) · [HYDRO fixture](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/hydro-fused/fixture.log)

| Evaluator run order | Two-block wall-clock seconds | 16-row wall-clock seconds | Wall-clock reduction | Two-block real-time factor | 16-row real-time factor |
|---|---:|---:|---:|---:|---:|
| Two-block first | 147.477 | 145.004 | 1.68% | 1.491× | 1.516× |
| 16-row first | 147.164 | 146.096 | 0.73% | 1.494× | 1.505× |

The 16-row run used less wall-clock time in both pairs. Across steps 200–1194, the difference was 0.623 seconds in the first pair and 0.606 seconds in the second. The median rank reference phase took 8.723 and 8.853 seconds with the two-block evaluator and 8.796 and 8.908 seconds with the 16-row evaluator. The measured reference-phase wall-clock time increased by 0.6–0.8% with the 16-row evaluator. Both pairs matched bit for bit in numerical step records, M-I status and potential, saved fields, and checkpoint payloads. The four runs also matched the archived baseline. Each comparison covers three saved output points and the final checkpoint. The comparisons omit timing fields and normalize the checkpoint build fingerprint. [First pair](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/pair-1-results.json) · [Reverse pair](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/pair-2-results.json)

### Direction and guard profile

The profiling build used 148.400 wall-clock seconds and reached 1.482× real time. It matched the two-block control and the archived baseline bit for bit. It passed 608,698,368 plane-word checks on six ranks. The table gives the change in each rank-local counter between steps 100 and 1194, with the median across the six ranks. Each total sums directions on each rank before taking the median. The counters include the enabled validation checks. Use the full simulation window for elapsed speed comparisons. [Direction and guard counters](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/profile-results.json) · [Exact comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/run-profile/comparison-baseline.log)

| Direction | HYDRO prepare | HYDRO adapter and kernel | HYDRO write | BFIELD prepare | BFIELD adapter and kernel | BFIELD write |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 1.130 | 6.186 | 0.431 | 9.797 | 5.858 | 0.280 |
| 2 | 6.097 | 7.719 | 2.044 | 2.285 | 4.235 | 0.058 |
| 3 | 2.298 | 6.113 | 0.450 | 1.011 | 3.888 | 0.048 |
| All directions, wall-clock seconds | 9.526 | 20.006 | 2.923 | 13.105 | 13.978 | 0.386 |

Direction 1 accounts for about three quarters of the BFIELD plane preparation counter. Direction 2 has the largest HYDRO preparation and write counters. The magnetic wall took 2.830 wall-clock seconds by the median rank counter. Ghost-face reconstruction took 2.381 seconds, constrained transport face installation took 1.004 seconds, and outer face work took 0.520 seconds. The M-I wall-voltage refresh took 24.646–25.479 seconds across 22 updates in the two fresh controls by the rank-zero counter. [Second control M-I counters](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/2-dual8/frame-mi-updates.csv)

The direction 1 BFIELD preparation counter includes state packing, face projection, and edge background assembly. Measure these operations separately to find which one accounts for most of the 9.797 seconds. The proposed cache for the BFIELD determinant in loop 910 would affect the kernel counter. Its effect on the coupled run remains unmeasured.

### HYDRO loop fusion

The HYDRO loop-fusion run reached 240 model seconds and passed all 608,698,368 plane-word checks. It used 150.948 wall-clock seconds for the measured window, or 1.457× real time. This was 2.57% more wall-clock time than the second two-block control.

The first numerical step record difference appeared at step 11 in `divB_relative`. M-I numerical records first differed at step 50. By step 1194, the largest absolute differences in the stored state and face flux were 0.01028 and 7122.58, respectively. The saved M-I fields and checkpoint payload also differed. The archived baseline and fresh control showed the same differences. The candidate remains in the benchmark directory for review. Rebuilding both unmodified HYDRO objects reproduced their archived hashes. [Wall-clock measurement](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/run-hydro-fused/paired-results.json) · [Archived comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/run-hydro-fused/comparison-baseline.log) · [Fresh control comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/run-hydro-fused/comparison-control.log)

### Magnetic-wall face-area ratio

The first trial used Clang for the prepared magnetic-wall object. The control used GCC. The build audit reproduced the archived control object byte for byte with GCC 15. The MPI wrapper defaults to Clang on this Mac. The Clang trial used 153.957 wall-clock seconds, or 1.428× real time. Its first numerical step record difference appeared at step 9. Its final saved fields and checkpoint payload differed from the archived baseline and the fresh control. This trial changed both compiler and source. [Control object hashes](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/control-object-audit/results.json) · [Clang trial comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/run-wall-ratio/comparison-baseline.log)

The corrected trial used GCC 15.2.0 and replaced only the prepared magnetic-wall object in the link. The candidate used 153.756 wall-clock seconds, or 1.430× real time. Its median rank magnetic-wall counter was 2.907 seconds. The candidate passed all 608,698,368 plane-word checks and matched the archived baseline bit for bit in the numerical step records, M-I records and potential, three saved output points, and final checkpoint payload. [GCC build commands](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/wall-ratio-gcc/commands.json) · [GCC qualification checks](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/run-wall-ratio-gcc/verify.log) · [Exact archive comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/run-wall-ratio-gcc/comparison-baseline.log)

The fresh two-block control ran second. It used 145.893 wall-clock seconds, or 1.507× real time, and its median rank magnetic-wall counter was 2.841 seconds. The GCC candidate matched the fresh control bit for bit and used 7.863 seconds more in the measured window, a 5.39% increase in this pair. Its magnetic-wall counter increased by 0.066 seconds. The GCC trial stays in the benchmark directory. [Paired magnetic-wall measurements](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/run-wall-ratio-gcc/magnetic-wall-results.json) · [Exact fresh-control comparison](/Users/shxi/cubelfm-mac-benchmark/earth64/optimization/throughput-native-xE92Pdrc/run-wall-ratio-gcc/comparison-control.log)

The 16-row evaluator is the fastest candidate in this trial session. Its small paired gain leaves 35.066 wall-clock seconds to save for the 2× target. The evaluator, HYDRO fusion, and both magnetic-wall trials stay in the benchmark directory. This round adds the results to this report. The new runs cover cold starts. The 16-row combination and the GCC magnetic-wall candidate still need dense output and checkpoint restart checks before production use.
