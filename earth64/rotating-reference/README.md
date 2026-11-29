# Native Earth64 rotating magnetic reference

This build uses the two-block evaluator for the rotating magnetic reference on native macOS ARM64. It evaluates two adjacent 8-row coefficient blocks in one harmonic loop and reuses the coefficients for two consecutive model epochs. The paired evaluator skips columns that contain only positive zero when its floating-point control and weight checks pass. It keeps the original FP64 order for the other terms and keeps the original quadrature divisions. The solver uses a saved epoch only when the model-time word and step count match. It discards the saved epoch when it restores a checkpoint.

## Build and run

Use Python 3.11 or later, the native Clang and MPI compilers, and the qualified Earth64 benchmark tree. Set `benchmark_root` to the `earth64/optimization` directory. This directory must contain the `plane-layout-native` build and the `sweep-profile-native/commands.json` compiler record. The builder checks the hash of the baseline evolution source and records the hashes of the selected build inputs. It writes the patched source and the new executable in a new output directory.

```sh
python3 build.py "$benchmark_root" "$build_output"
python3 "$benchmark_root/run-native.py" --long-validation --sweep-cache 1 \
  --executable "$build_output/earth64_rotating_reference" "$run_output"
python3 "$benchmark_root/verify-run.py" native "$run_output" \
  --executable "$build_output/earth64_rotating_reference"
```

For an exact comparison, use a baseline with the same sweep-cache setting and the same cold-start or restart configuration. Use `compare.py` from the benchmark tree. See the [performance review](../../PERFORMANCE_REVIEW.md) for the measured configuration and results.

The command runs to 240 model seconds. For the reference-phase benchmark, measure steps 100–1194 and take the median of the six rank totals. The full-window real-time factor divides model seconds by wall-clock seconds over the same steps.

On the six-rank Apple M4 benchmark, the median rank reference phase used 49.81% and 50.18% less wall-clock time in the two run orders. The full simulation ran slightly slower in both pairs. Both 240-model-second comparisons matched the baseline bit for bit.
