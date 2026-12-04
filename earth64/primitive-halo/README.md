# Native Earth64 primitive halo

This optional build maps active stencil donors to MPI receive slots during halo plan setup. Each exchange receives directly into the sample array. Interpolation keeps the original order and weights for each stencil. The build keeps the donor checks and fallback.

## Build and run

Use Python 3.11 or later and the native macOS ARM64 MPI compilers. Set `benchmark_root` to the Earth64 `optimization` directory. Set `rotating_build` and `halo_build` to new output directories. If you already have the output of the [rotating reference builder](../rotating-reference/README.md), use that directory as `rotating_build` and start with the second command.

```sh
python3 earth64/rotating-reference/build.py "$benchmark_root" "$rotating_build"
python3 earth64/primitive-halo/build.py "$rotating_build" "$halo_build"
python3 "$benchmark_root/run-native.py" --long-validation --sweep-cache 1 \
  --executable "$halo_build/earth64_primitive_halo" "$run_output"
python3 "$benchmark_root/verify-run.py" native "$run_output" \
  --executable "$halo_build/earth64_primitive_halo"
```

The builder checks the Earth64 halo source hash and writes the patched source, object, executable, and build record to `halo_build`. It reuses the link inputs from the rotating reference build and replaces the halo object. Keep the qualified benchmark tree and rotating reference build available when running the builder.

For exact comparison, use `compare.py` from the benchmark tree with a baseline that has the same sweep-cache and output settings. For timing, use steps 100–1194. See the [performance review](../../PERFORMANCE_REVIEW.md#primitive-halo-receive-order) for the measured setup and results.
