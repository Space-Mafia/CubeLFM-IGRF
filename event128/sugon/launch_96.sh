#!/bin/bash
set -euo pipefail

if [[ $# -lt 4 || $2 != -np || $3 != 96 ]]; then
    printf 'Usage: %s {local|ofi} -np 96 EXECUTABLE [ARGS...]\n' "$0" >&2
    exit 2
fi

case "$1" in
    local) transport=(--mca pml ob1 --mca btl self,vader) ;;
    ofi) transport=(--mca pml cm --mca mtl ofi --mca mtl_ofi_provider_include psm2) ;;
    *) printf 'Unknown MPI transport: %s\n' "$1" >&2; exit 2 ;;
esac
shift 3

here=$(cd -- "$(dirname -- "$0")" && pwd -P)
binding="$here/../../earth64/linux-scale/slurm_rank_binding.py"
exec mpirun --mca plm slurm "${transport[@]}" --mca oob_tcp_if_include ib0 \
    --nooversubscribe --map-by ppr:12:numa --bind-to core -np 96 \
    "${HDF5_ROOT:?Set HDF5_ROOT to the Anaconda installation}/bin/python3" \
    "$binding" --openmpi 1 "$@"
