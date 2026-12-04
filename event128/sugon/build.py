"""Rebuild the experimental Earth128 candidate for a Sugon rank layout."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RECIPES = REPO / 'earth64/linux-scale'
REVISION = '90ef0d241ec8f6a6b34d3672b88267ae2629160d'
BASELINE = 'cb1289fb4f235f9cbd9f30d24bf705780330af93'
RADIAL_TILE_BY_RANKS = {96: 32, 192: 16}


def run(*args, **kwargs):
    subprocess.run(args, check=True, **kwargs)


def make_wrapper(path, compiler, precedence, extra_link_args=()):
    command = shlex.join([compiler, precedence])
    lines = ['#!/bin/bash', 'set -euo pipefail']
    if extra_link_args:
        extra = shlex.join(extra_link_args)
        lines += ['if [[ "${!#}" == cube_event128 ]]; then',
                  f'    exec {command} "$@" {extra}', 'fi']
    lines.append(f'exec {command} "$@"')
    path.write_text('\n'.join(lines) + '\n')
    path.chmod(0o755)


def build_sweep_bundles(out, compiler, radial_tile):
    sys.path.insert(0, str(RECIPES))
    from sweep_workers import build_compact_sweeps

    bundles = out / 'shape-bundles'
    bundles.mkdir()
    shapes = ((radial_tile, 24), (24, radial_tile), (24, 24))
    objects = []
    for ni, nj in shapes:
        obj = build_compact_sweeps(
            REPO, bundles / f'{ni}x{nj}', compiler, plane_limits=(ni, nj),
            direct_arrays=True, direct_stencils=True, fused_limiters=True,
            bfield_avx2=True, prefix=f'earth128_{ni}_{nj}_',
        )
        objects.append(str(obj))
    dispatch = bundles / 'dispatch.o'
    dispatch_source = HERE / 'sweep_dispatch.c'
    if radial_tile != 16:
        # Match the radial-extent checks, bundle symbols, and shape diagnostics.
        dispatch_text = re.sub(r'(?<![0-9])16(?![0-9])', str(radial_tile), dispatch_source.read_text())
        dispatch_source = bundles / 'sweep_dispatch.c'
        dispatch_source.write_text(dispatch_text)
    run(str(compiler.with_name('gcc')), '-O3', '-std=c11', '-Wall', '-Wextra', '-Werror',
        '-c', str(dispatch_source), '-o', str(dispatch))
    return [str(dispatch), *objects, '-Wl,--wrap=lfm_cube_hydro_flux_', '-Wl,--wrap=lfm_cube_bfield_']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path, help='new build workspace')
    parser.add_argument('--jobs', type=int, default=8)
    parser.add_argument('--ranks', type=int, choices=RADIAL_TILE_BY_RANKS, default=192,
                        help='MPI ranks for the staged launcher and solver')
    parser.add_argument('--startup-batches', action='store_true',
                        help='include the experimental Earth128 startup quadrature paths')
    parser.add_argument('--tuned-flow', action='store_true',
                        help='include the one-node optimization stack measured in job 29739124')
    parser.add_argument('--fast-output-flow', action='store_true',
                        help='include overlapped HYDRO base exchange and libdeflate output')
    parser.add_argument('--baseline', action='store_true',
                        help='build the baseline commit with the one-node Earth128 layout')
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    if args.baseline and (args.ranks != 96 or args.startup_batches or args.tuned_flow or args.fast_output_flow):
        parser.error('--baseline requires --ranks 96 and takes no optimization flags')
    if args.tuned_flow and (args.ranks != 96 or not args.startup_batches):
        parser.error('--tuned-flow requires --ranks 96 --startup-batches')
    if args.fast_output_flow and not args.tuned_flow:
        parser.error('--fast-output-flow requires --tuned-flow')
    if args.fast_output_flow and not os.environ.get('HDF5_ROOT'):
        parser.error('--fast-output-flow requires HDF5_ROOT with libdeflate headers and library')
    out = args.directory.resolve()
    out.mkdir()
    staged = out / 'source'
    staged.mkdir()
    archive = out / 'source.tar'
    revision = BASELINE if args.baseline else REVISION
    with archive.open('wb') as stream:
        run('git', 'archive', revision, 'event128', 'source', 'headers', cwd=REPO, stdout=stream)
    run('tar', '-xf', str(archive), '-C', str(staged))
    archive.unlink()
    patches = [HERE / ('baseline-96.patch' if args.baseline else 'optimized.patch')]
    if args.startup_batches:
        patches.append(HERE / 'startup-batches.patch')
    if args.ranks == 96 and not args.baseline:
        patches.append(HERE / 'one-node.patch')
    if args.tuned_flow:
        patches.append(HERE / 'tuned-flow.patch')
    if args.fast_output_flow:
        patches.append(HERE / 'fast-output-flow.patch')
    for patch in patches:
        run('patch', '--batch', '--fuzz=0', '-p1', '-i', str(patch), cwd=staged)
    compiler = Path(shutil.which('gfortran')).resolve()
    link_args = [] if args.baseline else build_sweep_bundles(out, compiler, RADIAL_TILE_BY_RANKS[args.ranks])
    mpi_c, mpi_f = (shutil.which(name) for name in ('mpicc', 'mpifort'))
    if not mpi_c or not mpi_f:
        raise RuntimeError('Load the Sugon Open MPI and GCC modules before building')
    mpi_include = subprocess.check_output([mpi_c, '--showme:incdirs'], text=True).split()[0]
    mpi_lib = subprocess.check_output([mpi_f, '--showme:libdirs'], text=True).split()[0]
    cc, fc = out / 'mpicc-openmpi', out / 'mpifort-shaped'
    make_wrapper(cc, mpi_c, '-I' + mpi_include)
    make_wrapper(fc, mpi_f, '-L' + mpi_lib, link_args)
    build = out / 'build'
    run(sys.executable, str(staged / 'event128/build.py'), str(build), '--jobs', str(args.jobs),
        env=dict(os.environ, MPICC=str(cc), MPIFC=str(fc)))
    binary = build / 'cube_event128'
    libraries = subprocess.check_output(['ldd', str(binary)], text=True)
    (out / 'libraries.txt').write_text(libraries)
    if 'libmpi.so.40' not in libraries or 'libmpi.so.12' in libraries or 'not found' in libraries:
        raise RuntimeError('Expected a complete Open MPI link')
    if args.fast_output_flow:
        codec_root = Path(os.environ['HDF5_ROOT']).resolve()
        encoder = out / 'encode.so'
        run(str(compiler.with_name('gcc')), '-O3', '-fPIC', '-shared',
            '-I' + str(codec_root / 'include'), str(staged / 'event128/runtime/encode.c'),
            '-L' + str(codec_root / 'lib'), '-Wl,-rpath,' + str(codec_root / 'lib'),
            '-ldeflate', '-o', str(encoder))
    receipt = {'base_revision': revision, 'mpi_ranks': args.ranks,
               'patch_sha256': hashlib.sha256(patches[0].read_bytes()).hexdigest(),
               'executable_sha256': hashlib.sha256(binary.read_bytes()).hexdigest()}
    if args.baseline:
        receipt['benchmark_job'] = 29741075
    elif args.ranks == 192:
        receipt['benchmark_job'] = 29731881
    else:
        receipt['one_node_patch_sha256'] = hashlib.sha256((HERE / 'one-node.patch').read_bytes()).hexdigest()
        if args.startup_batches:
            receipt['benchmark_job'] = 29735889
    if args.startup_batches:
        receipt['startup_patch_sha256'] = hashlib.sha256(patches[1].read_bytes()).hexdigest()
    if args.tuned_flow:
        receipt['tuned_flow_patch_sha256'] = hashlib.sha256((HERE / 'tuned-flow.patch').read_bytes()).hexdigest()
        receipt['benchmark_job'] = 29739124
    if args.fast_output_flow:
        receipt['fast_output_flow_patch_sha256'] = hashlib.sha256(patches[-1].read_bytes()).hexdigest()
        receipt['encoder_sha256'] = hashlib.sha256(encoder.read_bytes()).hexdigest()
        receipt['benchmark_job'] = 29741075
    (out / 'receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')


if __name__ == '__main__':
    main()
