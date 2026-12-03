"""Check physical core use and the global mesh from Sugon launch logs."""
import argparse
import csv
import json
from math import isfinite, prod
from pathlib import Path
import re


BINDING = re.compile(r'^\[([^:\]]+):\d+\] MCW rank (\d+) bound to (.+?): ')
CORE = re.compile(r'socket (\d+)\[core (\d+)\[hwt [^\]]+\]\]')
EFFECTIVE_BINDING = re.compile(r'^CUBE_(OMPI_)?CPU_BINDING (\S+) (\d+)((?: \d+ \d+)+)\s*$')
LAYOUT = re.compile(
    r'^CUBE_RUNTIME_LAYOUT ranks=(\d+) dims=(\d+) (\d+) (\d+) +'
    r'local=(\d+) (\d+) (\d+) +Boris_CA_km_s=\s*(\S+)'
)


def measured_grid(case, dims, local):
    profile = case / 'frame-guards-profile.csv'
    if not profile.is_file():
        return [tiles * extent for tiles, extent in zip(dims, local)]
    partitions = [{} for _ in dims]
    seen = set()
    ranks_per_panel = prod(dims)
    with profile.open() as stream:
        for row in csv.DictReader(stream):
            rank, face = int(row['rank']), int(row['face'])
            if rank in seen or not 0 <= rank < 6 * ranks_per_panel or face != rank // ranks_per_panel:
                raise ValueError(f'Invalid or duplicate mesh rank {rank} in {profile}')
            seen.add(rank)
            offset = rank % ranks_per_panel
            radial, angular = divmod(offset, dims[1] * dims[2])
            coords = (radial, *divmod(angular, dims[2]))
            for axis, label in enumerate('ijk'):
                first, width = int(row[f'first_{label}']), int(row[f'local_{label}'])
                interval = (first, width)
                if width <= 0 or (rank == 0 and width != local[axis]):
                    raise ValueError(f'Mesh rank {rank} has invalid extent in {profile}')
                if partitions[axis].setdefault(coords[axis], interval) != interval:
                    raise ValueError(f'Inconsistent mesh intervals in {profile}')
    if len(seen) != 6 * ranks_per_panel:
        raise ValueError(f'Incomplete mesh rank coverage in {profile}')
    grid = []
    for axis, intervals in enumerate(partitions):
        end = 0
        for coord in range(dims[axis]):
            first, width = intervals[coord]
            if first != end:
                raise ValueError(f'Noncontiguous mesh intervals in {profile}')
            end += width
        grid.append(end)
    return grid


def inspect(case, cores, allow_mixed=False, expected_grid=(64, 24, 24)):
    by_rank = {}
    binding_sources = set()
    layout = None
    with (case / 'model.log').open() as stream:
        for line in stream:
            binding = BINDING.match(line)
            if binding:
                node, number, mask = binding.groups()
                rank = int(number)
                physical = {(node, int(socket), int(core)) for socket, core in CORE.findall(mask)}
                binding_sources.add('openmpi')
            elif line.startswith(('CUBE_CPU_BINDING ', 'CUBE_OMPI_CPU_BINDING ')):
                effective = EFFECTIVE_BINDING.fullmatch(line)
                if not effective:
                    raise ValueError(f'Malformed effective rank binding in {case}')
                openmpi, node, number, mask = effective.groups()
                rank = int(number)
                ids = list(map(int, mask.split()))
                physical = {(node, package, core) for package, core in zip(ids[::2], ids[1::2])}
                binding_sources.add('openmpi-effective-affinity' if openmpi else 'slurm-effective-affinity')
            else:
                physical = None
            if physical is not None:
                if not physical or rank in by_rank:
                    raise ValueError(f'Invalid or duplicate binding for rank {rank} in {case}')
                by_rank[rank] = physical
            runtime = LAYOUT.match(line)
            if runtime:
                if layout is not None:
                    raise ValueError(f'Duplicate runtime layout in {case}')
                layout = runtime.groups()
    if layout is None:
        raise ValueError(f'Missing runtime layout in {case}')
    ranks, *sizes, boris = layout
    ranks = int(ranks)
    if ranks < 1 or set(by_rank) != set(range(ranks)):
        raise ValueError(f'Expected binding for every rank in {case}')
    if len(binding_sources) != 1:
        raise ValueError(f'Expected a single physical core ID format in {case}')
    bound = set().union(*by_rank.values())
    sizes = [int(value) for value in sizes]
    if any(size <= 0 for size in sizes) or ranks != 6 * prod(sizes[:3]):
        raise ValueError(f'Invalid rank or tile dimensions in {case}')
    grid = measured_grid(case, sizes[:3], sizes[3:])
    rank_core_counts = [len(by_rank[rank]) for rank in range(ranks)]
    widths = set(rank_core_counts)
    if cores < 1 or sum(rank_core_counts) != cores or len(bound) != cores:
        raise ValueError(f'Expected {cores} distinct physical cores across the ranks in {case}')
    if not allow_mixed and len(widths) != 1:
        raise ValueError(f'Expected uniform rank binding in {case}')
    if tuple(grid) != tuple(expected_grid):
        raise ValueError(f'Unexpected global panel grid {grid} in {case}, expected {list(expected_grid)}')
    boris = float(boris)
    if not isfinite(boris) or boris <= 0:
        raise ValueError(f'Invalid Boris speed in {case}')
    report = {
        'physical_cores': len(bound),
        'binding_source': next(iter(binding_sources)),
        'cpu_pool': [{'node': node, 'socket': socket, 'core': core}
                     for node, socket, core in sorted(bound)],
        'nodes': sorted({node for node, _, _ in bound}),
        'ranks': ranks,
        'cores_per_rank': rank_core_counts[0] if len(widths) == 1 else None,
        'rank_grid_per_panel': sizes[:3],
        'global_cells_per_panel': grid,
        'boris_speed_km_s': boris,
    }
    if allow_mixed:
        report['rank_core_counts'] = rank_core_counts
    return report


def compare_binding(baseline, candidate, cores, allow_mixed=False, expected_grid=(64, 24, 24)):
    a, b = (inspect(case, cores, allow_mixed, expected_grid) for case in (baseline, candidate))
    for key in ('binding_source', 'cpu_pool', 'global_cells_per_panel', 'boris_speed_km_s'):
        if a[key] != b[key]:
            raise ValueError(f'Benchmark binding or problem mismatch for {key}')
    return {'baseline': a, 'candidate': b}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path)
    parser.add_argument('--match', type=Path, help='require this case to use the same CPU pool and mesh')
    parser.add_argument('--cores', required=True, type=int)
    parser.add_argument('--grid', nargs=3, type=int, metavar=('RADIAL', 'ANGULAR_A', 'ANGULAR_B'),
                        default=(64, 24, 24), help='expected global panel extents')
    parser.add_argument('--allow-mixed', action='store_true',
                        help='allow different physical core counts among ranks in a launch')
    args = parser.parse_args()
    if args.match is None:
        report = inspect(args.case, args.cores, args.allow_mixed, args.grid)
    else:
        report = compare_binding(args.match, args.case, args.cores, args.allow_mixed, args.grid)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
