"""Record a rank's effective physical CPU affinity, then exec the model."""

import argparse
import os
from pathlib import Path
import socket


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--openmpi', type=int, metavar='CORES_PER_RANK',
                        help='use the Open MPI rank ID and verify this many cores per rank')
    parser.add_argument('command', nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if not args.command or (args.openmpi is not None and args.openmpi < 1):
        parser.error('expected an executable and a positive core count')
    if args.openmpi is None:
        rank = int(os.environ['SLURM_PROCID'])
        expected = int(os.environ['SLURM_CPUS_PER_TASK'])
        tag = 'CUBE_CPU_BINDING'
    else:
        rank = int(os.environ['OMPI_COMM_WORLD_RANK'])
        expected = args.openmpi
        tag = 'CUBE_OMPI_CPU_BINDING'
    cpus = os.sched_getaffinity(0)
    if len(cpus) != expected:
        raise ValueError(f'Unexpected effective affinity for rank {rank}: {sorted(cpus)}')
    cores = set()
    for cpu in cpus:
        directory = Path(f'/sys/devices/system/cpu/cpu{cpu}/topology')
        package = int((directory / 'physical_package_id').read_text())
        core = int((directory / 'core_id').read_text())
        if package < 0 or core < 0:
            raise ValueError(f'Missing physical topology for CPU {cpu}')
        cores.add((package, core))
    if len(cores) != len(cpus):
        raise ValueError(f'Rank {rank} shares a physical core between logical CPUs')
    locations = ' '.join(f'{package} {core}' for package, core in sorted(cores))
    os.write(1, f'{tag} {socket.gethostname()} {rank} {locations}\n'.encode('ascii'))
    os.execv(args.command[0], args.command)


if __name__ == '__main__':
    main()
