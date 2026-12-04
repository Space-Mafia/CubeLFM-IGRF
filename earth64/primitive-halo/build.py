"""Build the receive-order primitive halo for the qualified native Earth64 solver."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import shlex
import shutil
import subprocess

HALO = Path('units/event/lfm_cube_mpi/lfm_cube_mpi.f90')
BASE_SHA256 = 'be171ce824afb657f2d639227740048d3586b6ec15bfd3b7fcb91a2cd3d83814'


def sha256(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('qualified_build', type=Path, help='output of the rotating-reference builder')
    parser.add_argument('output', type=Path, help='new directory for the halo build')
    args = parser.parse_args()
    if (platform.system(), platform.machine()) != ('Darwin', 'arm64'):
        parser.error('This build requires native macOS ARM64.')

    qualified = args.qualified_build.resolve()
    output = args.output.resolve()
    receipt_path = qualified / 'build.json'
    receipt = json.loads(receipt_path.read_text())
    control = qualified / 'earth64_rotating_reference'
    if sha256(control) != receipt['executable_sha256']:
        parser.error(f'The executable does not match {receipt_path}.')
    build = Path(receipt['build_directory'])
    baseline = build / HALO
    if sha256(baseline) != BASE_SHA256:
        parser.error(f'Unexpected halo source in {baseline}.')
    link = receipt['commands'][-1].copy()
    recipe, = [shlex.split(line) for line in (build / 'Makefile').read_text().splitlines()
               if line.startswith('\tmpifort ') and f'-c {HALO} ' in line]
    if any(command[0] != 'mpifort' or command[-2] != '-o' for command in (recipe, link)):
        parser.error('Unexpected native Earth64 command format.')
    if not {'-ffp-contract=off', '-fno-fast-math'} <= set(recipe):
        parser.error('The Fortran command must preserve the baseline FP64 operations.')

    patch = Path(__file__).resolve().with_name('receive-order.patch')
    output.mkdir()
    modules = output / 'modules'
    modules.mkdir()
    source = output / HALO.name
    shutil.copyfile(baseline, source)
    candidate = output / HALO.with_suffix('.o').name
    executable = output / 'earth64_primitive_halo'
    recipe[recipe.index('-Jmodules')] = f'-J{modules}'
    recipe[recipe.index('-c') + 1] = str(source)
    recipe[-1] = str(candidate)
    link[link.index(str(HALO.with_suffix('.o')))] = str(candidate)
    link = [f'-Wl,-map,{output / "model.map"}' if arg.startswith('-Wl,-map,') else arg for arg in link]
    link[-1] = str(executable)
    commands = [recipe, link]
    with (output / 'build.log').open('w') as log:
        subprocess.run(['patch', '--batch', '--forward', '--fuzz=0', '-i', str(patch), str(source)],
                       cwd=output, stdout=log, stderr=subprocess.STDOUT, check=True)
        for command in commands:
            subprocess.run(command, cwd=build, stdout=log, stderr=subprocess.STDOUT, check=True)
    inputs = [receipt_path, control, baseline, patch, build / 'Makefile']
    inputs.extend(build / arg for arg in link[1:] if arg.endswith(('.o', '.a')) and arg != str(candidate))
    result = {'build_directory': str(build), 'commands': commands,
              'input_sha256': {str(path): sha256(path) for path in inputs},
              'patched_source_sha256': sha256(source),
              'halo_object_sha256': sha256(candidate),
              'executable_sha256': sha256(executable)}
    (output / 'build.json').write_text(json.dumps(result, indent=2) + '\n')
    print(executable)


if __name__ == '__main__':
    main()
