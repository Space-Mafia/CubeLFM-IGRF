"""Build the rotating reference in the qualified native Earth64 build tree."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import shutil
import subprocess


EVOLUTION = 'units/event/lfm_cube_evolution/lfm_cube_evolution.f90'
EVALUATOR_OBJECT = 'units/event/contiguous_lossless_reference/contiguous_lossless_reference.o'
BASE_SOURCE_SHA256 = 'fe7c18a47b42b3c0ea55570c6942c7c28c5fa42efaf11cde8e8b4b847a1143ac'


def sha256(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('benchmark_root', type=Path, help='Earth64 optimization directory')
    parser.add_argument('output', type=Path, help='new directory for build outputs')
    args = parser.parse_args()
    if (platform.system(), platform.machine()) != ('Darwin', 'arm64'):
        parser.error('This build requires native macOS ARM64.')

    source = Path(__file__).resolve().parent
    root = args.benchmark_root.resolve()
    output = args.output.resolve()
    stage = root / 'plane-layout-native'
    build = stage / 'build'
    base_source = build / EVOLUTION
    if sha256(base_source) != BASE_SOURCE_SHA256:
        parser.error(f'Unexpected evolution source in {base_source}.')

    compile_manifest = root / 'sweep-profile-native/commands.json'
    link_manifest = stage / 'commands.json'
    compile_fortran, _ = json.loads(compile_manifest.read_text())
    link = json.loads(link_manifest.read_text())[-1]
    for command in (compile_fortran, link):
        if command[0] != 'mpifort' or command[-2] != '-o':
            parser.error('Unexpected native Earth64 command format.')
    if not {'-ffp-contract=off', '-fno-fast-math'} <= set(compile_fortran):
        parser.error('The Fortran command must preserve the baseline FP64 operations.')

    output.mkdir()
    modules = output / 'modules'
    modules.mkdir()
    evolution = output / Path(EVOLUTION).name
    patch = source / 'rotating-reference.patch'
    evaluator = source / 'rotating_reference.c'
    executable = output / 'earth64_rotating_reference'
    shutil.copyfile(base_source, evolution)
    subprocess.run(['patch', '--batch', '--forward', '--fuzz=0', '-p1', '-i', str(patch)], cwd=output, check=True)

    fortran_object = str(evolution.with_suffix('.o'))
    c_object = str(output / 'rotating_reference.o')
    compile_fortran[compile_fortran.index('-Jmodules')] = f'-J{modules}'
    compile_fortran[compile_fortran.index(EVOLUTION)] = str(evolution)
    compile_fortran[-1] = fortran_object
    compile_c = ['/usr/bin/clang', '-O3', '-std=gnu11', '-ffp-contract=off', '-fno-fast-math',
                 '-c', str(evaluator), '-o', c_object]
    link[link.index(str(Path(EVOLUTION).with_suffix('.o')))] = fortran_object
    link[link.index(EVALUATOR_OBJECT)] = c_object
    link[link.index('-Wl,-map,model.map')] = f'-Wl,-map,{output / "model.map"}'
    link[-1] = str(executable)

    commands = [compile_fortran, compile_c, link]
    with (output / 'build.log').open('w') as log:
        for command in commands:
            subprocess.run(command, cwd=build, stdout=log, stderr=subprocess.STDOUT, check=True)

    inputs = [base_source, compile_manifest, link_manifest, patch, evaluator]
    inputs.extend(build / arg for arg in link[1:] if arg.endswith(('.o', '.a')) and not Path(arg).is_absolute())
    receipt = {'build_directory': str(build), 'commands': commands,
               'input_sha256': {str(path): sha256(path) for path in inputs},
               'executable_sha256': sha256(executable)}
    (output / 'build.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print(executable)


if __name__ == '__main__':
    main()
