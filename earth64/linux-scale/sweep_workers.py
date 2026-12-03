"""Prepare isolated native sweep workers from the verified Sugon objects."""
import hashlib
import json
from pathlib import Path
import re
import subprocess


OBJECTS = (
    'finite_bfield_wrapper.o', 'finite_screen.o', 'native_hydro_avx2.o',
    'native_bfield_BDIFFUSE.o', 'frame_cache_wrapper.o', 'frame_validation_cache.o',
)
MEMBERS = (
    'lfm_legacy_scratch', 'native_high', 'native_clip', 'native_pdm',
    'native_mijset', 'native_derco', 'native_high2', 'native_xbhi', 'native_ybhi',
    'native_pdm2', 'native_ipdm', 'native_jpdm', 'native_iclip', 'native_jclip',
)
STENCIL_UNITS = ('native_high', 'native_high2', 'native_xbhi', 'native_ybhi')
# Each bundle closes over every mutable Fortran and C symbol in the sweep.
# The only shared dependencies are these runtime routines.
RUNTIME_SYMBOLS = {
    '_gfortran_ieee_procedure_entry', '_gfortran_ieee_procedure_exit',
    '_gfortran_runtime_error_at', '_gfortran_st_write', '_gfortran_st_write_done',
    '_gfortran_transfer_array_write', 'fegetround', 'free', 'malloc', 'memcmp',
    'memcpy', 'memmove', 'memset',
}


def create_dispatcher(path, workers, fixed_bfield):
    code = []
    routines = [('hydro_flux', 17), ('bfield', 15)]
    if fixed_bfield:
        routines.append(('bfield_fixed', 17))
    for routine, count in routines:
        name = 'lfm_cube_' + routine + '_'
        arguments = ', '.join('void *arg' + str(i) for i in range(count))
        types = ', '.join(['void *'] * count)
        parameters = ', '.join('arg' + str(i) for i in range(count))
        entries = [f'worker_{i}_{name}' for i in range(workers)]
        code.extend(f'extern void {entry}({types});' for entry in entries)
        code.extend([
            f'void private_{name}(const int *worker, {arguments}) {{',
            f'    static void (*const dispatch[])({types}) = {{',
            *(f'        {entry},' for entry in entries),
            '    };',
            f'    dispatch[*worker]({parameters});',
            '}',
            '',
        ])
    path.write_text('\n'.join(code))


def build_direct_stencils(repository, output, compiler, archive):
    output.mkdir()
    commands = [['patch', '--batch', '--fuzz=0', '-p1', '-i',
                 str(Path(__file__).with_name('direct-sweep-stencils.patch'))]]
    objects = {}
    contract = archive.parent.parent / 'source/profiles/deep-tail-256/source/compat/legacy_contract'
    for unit in STENCIL_UNITS:
        source = repository / 'event128/native/lfm_cube_native_hydro' / (unit + '.F')
        original = source.read_bytes()
        receipt = json.loads((archive.parent / (unit + '.receipt.json')).read_text())
        if hashlib.sha256(original).hexdigest() != receipt['output_sha256']:
            raise ValueError(f'Archived stencil source digest mismatch: {source}')
        (output / source.name).write_bytes(original)
        obj = output / (source.name + '.o')
        objects[obj.name] = obj
        commands.append([str(compiler), '-I'+str(archive.parent / 'hydro_contract'),
                         '-I'+str(contract), '-O3', '-cpp', '-ffixed-line-length-none',
                         '-std=legacy', '-fno-align-commons', '-fdefault-real-8',
                         '-fdefault-double-8', '-fcheck=all', '-fbacktrace',
                         '-ffpe-trap=invalid,zero,overflow', '-fcheck=all,no-bounds',
                         '-mavx2', '-mtune=znver2', '-mprefer-vector-width=256',
                         '-ffp-contract=off', '-fno-fast-math', '-c', source.name, '-o', obj.name])
    (output / 'commands.json').write_text(json.dumps(commands, indent=2) + '\n')
    with (output / 'build.log').open('w') as log:
        for command in commands:
            subprocess.run(command, cwd=output, stdout=log, stderr=subprocess.STDOUT, check=True)
    return objects


def build_fixed_bfield(repository, output, inputs):
    output.mkdir()
    recipes = Path(__file__).resolve().parent
    commands = [['patch', '--batch', '--fuzz=0', '-p1', '-i',
                 str(recipes / 'fixed-bfield-kernel.patch')]]
    units = [
        ('native_bfield_BDIFFUSE.o', 'COMPILE_NEW_HALF_KERNEL.receipt.json',
         'source/native_bfield_BDIFFUSE/native_bfield_BDIFFUSE.F', 'bfield_fixed.F'),
        ('finite_bfield_wrapper.o', 'COMPILE_NEW_WRAPPER.receipt.json',
         'source/finite_bfield_wrapper/lfm_cube_native_bfield_finite_scan.F', 'fixed_wrapper.F'),
    ]
    objects = []
    for object_name, receipt_name, source_path, staged_name in units:
        archived = next(path for path in inputs if path.name == object_name)
        receipt = json.loads((archived.parent / receipt_name).read_text())
        command = receipt['command']
        source = (repository / source_path).read_bytes()
        if source != Path(command[-3]).read_bytes():
            raise ValueError(f'Archived BFIELD source differs from {source_path}')
        staged = output / staged_name
        staged.write_bytes(source)
        obj = staged.with_suffix('.o')
        command[-3] = str(staged)
        command[-1] = str(obj)
        commands.append(command)
        objects.append(obj)
    (output / 'commands.json').write_text(json.dumps(commands, indent=2) + '\n')
    with (output / 'build.log').open('w') as log:
        for command in commands:
            subprocess.run(command, cwd=output, stdout=log, stderr=subprocess.STDOUT, check=True)
    return objects


def build_sweep_workers(repository, output, compiler, workers, replacements=None, fixed_bfield=()):
    """Return the sweep worker link objects. The caller owns the output path."""
    if not 1 <= workers <= 16:
        raise ValueError('Sugon sweep workers must be between 1 and 16')
    output.mkdir()
    manifest = json.loads((repository / 'BUILD_DEPENDENCIES.json').read_text())
    digests = manifest['libraries'] | manifest['objects']
    objects = {Path(p).name: Path(p) for p in manifest['objects']}
    sources = [objects[name] for name in OBJECTS]
    archive = next(Path(p) for p in manifest['libraries']
                   if Path(p).name == 'liblfm_cube_native_hydro.a')
    for path in (archive, *sources):
        if hashlib.sha256(path.read_bytes()).hexdigest() != digests[str(path)]:
            raise ValueError(f'Archive digest mismatch: {path}')

    replacements = replacements or {}
    members = []
    for name in MEMBERS:
        member = name + '.F.o'
        if member in replacements:
            members.append(str(replacements[member]))
        else:
            (output / member).write_bytes(subprocess.check_output(['ar', 'p', str(archive), member]))
            members.append(member)
    bundle = 'sweep-bundle.o'
    link = ['ld', '-r', '-o', bundle, *map(str, sources), *members, *map(str, fixed_bfield)]
    subprocess.run(link, cwd=output, check=True)
    undefined = subprocess.check_output(['nm', '-u', bundle], cwd=output, text=True)
    unknown = {line.split()[-1] for line in undefined.splitlines()} - RUNTIME_SYMBOLS
    if unknown:
        raise ValueError(f'Unresolved sweep dependencies: {sorted(unknown)}')
    defined = subprocess.check_output(['nm', '-g', '--defined-only', bundle], cwd=output, text=True)
    symbols = [line.split()[-1] for line in defined.splitlines()]

    worker_objects = []
    commands = [link]
    for worker in range(workers):
        mapping = output / f'worker-{worker}.symbols'
        mapping.write_text(''.join(f'{name} worker_{worker}_{name}\n' for name in symbols))
        obj = output / f'worker-{worker}.o'
        commands.append(['objcopy', '--redefine-syms='+mapping.name, bundle, obj.name])
        worker_objects.append(obj)
    create_dispatcher(output / 'dispatch.c', workers, bool(fixed_bfield))
    dispatcher = output / 'dispatch.o'
    commands.append([str(compiler), '-O2', '-std=c11', '-c', 'dispatch.c', '-o', dispatcher.name])
    for command in commands[1:]:
        subprocess.run(command, cwd=output, check=True)
    (output / 'commands.json').write_text(json.dumps(commands, indent=2) + '\n')
    return [dispatcher, *worker_objects]


def build_compact_sweeps(repository, output, compiler, *, direct_stencils=False, fused_limiters=False,
                         plane_limits=(16, 16), direct_arrays=False, prefix='compact_', bfield_avx2=False):
    """Rebuild the single-worker native bundle with 16-cell plane limits."""
    output.mkdir()
    dependencies = json.loads((repository / 'BUILD_DEPENDENCIES.json').read_text())
    objects = {Path(path).name: Path(path) for path in dependencies['objects']}
    archive = next(Path(path) for path in dependencies['libraries']
                   if Path(path).name == 'liblfm_cube_native_hydro.a')
    contract = archive.parent / 'hydro_contract'
    parameters = (contract / 'param.inc').read_text()
    for dimension, limit in zip(('LI', 'LJ'), plane_limits, strict=True):
        parameters, changed = re.subn(rf'\b{dimension}=64\b', f'{dimension}={limit}', parameters)
        if changed != 1:
            raise ValueError(f'Unexpected legacy plane bound for {dimension}')
    (output / 'param.inc').write_text(parameters)
    wrappers = (
        ('native_hydro_avx2.o', 'source/native_hydro_avx2/native_hydro.F',
         'BUILD_CANDIDATE.receipt.json'),
        ('native_bfield_BDIFFUSE.o', 'source/native_bfield_BDIFFUSE/native_bfield_BDIFFUSE.F',
         'COMPILE_NEW_HALF_KERNEL.receipt.json'),
        ('frame_cache_wrapper.o', 'source/frame_cache_wrapper/lfm_cube_native_hydro_frame_cache.F',
         'COMPILE_NEW_FRAME_CACHE_WRAPPER.receipt.json'),
        ('finite_bfield_wrapper.o', 'source/finite_bfield_wrapper/lfm_cube_native_bfield_finite_scan.F',
         'COMPILE_NEW_WRAPPER.receipt.json'),
    )
    commands = []
    staged_units = set()
    if direct_stencils:
        commands.append(['patch', '--batch', '--fuzz=0', '-p1', '-i',
                         str(Path(__file__).with_name('direct-sweep-stencils.patch'))])
        staged_units.update(STENCIL_UNITS)
    if direct_arrays:
        commands.append(['patch', '--batch', '--fuzz=0', '-p1', '-i',
                         str(Path(__file__).with_name('direct-sweep-arrays.patch'))])
    limiter_objects = []
    if fused_limiters:
        recipes = Path(__file__).parent
        commands.append(['patch', '--batch', '--fuzz=0', '-p1', '-i',
                         str(recipes / 'fused-sweep-limiters.patch')])
        staged_units.update(('native_pdm', 'native_pdm2'))
        for name in ('fused_pdm', 'fused_pdm2'):
            limiter = output / (name + '.o')
            commands.append([str(compiler.with_name('gcc')), '-O3', '-std=c11', '-mavx2', '-mtune=znver2',
                             '-ffp-contract=off', '-fno-fast-math', '-c', str(recipes / (name + '.c')),
                             '-o', str(limiter)])
            limiter_objects.append(limiter)
    compiled = {name: objects[name] for name in OBJECTS}
    for name, source_name, receipt_name in wrappers:
        archived = objects[name]
        receipt = next(path for path in (archived.parent / receipt_name,
                                         archived.parent.parent / receipt_name) if path.is_file())
        original = json.loads(receipt.read_text())['command']
        source = repository / source_name
        if source.read_bytes() != Path(original[-3]).read_bytes():
            raise ValueError(f'Archived sweep source differs from {source}')
        if direct_arrays and name in ('frame_cache_wrapper.o', 'finite_bfield_wrapper.o'):
            staged = output / source.name
            staged.write_bytes(source.read_bytes())
            source = staged
        compiled[name] = output / name
        target_flags = (['-mavx2', '-mtune=znver2', '-mprefer-vector-width=256']
                        if bfield_avx2 and name == 'native_bfield_BDIFFUSE.o' else [])
        commands.append([str(compiler), '-I'+str(output), *original[1:-4],
                         *target_flags,
                         '-ffp-contract=off', '-fno-fast-math',
                         '-c', str(source), '-o', str(compiled[name])])
    member_flags = [f'-I{output}', f'-I{contract}',
                    '-I'+str(archive.parent.parent / 'source/profiles/deep-tail-256/source/compat/legacy_contract'),
                    '-O3', '-cpp', '-ffixed-line-length-none', '-std=legacy', '-fno-align-commons',
                    '-fdefault-real-8', '-fdefault-double-8', '-fcheck=all', '-fbacktrace',
                    '-ffpe-trap=invalid,zero,overflow', '-fcheck=all,no-bounds', '-mavx2', '-mtune=znver2',
                    '-mprefer-vector-width=256', '-ffp-contract=off', '-fno-fast-math']
    members = []
    for unit in MEMBERS:
        source = archive.parent / (unit + '.F')
        if unit == 'lfm_legacy_scratch' and not source.is_file():
            source = repository / 'event128/native/lfm_cube_native_hydro' / source.name
        else:
            receipt = json.loads((archive.parent / (unit + '.receipt.json')).read_text())
            if hashlib.sha256(source.read_bytes()).hexdigest() != receipt['output_sha256']:
                raise ValueError(f'Archived sweep member differs from {source}')
        if unit in staged_units:
            staged = output / source.name
            staged.write_bytes(source.read_bytes())
            source = staged
        member = output / (unit + '.F.o')
        members.append(member)
        commands.append([str(compiler), *member_flags, '-c', str(source), '-o', str(member)])
    bundle = output / 'sweep-bundle.o'
    commands.append(['ld', '-r', '-o', str(bundle), *map(str, compiled.values()), *map(str, members),
                     *map(str, limiter_objects)])
    with (output / 'build.log').open('w') as log:
        for command in commands:
            subprocess.run(command, cwd=output, stdout=log, stderr=subprocess.STDOUT, check=True)
    undefined = subprocess.check_output(['nm', '-u', str(bundle)], text=True)
    unknown = {line.split()[-1] for line in undefined.splitlines()} - RUNTIME_SYMBOLS
    if unknown:
        raise ValueError(f'Unresolved compact sweep dependencies: {sorted(unknown)}')
    defined = subprocess.check_output(['nm', '-g', '--defined-only', str(bundle)], text=True)
    symbols = [line.split()[-1] for line in defined.splitlines()]
    mapping = output / 'compact.symbols'
    mapping.write_text(''.join(f'{name} {prefix}{name}\n' for name in symbols))
    result = output / 'compact.o'
    commands.append(['objcopy', '--redefine-syms='+str(mapping), str(bundle), str(result)])
    subprocess.run(commands[-1], check=True)
    (output / 'commands.json').write_text(json.dumps(commands, indent=2) + '\n')
    return result


def build_shaped_sweeps(repository, output, compiler, *, direct_stencils, fused_limiters, bfield_avx2=False):
    """Build guarded direct-array adapters and retain a generic compact fallback."""
    shapes = ((16, 12), (12, 16), (12, 12))
    options = dict(direct_stencils=direct_stencils, fused_limiters=fused_limiters, bfield_avx2=bfield_avx2)
    output.mkdir()
    objects = [build_compact_sweeps(repository, output / 'fallback', compiler,
                                   prefix='compact_fallback_', **options)]
    for ni, nj in shapes:
        objects.append(build_compact_sweeps(repository, output / f'{ni}x{nj}', compiler,
                                            plane_limits=(ni, nj), direct_arrays=True,
                                            prefix=f'compact_{ni}_{nj}_', **options))
    source = output / 'dispatch.c'
    code = []
    for routine, count in (('hydro_flux', 17), ('bfield', 15)):
        name = f'lfm_cube_{routine}_'
        arguments = ', '.join(['const int *ni', 'const int *nj',
                              *(f'void *arg{i}' for i in range(2, count))])
        parameters = ', '.join(['ni', 'nj', *(f'arg{i}' for i in range(2, count))])
        entries = [(ni, nj, f'compact_{ni}_{nj}_{name}') for ni, nj in shapes]
        fallback = f'compact_fallback_{name}'
        code.extend(f'extern void {entry}({arguments});' for _, _, entry in entries)
        code.append(f'extern void {fallback}({arguments});')
        code.append(f'void compact_{name}({arguments}) {{')
        for ni, nj, entry in entries:
            code.extend([f'    if (*ni == {ni} && *nj == {nj}) {{',
                         f'        {entry}({parameters});', '        return;', '    }'])
        code.extend([f'    {fallback}({parameters});', '}', ''])
    source.write_text('\n'.join(code))
    dispatcher = output / 'dispatch.o'
    command = [str(compiler.with_name('gcc')), '-O3', '-std=c11', '-Wall', '-Wextra', '-Werror',
               '-c', str(source), '-o', str(dispatcher)]
    subprocess.run(command, cwd=output, check=True)
    (output / 'commands.json').write_text(json.dumps([command], indent=2) + '\n')
    return [dispatcher, *objects]
