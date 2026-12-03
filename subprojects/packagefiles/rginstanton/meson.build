project(
    'rginstanton',
    'c',
    version: '0.1.0',
    meson_version: '>=1.3.0',
    license: 'MIT',
    default_options: ['warning_level=0'],
)

# capi exports rginstanton_lineb_solve_counted_rate. The shared library
# keeps its Rust runtime inside the cdylib, separate from eon-rust-abi.

cargo = find_program('cargo', required: true)
rustc = find_program('rustc', required: true)
cc = meson.get_compiler('c')
py = import('python').find_installation('python3', modules: [], pure: false)

rust_ver = run_command(rustc, '--version', check: true).stdout().strip().split()
if rust_ver.length() < 2 or not rust_ver[1].version_compare('>=1.88.0')
    error('rginstanton requires rustc >= 1.88 (edition 2024)')
endif
rust_host = ''
foreach line : run_command(rustc, '-vV', check: true).stdout().split('\n')
    if line.startswith('host: ')
        rust_host = line.substring(6).strip()
    endif
endforeach
if rust_host == ''
    error('rustc did not report its host target')
endif

system = host_machine.system()
linker_key = '-'
linker = '-'
if cc.get_argument_syntax() != 'msvc'
    linker_key = 'CARGO_TARGET_' + rust_host.to_upper().replace('-', '_') + '_LINKER'
    linker = cc.cmd_array()[-1]
endif
profile = get_option('buildtype') == 'debug' ? 'debug' : 'release'
script = files('build_cdylib.py')
cargo_target = meson.current_build_dir() / 'cargo-target'
manifest = meson.current_source_dir() / 'Cargo.toml'
sources = files('Cargo.toml', 'Cargo.lock', 'build.rs', 'include/rginstanton.h')

if system == 'windows'
    cdylib = custom_target(
        'rginstanton-cdylib',
        output: ['rginstanton.dll', 'rginstanton.dll.lib', 'rginstanton_order.c'],
        command: [
            py, script, cargo.full_path(), manifest, cargo_target, profile,
            '@OUTPUT0@', '@OUTPUT1@', '@OUTPUT2@', linker_key, linker,
        ],
        depend_files: sources,
        build_by_default: true,
    )
    link_file = cdylib[1]
    order_src = cdylib[2]
else
    runtime_name = system == 'darwin' ? 'librginstanton.dylib' : 'librginstanton.so'
    cdylib = custom_target(
        'rginstanton-cdylib',
        output: [runtime_name, 'rginstanton_order.c'],
        command: [
            py, script, cargo.full_path(), manifest, cargo_target, profile,
            '@OUTPUT0@', '-', '@OUTPUT1@', linker_key, linker,
        ],
        depend_files: sources,
        build_by_default: true,
    )
    link_file = cdylib[0]
    order_src = cdylib[1]
endif

rginstanton_notices = files(
    'LICENSE',
    'LICENSES/NOTICE.txt',
    'LICENSES/eOn-BSD-3-Clause.txt',
    'LICENSES/i-PI-MIT.txt',
    'LICENSES/nanobind-BSD-3-Clause.txt',
    'LICENSES/rgpot-MIT.txt',
    'LICENSES/robin-map-MIT.txt',
)
rginstanton_runtime = cdylib[0]
rginstanton_dep = declare_dependency(
    include_directories: include_directories('include'),
    link_args: [link_file.full_path()],
    sources: [order_src],
    version: meson.project_version(),
)
meson.override_dependency('rginstanton', rginstanton_dep)
