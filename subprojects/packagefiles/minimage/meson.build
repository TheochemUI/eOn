project(
    'minimage',
    'c',
    version: '0.3.6',
    meson_version: '>=1.2.0',
    license: 'MIT',
)

# Headers only. eOn links the C ABI from client/rust/eon-rust-abi so
# readcon-core, linkcell, and minimage share one Rust standard library.

install_headers(
    'include/minimage.h',
    'include/minimage.hpp',
    'include/minimage_abi.hpp',
)

# The gpridge revision that docs/source/install/index.md names calls four
# functions by the names they had before minimage 0.2.2. Remove these
# arguments once that revision calls minimage_*, as gpridge does since
# 25993ba99.
minimage_dep = declare_dependency(
    include_directories: include_directories('include'),
    compile_args: [
        '-Dmi_cell_from_ase=minimage_cell_from_ase',
        '-Dmi_displacement=minimage_displacement',
        '-Dmi_dist2=minimage_dist2',
        '-Dmi_last_error=minimage_last_error',
    ],
    version: meson.project_version(),
)
meson.override_dependency('minimage', minimage_dep)
