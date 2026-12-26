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

minimage_dep = declare_dependency(
    include_directories: include_directories('include'),
    version: meson.project_version(),
)
meson.override_dependency('minimage', minimage_dep)
