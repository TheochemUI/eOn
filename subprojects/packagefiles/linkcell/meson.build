project(
    'linkcell',
    ['c', 'cpp'],
    version: '0.8.8',
    meson_version: '>=1.2.0',
    license: 'MIT',
    default_options: ['cpp_std=c++17'],
)

# Headers and the members of linkcell::Error, which linkcell.hpp declares
# and src/error.cpp defines. The C ABI is linked from
# client/rust/eon-rust-abi.

install_headers(
    'include/linkcell.h',
    'include/linkcell.hpp',
    'include/linkcell_gpu.h',
    'include/linkcell_gpu.hpp',
)

# LINKCELL_EH_STATIC is linkcell's own switch for this kind of link: the
# type information of the exception lives once in the final image.
linkcell_eh = static_library(
    'linkcell_eh',
    'src/error.cpp',
    include_directories: include_directories('include'),
    cpp_args: ['-DLINKCELL_EH_STATIC'],
    pic: true,
)

linkcell_dep = declare_dependency(
    link_with: linkcell_eh,
    compile_args: ['-DLINKCELL_EH_STATIC'],
    include_directories: include_directories('include'),
    version: meson.project_version(),
)
# The wrap provides this name. The umbrella build does not compile gpulite.
linkcell_gpu_dep = disabler()
meson.override_dependency('linkcell', linkcell_dep)
