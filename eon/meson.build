py.install_sources(
    [
        'akmc.py',
        'approach.py',
        'akmcstatelist.py',
        'akmcstate.py',
        'amsel_confidence.py',
        'amsel_records.py',
        'amsel_residence.py',
        'amsel_search.py',
        'amsel_superbasin_gate.py',
        'askmc.py',
        'atoms.py',
        'basinhopping.py',
        'cancel.py',
        'communicator.py',
        'communicator_inprocess.py',
        'concorpus.py',
        'config.py',
        'config.yaml',
        'contracts/__init__.py',
        'contracts/load_outcome.py',
        'displace.py',
        'process_catalog.py',
        'escaperate.py',
        'explorer.py',
        'fileio.py',
        'job_result.py',
        '__init__.py',
        '__main__.py',
        'locking.py',
        'process_id.py',
        'runner_cli.py',
        'server.py',
        'structure.py',
        'geometry/__init__.py',
        'geometry/cell.py',
        'geometry/neighbors.py',
        'geometry/pbc.py',
        'geometry/process.py',
        'geometry/wire.py',
        'schema.py',
        # TODO(rg): Spin mcamc out and use as a dependency
        # This will only use the python variant for now
        'mcamc/__init__.py',
        'mcamc/mcamc.py',
        'movie.py',
        'mpiwait.py',
        'parallelreplica.py',
        'params_ssot.py',
        '_params_ssot_catalog.py',
        'pyeonclient_bridge.py',
        'prstatelist.py',
        'prstate.py',
        'recycling.py',
        'statelist.py',
        'state.py',
        'superbasin.py',
        'superbasinscheme.py',
        '_forksafe.py',
        '_utils.py',
    ],
    pure: false,  # install next to compiled extension
    subdir: 'eon',
    # Nested packages (geometry/, mcamc/) must keep their relative paths;
    # without this meson flattens into site-packages/eon/ and
    # `import eon.geometry` fails after meson install (CI server smoke).
    preserve_path: true,
)


eon_dir = py.get_install_dir() / 'eon'

# Generate version.py for sdist
meson.add_dist_script(
    ['../tools/gitversion.py', '--meson-dist', '--write', 'eon/version.py'],
)
fs = import('fs')
if not fs.exists('version.py')
    generate_version = custom_target(
        'generate-version',
        install: true,
        build_always_stale: true,
        build_by_default: true,
        output: 'version.py',
        input: '../tools/gitversion.py',
        command: [
            '../tools/gitversion.py',
            '--meson-dist',
            '--write',
            'eon/version.py',
        ],
        install_dir: eon_dir,
        install_tag: 'python-runtime',
    )
else
    py.install_sources(['version.py'], subdir: 'eon')
endif
