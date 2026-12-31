import ast
import configparser
import os
import sys
from pathlib import Path

import numpy as np
import yaml


class LiteralPercentInterpolation(configparser.BasicInterpolation):
    """Basic interpolation that keeps a lone percent sign.

    ``%(name)s`` still expands and ``%%`` is still one percent sign. A
    percent that is neither of those is the character itself, so a path
    such as ``/tmp/a%b`` can be a main_directory.
    """

    def _interpolate_some(self, parser, option, accum, rest, section, map, depth):
        rawval = parser.get(section, option, raw=True, fallback=rest)
        if depth > configparser.MAX_INTERPOLATION_DEPTH:
            raise configparser.InterpolationDepthError(option, section, rawval)
        while rest:
            p = rest.find("%")
            if p < 0:
                accum.append(rest)
                return
            if p > 0:
                accum.append(rest[:p])
                rest = rest[p:]
            c = rest[1:2]
            if c == "%":
                accum.append("%")
                rest = rest[2:]
            elif c == "(":
                m = self._KEYCRE.match(rest)
                if m is None:
                    raise configparser.InterpolationSyntaxError(
                        option, section,
                        "bad interpolation variable reference %r" % rest)
                var = parser.optionxform(m.group(1))
                rest = rest[m.end():]
                try:
                    v = map[var]
                except KeyError:
                    raise configparser.InterpolationMissingOptionError(
                        option, section, rawval, var) from None
                if "%" in v:
                    self._interpolate_some(
                        parser, option, accum, v, section, map, depth + 1
                    )
                else:
                    accum.append(v)
            else:
                accum.append("%")
                rest = rest[1:]


def canonical_listed_value(raw, values):
    """Return the listed spelling.

    An exact entry wins. Otherwise the first entry with the same casefold
    matches. None when nothing matches.
    """
    if raw in values:
        return raw
    folded = raw.casefold()
    for token in values:
        if token.casefold() == folded:
            return token
    return None


def _norm_ws(text):
    """Collapse whitespace so ``GPR  Dimer`` matches the catalog spelling."""
    return " ".join(str(text).split())


def _split_ini_opt(line):
    """Split ``key = value`` or ``key: value`` on the first delimiter.

    The value may itself contain ``=`` or ``:``. None when the line is not
    an assignment.
    """
    eq = line.find("=")
    colon = line.find(":")
    if eq < 0 and colon < 0:
        return None
    if eq < 0 or (colon >= 0 and colon < eq):
        idx = colon
    else:
        idx = eq
    key = line[:idx].strip()
    if not key:
        return None
    return key, line[idx + 1:].strip()


def _rgconf_value(value):
    """Put a value with ``#`` or ``;`` in quotes.

    Both characters belong to the value in this parser. rgconf 0.7.0 and
    newer start a comment at one that stands outside quotes. Every version
    takes a pair of quotes around the value off again.
    """
    if "#" not in value and ";" not in value:
        return value
    for quote in "\"'":
        if value[0] == value[-1] == quote and value.count(quote) == 2:
            return value
    for quote in "\"'":
        if quote not in value:
            return quote + value + quote
    raise ValueError(
        "rgconf cannot read a value with '#' or ';' and both kinds of "
        "quotes: %s" % value)


def _rgconf_known_pairs(catalog):
    """Casefolded INI aliases mapped back to catalog spelling.

    rgconf 0.6.0 matches ``(section, key)`` exactly and only accepts ``=``.
    Returns ``(pairs, sections)`` where ``pairs[(section_cf, key_cf)]`` is
    ``(section, key)`` and ``sections[section_cf]`` is the section spelling.
    """
    pairs = {}
    sections = {}
    for param in catalog.get("params") or []:
        for alias in param.get("aliases") or []:
            if not isinstance(alias, dict) or alias.get("format") != "ini":
                continue
            section = alias.get("section")
            key = alias.get("key")
            if not section or not key:
                continue
            section = str(section)
            key = str(key)
            sec_cf = _norm_ws(section).casefold()
            sections.setdefault(sec_cf, section)
            pairs.setdefault((sec_cf, _norm_ws(key).casefold()), (section, key))
    return pairs, sections


def _filter_ini_to_known(text, pairs, sections, drop_unknown=True):
    """Project an INI document onto catalog aliases.

    Section and key lookup ignores case and repeated whitespace, then the
    emitted header and key use the catalog spelling. A ``:`` delimiter is
    rewritten to ``=``. A trailing comment on a section header is ignored
    (``[GPR Dimer] ; note``). Values keep embedded ``=`` signs, and stand in
    quotes when they contain ``#`` or ``;``.

    When *drop_unknown* is true, assignments the catalog does not list are
    omitted so the rest of the file can resolve. Lines that are not
    assignments are kept inside a known section: dropping them would
    truncate a multiline value and report a success rgconf rejects.
    """
    out = []
    section = ""
    section_cf = ""
    section_known = False
    wrote = False

    def ensure_header():
        nonlocal wrote
        if not wrote:
            out.append("[%s]" % section)
            wrote = True

    for raw in (text or "").splitlines():
        line = raw.strip()
        if not line or line[0] in "#;":
            continue
        if line.startswith("["):
            end = line.find("]")
            wrote = False
            if end < 0:
                section = ""
                section_cf = ""
                section_known = False
                if not drop_unknown:
                    out.append(line)
                continue
            header = _norm_ws(line[1:end])
            section_cf = header.casefold()
            canonical = sections.get(section_cf)
            if canonical is None:
                section = header
                section_known = False
                if not drop_unknown:
                    out.append(line)
                continue
            section = canonical
            section_known = True
            continue
        if not section:
            if not drop_unknown:
                out.append(line)
            continue
        opt = _split_ini_opt(line)
        if opt is None:
            if section_known or not drop_unknown:
                if section_known:
                    ensure_header()
                out.append(line)
            continue
        key, value = opt
        if not section_known:
            if not drop_unknown:
                out.append(line)
            continue
        pair = pairs.get((section_cf, _norm_ws(key).casefold()))
        if pair is None:
            if drop_unknown:
                continue
            ensure_header()
            out.append(line)
            continue
        canon_key = pair[1]
        ensure_header()
        out.append("%s = %s" % (canon_key, _rgconf_value(value)))
    if not out:
        return ""
    return "\n".join(out) + "\n"


class ConfigSection:
    def __init__(self, name):
        self.name = name
        self.keys = []

class ConfigKey:
    def __init__(self, name, kind, default):
        self.name = name
        self.kind = kind
        self.default = default
        self.values = []

class ConfigClass:
    def __init__(self):
        self.init_done = False
        self.rgconf_fields = None
        self.format = []

        y = yaml.load(
            (Path(__file__).parent / "config.yaml").read_text(),
            Loader=yaml.BaseLoader,
        )

        for section_name in y:
            section = ConfigSection(section_name)
            for key in y[section_name]['options']:
                key_attr = y[section_name]['options'][key]
                ck = ConfigKey(key, key_attr['kind'], key_attr['default'])
                section.keys.append(ck)
                if 'values' in key_attr:
                    for value in key_attr['values']:
                        ck.values.append(value)
            self.format.append(section)

    def init(self, config_file = ""):
        if self.init_done:
            return None
        self.init_done = True

        parser = configparser.ConfigParser(
            interpolation=LiteralPercentInterpolation()
        )

        for i in range(len(self.format)):
            parser.add_section(self.format[i].name)
            for j in self.format[i].keys:
                parser.set(self.format[i].name, j.name,str (j.default))

        gave_config = True
        config_path_read = None
        if config_file != "":
            config_path = Path(config_file)
            if config_path.is_file():
                parser.read(str(config_path))
                self.config_path = str(config_path.resolve())
                config_path_read = self.config_path
            else:
                print("Specified configuration file %s does not exist" % config_file, file=sys.stderr)
                sys.exit(2)
        elif Path("config.ini").is_file():
            parser.read("config.ini")
            self.config_path = str(Path("config.ini").resolve())
            config_path_read = self.config_path
            gave_config = False
        else:
            print("You must provide a configuration file either by providing its name as a command line argument or by placing a config.ini in the current directory", file=sys.stderr)
            sys.exit(2)
        sections = False
        options = False

        # A section is read by its exact name. A name that differs from a
        # known one only by case would pass a lowercased comparison and then
        # never be read, so it is an error here and names the spelling.
        fsections = [j.name for j in self.format]
        by_lower = {name.lower(): name for name in fsections}

        # checks all sections in config.ini are in configparser
        config_error = False
        for s in parser.sections():
            if s in fsections:
                continue
            config_error = True
            if s.lower() in by_lower:
                sys.stderr.write(
                    'section "[%s]" must be written "[%s]"; '
                    'section names are case-sensitive\n' % (s, by_lower[s.lower()]))
            else:
                sys.stderr.write('unknown section "%s"\n' % s)

        # checks all options in config.ini are in configparser
        for i in parser.sections():
            b = parser.options(i)
            for a in range(len(b)):
                b[a] = b[a].lower()
            for k in self.format:
                if k.name == i:
                    foptions = [j.name for j in k.keys]
                    for a in range(len(foptions)):
                        foptions[a] = foptions[a].lower()
                    for o in b:
                        if o not in foptions:
                            config_error = True
                            sys.stderr.write('unknown option "%s" in section "%s"\n' % (o, k.name))

        # checks all options are the right type and if parser option has values config.ini is using one of those values
        for psection in parser.sections():
            poptions = parser.options(psection)
            for fsection in self.format:
                if psection == fsection.name:
                    for k in fsection.keys:
                        for o in poptions:
                            if o == k.name:
                                if k.kind == "int":
                                    try:
                                        x = int(parser.get(psection,k.name))
                                    except:
                                        config_error = True
                                        sys.stderr.write('option "%s" in section "%s" should be an integer\n' % (o,psection))
                                elif k.kind == "float":
                                    try:
                                        x = float(parser.get(psection, k.name))
                                    except:
                                        config_error = True
                                        sys.stderr.write('option "%s" of section "%s" should be a float\n' %(o,psection))
                                elif k.kind == "boolean":
                                    booleans = ['True', 'true', 'T', 't', '0', 'False', 'false', 'F', 'f', '1']
                                    raw_bool = parser.get(psection, k.name)
                                    if raw_bool not in booleans:
                                        config_error = True
                                        sys.stderr.write('option "%s" of section "%s" should be boolean\n' %(o,psection))
                                    elif raw_bool in ('T', 't'):
                                        parser.set(psection, k.name, 'true')
                                    elif raw_bool in ('F', 'f'):
                                        parser.set(psection, k.name, 'false')
                                elif k.kind == "string" and len(k.values) !=0:
                                    values = k.values
                                    raw = parser.get(psection, k.name)
                                    if k.name == "potential":
                                        chosen = canonical_listed_value(raw, values)
                                    else:
                                        chosen = raw if raw in values else None
                                    if chosen is None:
                                        Vnames = ", ".join(k.values)
                                        config_error = True
                                        sys.stderr.write('option "%s" should be one of: %s\n' %(raw, Vnames))
                                    elif chosen != raw:
                                        parser.set(psection, k.name, chosen)

        config_error = self._check_amsel(parser, config_path_read) or config_error

        if config_error:
            sys.stderr.write("aborting: could not parse config.ini\n")
            sys.exit(1)

        # Main options
        self.main_job = parser.get('Main', 'job')
        self.main_temperature = parser.getfloat('Main', 'temperature')
        self.main_checkpoint = parser.getboolean('Main', 'checkpoint')

        self.main_random_seed = parser.getint('Main', 'random_seed')

        # Structure Comparison options
        self.comp_eps_e = parser.getfloat('Structure Comparison', 'energy_difference')
        self.comp_eps_r = parser.getfloat('Structure Comparison', 'distance_difference')
        self.comp_use_identical = parser.getboolean('Structure Comparison', 'indistinguishable_atoms')
        self.comp_check_rotation = parser.getboolean('Structure Comparison', 'check_rotation')
        self.comp_brute_neighbors = parser.getboolean('Structure Comparison', 'brute_neighbors')
        self.comp_neighbor_cutoff = parser.getfloat('Structure Comparison', 'neighbor_cutoff')
        self.comp_use_covalent = parser.getboolean('Structure Comparison', 'use_covalent')
        self.comp_covalent_scale = parser.getfloat('Structure Comparison', 'covalent_scale')
        self.comp_remove_translation = parser.getboolean('Structure Comparison', 'remove_translation')

        # AKMC options
        self.akmc_confidence                 = parser.getfloat('AKMC', 'confidence')
        self.akmc_server_side_process_search = parser.getboolean('AKMC', 'server_side_process_search')
        if self.akmc_server_side_process_search:
            if parser.getfloat('Prefactor', 'default_value') == 0:
                print("Error: you must provide a default prefactor when using server-side process search mode.", file=sys.stderr)
                sys.exit(1)
            if parser.getint('Communicator', 'jobs_per_bundle') != 1:
                print("Error: you cannot use a bundle size other than 1 when using server-side process search mode.", file=sys.stderr)
                sys.exit(1)
        self.akmc_thermal_window = parser.getfloat('AKMC', 'thermally_accessible_window')
        self.akmc_max_thermal_window = parser.getfloat('AKMC', 'thermally_accessible_buffer')
        self.akmc_max_kmc_steps = parser.getint('AKMC', 'max_kmc_steps')
        self.akmc_confidence_scheme = parser.get('AKMC', 'confidence_scheme')
        self.akmc_confidence_correction = parser.getboolean('AKMC', "confidence_correction")
        self.akmc_max_rate = parser.getfloat('AKMC', "max_rate")
        self.akmc_eq_rate = parser.getfloat('AKMC', "eq_rate")

        # Basin Hopping options
        self.bh_initial_random_structure_probability = parser.getfloat('Basin Hopping', 'initial_random_structure_probability')
        self.bh_initial_state_pool_size = parser.getint('Basin Hopping', 'initial_state_pool_size')

        # Path options
        self.path_root         = parser.get('Paths', 'main_directory')
        self.path_jobs_out     = parser.get('Paths', 'jobs_out')
        self.path_jobs_in      = parser.get('Paths', 'jobs_in')
        self.path_incomplete   = parser.get('Paths', 'incomplete')
        self.path_states       = parser.get('Paths', 'states')
        self.path_results      = parser.get('Paths', 'results')
        self.path_pot          = parser.get('Paths', 'potential_files')
        self.path_bh_minima    = parser.get('Paths', 'bh_minima')

        # Rye-requested check
        # Should we have some kind of sanity-check module/function somewhere?
        try:
            root_is_here = Path(self.path_root).samefile(Path.cwd())
        except OSError:
            root_is_here = False
        if not gave_config and not root_is_here:
            res = input("The config.ini file in the current directory does not point to the current directory. Are you sure you want to continue? (y/N) ").lower()
            if len(res)>0 and res[0] == 'y':
                pass
            else:
                sys.exit(3)

        if int(self.main_random_seed) >= 0:
            from eon import fileio as io
            prng_path = io.prng_state_path(self)
            if Path(prng_path).is_file():
                io.get_prng_state(prng_path)
            else:
                np.random.seed(self.main_random_seed)
        else:
            self.main_random_seed = None

        # Communicator options
        self.comm_type = parser.get('Communicator', 'type')
        self.comm_job_bundle_size = parser.getint('Communicator', 'jobs_per_bundle')
        self.comm_job_buffer_size = parser.getint('Communicator', 'num_jobs')
        self.comm_job_max_size = parser.getint('Communicator', 'max_jobs')
        self.path_scratch = parser.get('Paths', 'scratch')
        if self.comm_type == 'local':
            self.comm_local_client = parser.get('Communicator', 'client_path')
            self.comm_local_ncpus = parser.getint('Communicator', 'number_of_CPUs')
        if self.comm_type == 'cluster':
            self.comm_script_path = parser.get('Communicator', 'script_path')
            self.comm_script_name_prefix = parser.get('Communicator', 'name_prefix')
            self.comm_script_queued_jobs_cmd = parser.get('Communicator', 'queued_jobs')
            self.comm_script_cancel_job_cmd = parser.get('Communicator', 'cancel_job')
            self.comm_script_submit_job_cmd = parser.get('Communicator', 'submit_job')
        if self.comm_type == 'mpi':
            def mpiexcepthook(type, value, traceback):
                sys.__excepthook__(type, value, traceback)
                from mpi4py import MPI
                sys.stderr.write("exception occured on rank %i\n" % MPI.COMM_WORLD.rank);
                MPI.COMM_WORLD.Abort()
            sys.excepthook = mpiexcepthook

        # Process Search options
        self.process_search_minimization_offset = parser.getfloat('Process Search', 'minimization_offset')
        self.process_search_default_prefactor = parser.getfloat('Prefactor', 'default_value')
        self.process_search_minimize_first = parser.getboolean('Process Search', 'minimize_first')
        self.process_search_known_saddles = parser.getboolean('Process Search', 'known_saddles')

        # Saddle Search options
        self.saddle_method = parser.get('Saddle Search', 'method')
        self.saddle_search_max_iterations = parser.getint('Saddle Search', 'max_iterations')
        self.saddle_dynamics_temperature = parser.getfloat('Saddle Search', 'dynamics_temperature')
        self.displace_random_weight = parser.getfloat('Saddle Search', 'displace_random_weight')
        self.displace_listed_atom_weight = parser.getfloat('Saddle Search', 'displace_listed_atom_weight')
        self.displace_atom_kmc_state_script = parser.get('Saddle Search', 'displace_atom_kmc_state_script')
        self.displace_listed_type_weight = parser.getfloat('Saddle Search', 'displace_listed_type_weight')
        self.displace_all_listed = parser.getboolean('Saddle Search', 'displace_all_listed')
        self.displace_under_coordinated_weight = parser.getfloat('Saddle Search', 'displace_under_coordinated_weight')
        self.displace_least_coordinated_weight = parser.getfloat('Saddle Search', 'displace_least_coordinated_weight')
        self.displace_not_FCC_HCP_weight = parser.getfloat('Saddle Search', 'displace_not_FCC_HCP_weight')
        self.displace_not_TCP_BCC_weight = parser.getfloat('Saddle Search', 'displace_not_TCP_BCC_weight')
        self.displace_not_TCP_weight = parser.getfloat('Saddle Search', 'displace_not_TCP_weight')
        self.displace_water_weight = parser.getfloat('Saddle Search', 'displace_water_weight') # undocumented
        self.stdev_translation = parser.getfloat('Saddle Search', 'stdev_translation') # undocumented
        self.stdev_rotation = parser.getfloat('Saddle Search', 'stdev_rotation') # undocumented
        self.molecule_list = ast.literal_eval(parser.get('Saddle Search', 'molecule_list')) # undocumented
        self.disp_at_random = parser.getint('Saddle Search', 'disp_at_random') # undocumented
        self.disp_magnitude= parser.getfloat('Saddle Search', 'displace_magnitude')
        self.disp_radius = parser.getfloat('Saddle Search', 'displace_radius')
        self.disp_min_norm = parser.getfloat('Saddle Search', 'displace_min_norm')
        self.void_bias_fraction = parser.getfloat('Saddle Search', 'void_bias_fraction')
        self.disp_max_coord = parser.getint('Saddle Search', 'displace_max_coordination')
        self.random_mode = parser.getboolean('Saddle Search', 'random_mode')
        # Static INI lists are original .con file-order. Explorer flips this
        # when injecting displace_atom_kmc_state_script Structure-row output.
        self.disp_listed_from_script = False
        if self.displace_listed_atom_weight != 0.0:
            raw_atoms = parser.get('Saddle Search', 'displace_atom_list')
            tokens = [c.strip() for c in raw_atoms.split(',') if c.strip()]
            if tokens == ['None'] or not tokens:
                self.disp_listed_atoms = []
            else:
                self.disp_listed_atoms = [int(c) for c in tokens]
        if self.displace_listed_type_weight != 0.0:
            self.disp_listed_types = [ (c.lstrip()) for c in parser.get('Saddle Search', 'displace_type_list').split(',') ]
            if self.disp_listed_types == ['None']:
                self.disp_listed_types = []
        self.displace_1d = parser.getboolean('Saddle Search', 'displace_1d')
        self.dynamics_max_init_curvature = parser.getfloat('Saddle Search', 'dynamics_max_init_curvature')
        self.zero_mode_abort_curvature = parser.getfloat('Saddle Search', 'zero_mode_abort_curvature')

        # KDB
        self.kdb_on = parser.getboolean('KDB', 'use_kdb')
        self.kdb_only = parser.getboolean('KDB', 'kdb_only')
        self.kdb_scratch_path = parser.get('Paths', 'kdb_scratch')
        self.kdb_path = parser.get('Paths', 'kdb')
        self.kdb_nodupes = parser.getboolean('KDB', 'remove_duplicates')
        self.kdb_name = parser.get('KDB', 'kdb_name')
        self.kdb_nf = float(parser.get('KDB', 'kdb_nf'))
        self.kdb_dc = float(parser.get('KDB', 'kdb_dc'))
        self.kdb_mac = float(parser.get('KDB', 'kdb_mac'))

        # Recycling
        self.recycling_on = parser.getboolean('Recycling', 'use_recycling')
        self.recycling_save_sugg = parser.getboolean('Recycling', 'save_suggestions')
        if not self.recycling_on:
            self.disp_moved_only = False
        else:
            self.disp_moved_only = parser.getboolean('Recycling', 'displace_moved_only')
        self.recycling_move_distance = parser.getfloat('Recycling', 'move_distance')
        self.recycling_active_region = parser.getfloat('Recycling', 'active_region')
        self.recycling_mass_weight_factor = parser.getfloat('Recycling', 'mass_weight_factor')
        self.sb_recycling_on = parser.getboolean('Recycling','use_sb_recycling')
        self.sb_recycling_path = None
        if self.sb_recycling_on:
            self.sb_recycling_path = parser.get('Paths', 'superbasin_recycling')

        # Coarse Graining
        self.sb_on = parser.getboolean('Coarse Graining', 'use_mcamc')
        self.sb_state_file = parser.get('Coarse Graining', 'state_file')
        self.sb_path = None
        self.sb_path = parser.get('Paths', 'superbasins')
        self.sb_scheme = parser.get('Coarse Graining', 'superbasin_scheme')
        self.sb_max_size = parser.getint('Coarse Graining', 'max_size')
        if self.sb_scheme == 'transition_counting':
            self.sb_tc_ntrans = parser.getint('Coarse Graining', 'number_of_transitions')
        elif self.sb_scheme == 'energy_level':
            self.sb_el_energy_increment = parser.getfloat('Coarse Graining', 'energy_increment')
        elif self.sb_scheme == 'rate':
            self.sb_rt_rate_threshold = parser.getfloat('Coarse Graining', 'rate_threshold')
        self.sb_superbasin_confidence = parser.getboolean('Coarse Graining', 'superbasin_confidence')

        # [amsel] optional discover_decide gate before Superbasin.step (default off).
        # config.yaml holds the defaults; the parser already carries them.
        self.amsel_discover_decide = parser.getboolean('amsel', 'discover_decide')
        self.amsel_e_min_init = parser.getfloat('amsel', 'e_min_init')
        self.amsel_e_min_step = parser.getfloat('amsel', 'e_min_step')
        self.amsel_e_min_floor = parser.getfloat('amsel', 'e_min_floor')
        self.amsel_cv_threshold = parser.getfloat('amsel', 'cv_threshold')
        self.amsel_on_error = parser.get('amsel', 'on_error')
        self.amsel_state_confidence = parser.get('amsel', 'state_confidence')
        self.amsel_reverse_barrier_tolerance = parser.getfloat(
            'amsel', 'reverse_barrier_tolerance')
        self.amsel_relevant_rate_share = parser.getfloat('amsel', 'relevant_rate_share')
        self.amsel_category_alpha = parser.getfloat('amsel', 'category_alpha')
        self.amsel_displacement = parser.get('amsel', 'displacement')
        self.amsel_active_atoms = parser.get('amsel', 'active_atoms')
        self.amsel_direction_seed = parser.getint('amsel', 'direction_seed')
        self.amsel_discover_wait_for_confidence = parser.getboolean(
            'amsel', 'discover_wait_for_confidence')
        # Back-compat aliases used by Superbasin.step getattr
        self.sb_amsel_discover_decide = self.amsel_discover_decide
        self.sb_amsel_e_min_init = self.amsel_e_min_init
        self.sb_amsel_e_min_step = self.amsel_e_min_step
        self.sb_amsel_e_min_floor = self.amsel_e_min_floor
        self.sb_amsel_cv_threshold = self.amsel_cv_threshold

        self.askmc_on = parser.getboolean('Coarse Graining','use_askmc')
        if self.askmc_on:
            self.askmc_confidence = parser.getfloat('Coarse Graining','askmc_confidence')
            self.askmc_alpha = parser.getfloat('Coarse Graining','askmc_barrier_raise_param')
            self.askmc_gamma = parser.getfloat('Coarse Graining','askmc_high_barrier_def')
            self.askmc_barrier_test_on = parser.getboolean('Coarse Graining','askmc_barrier_test_on')
            self.askmc_connections_test_on = parser.getboolean('Coarse Graining','askmc_connections_test_on')

        # Optimizers
        self.optimizers_max_iterations = parser.getint('Optimizer', 'max_iterations')

        # Debug options
        self.debug_interactive_shell = parser.getboolean('Debug', 'interactive_shell')
        if self.debug_interactive_shell:
            import code
            import signal
            if hasattr(signal, 'SIGQUIT'):
                signal.signal(signal.SIGQUIT, lambda signum, frame: code.interact(local=locals()))
        self.debug_keep_bad_saddles = parser.getboolean('Debug', 'keep_bad_saddles')
        self.debug_keep_all_results = parser.getboolean('Debug', 'keep_all_result_files')
        self.debug_results_path = parser.get('Debug', 'result_files_path')
        self.debug_register_extra_results = parser.getboolean('Debug', 'register_extra_results')
        self.debug_use_mean_time = parser.getboolean('Debug', 'use_mean_time')
        self.debug_target_trajectory = parser.get('Debug', 'target_trajectory')
        self.debug_stop_criterion = parser.getfloat('Debug', 'stop_criterion')

        self.mpi_poll_period = parser.getfloat('Potential', 'mpi_poll_period')

        raw_ini = ""
        if config_path_read:
            try:
                raw_ini = Path(config_path_read).read_text(encoding="utf-8")
            except (OSError, UnicodeDecodeError):
                raw_ini = ""
        # The checks above have accepted the file. The rgconf catalog has its
        # own names for some values and refuses others that eOn takes, such as
        # potential = emt or random_seed = -1. The client keeps its values
        # then and logs a warning, and so does the server.
        try:
            self.rgconf_fields = ConfigClass.resolve_rgconf_fields(
                raw_ini, config_path_read or "<ini>")
        except ValueError as exc:
            sys.stderr.write(
                'rgconf did not resolve the configuration: %s\n' % exc)

        del parser

    @staticmethod
    def _check_amsel(parser, config_path):
        """Checks of ``[amsel]`` that a type or a value list cannot express.

        Returns true when the configuration is wrong. The reasons go to
        stderr with the other configuration errors.
        """
        wrong = False
        try:
            seed = parser.getint('amsel', 'direction_seed')
        except ValueError:
            seed = 0  # reported by the type check
        if seed < 0:
            wrong = True
            sys.stderr.write(
                'option "direction_seed" of section "amsel" should not be '
                'negative: it seeds an unsigned generator\n')
        try:
            share = parser.getfloat('amsel', 'relevant_rate_share')
            alpha = parser.getfloat('amsel', 'category_alpha')
        except ValueError:
            share, alpha = 0.01, 0.5  # reported by the type check
        if not 0.0 < share < 1.0:
            wrong = True
            sys.stderr.write(
                'option "relevant_rate_share" of section "amsel" should lie '
                'strictly between 0 and 1: it is a share of the escape rate\n')
        if not alpha > 0.0:
            wrong = True
            sys.stderr.write(
                'option "category_alpha" of section "amsel" should be positive: '
                'it is a Dirichlet concentration\n')
        if (parser.get('amsel', 'state_confidence') == 'coverage'
                and parser.get('AKMC', 'confidence_scheme') == 'amsel'
                and parser.get('amsel', 'displacement') != 'direction_cover'):
            wrong = True
            sys.stderr.write(
                '[amsel] state_confidence = coverage scores the searches of '
                '[amsel] displacement = direction_cover and needs it: there '
                'are no search records to score otherwise\n')
        if parser.get('amsel', 'displacement') == 'direction_cover':
            from eon.amsel_records import corpus_error
            reason = corpus_error()
            if reason is not None:
                wrong = True
                sys.stderr.write(
                    '[amsel] displacement = direction_cover keeps its search '
                    'records in a readcon-db corpus and the readcon_db module '
                    'does not load (%s). Install readcon-db or set '
                    'displacement = eon\n' % reason)
            if parser.getboolean('AKMC', 'server_side_process_search'):
                wrong = True
                sys.stderr.write(
                    '[amsel] displacement = direction_cover does not run with '
                    '[AKMC] server_side_process_search = true: that path keeps '
                    'no search records\n')
            # Only what the file says counts. The default in config.yaml is
            # never sent to the client.
            given = configparser.ConfigParser(
                interpolation=LiteralPercentInterpolation())
            given.read(config_path)
            kind = given.get('Saddle Search', 'client_displace_type',
                             fallback='load')
            if kind != 'load':
                wrong = True
                sys.stderr.write(
                    '[amsel] displacement = direction_cover needs '
                    '[Saddle Search] client_displace_type = load, not "%s": '
                    'with any other value the client draws its own '
                    'displacement and discards the start amsel planned. '
                    'Remove the key or set it to load\n' % kind)
        return wrong

    @staticmethod
    def resolve_rgconf_fields(ini_text, path="<ini>"):
        """Detailed eonLegacyIni resolution, or None when rgconf is absent.

        Keys outside the rgconf catalog are omitted. Section and key
        spelling is matched case-insensitively and rewritten to the catalog
        form, and ``:`` is accepted as a delimiter. A document the catalog
        rejects raises ValueError, which :meth:`init` reports without
        stopping. None means the rgconf runtime is missing, not that
        validation failed.
        """
        try:
            import rgconf
        except ImportError:
            return None
        try:
            catalog = rgconf.catalog()
        except RuntimeError as exc:
            # The pure-Python package imports without the native extension.
            if "neither rgconf._core nor librgconf_c_abi" in str(exc):
                return None
            raise
        pairs, sections = _rgconf_known_pairs(catalog)
        covered = _filter_ini_to_known(ini_text or "", pairs, sections)
        if not covered.strip():
            return None
        return rgconf.resolve_ini_detailed(
            "eonLegacyIni", covered, path or "<ini>")

    def init_from_cli(self, args):
        """Load config from the first positional path, or config.ini in CWD.

        Does not rewrite sys.argv. If path_root is still '.' or './' (the
        schema default), it becomes the directory that contains the given
        config file.
        """
        if args:
            cfg = Path(args[0])
            self.init(str(cfg))
            if Path(str(self.path_root).strip()) == Path("."):
                self.path_root = str(cfg.resolve().parent)
                os.chdir(self.path_root)
        else:
            self.init()

# Process-edge default instance for CLI / ``python -m eon`` only.
# Library code must take ConfigClass via parameter injection.
# Prefer: cfg = ConfigClass(); cfg.init(path); runner(cfg)
config = ConfigClass()
