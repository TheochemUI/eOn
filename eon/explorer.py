
import logging
logger = logging.getLogger('explorer')
from time import time
import shutil
import os
import pickle as pickle
from pathlib import Path
import numpy as np

from eon import atoms
from eon import communicator
from eon import displace
from eon import fileio as io
from eon.job_result import results_mapping
from eon import recycling
from eon import process_catalog as catalog

from eon.config import ConfigClass # Typing

def _archive_debug_result(config, result):
    """Write a result-dict job into debug_results_path (keep_all_result_files)."""
    if not config.debug_keep_all_results:
        return
    name = str(result.get("name", result.get("id", "job")))
    dest = Path(config.path_root) / config.debug_results_path / name
    dest.mkdir(parents=True, exist_ok=True)
    blob = result.get("results.dat")
    if blob is not None:
        path = dest / "results.dat"
        if hasattr(blob, "getvalue"):
            path.write_text(blob.getvalue())
        elif hasattr(blob, "read"):
            pos = blob.tell()
            blob.seek(0)
            path.write_text(blob.read())
            blob.seek(pos)
    for key in ("min.con", "pos.con", "saddle.con", "product.con"):
        payload = result.get(key)
        if payload is None:
            continue
        path = dest / key
        if hasattr(payload, "getvalue"):
            path.write_text(payload.getvalue())
        elif hasattr(payload, "read"):
            pos = payload.tell()
            payload.seek(0)
            path.write_text(payload.read())
            payload.seek(pos)

def get_minmodexplorer(config: ConfigClass):
    if config.akmc_server_side_process_search:
        return ServerMinModeExplorer
    else:
        return ClientMinModeExplorer

# The client reads displacement.con and direction.dat only for this value of
# client_displace_type. For any other it draws a displacement of its own, so
# a job whose start came from amsel always carries it.
AMSEL_START_IS_LOADED = ('Saddle Search', 'client_displace_type', 'load')


class Explorer:
    def __init__(self, superbasin=None, config: ConfigClass = None):
        if config is None:
            raise TypeError("Explorer requires a ConfigClass instance")
        self.config = config
        self.wuid_path = str(Path(self.config.path_scratch) / "wuid")
        self.superbasin = superbasin
        self.load_wuid()

    def load_wuid(self):
        try:
            self.wuid = int(Path(self.wuid_path).read_text())
        except IOError:
            if not self.superbasin:
                self.wuid = 0
            else:
                # In a superbasin search, WUIDs would be repeated. So
                # we assume there will never be more than 1e6 searches
                # per state, so we start at superbasin number times
                # one million.
                self.wuid = self.superbasin.id * 1000000

    def save_wuid(self):
        with io.atomic_write(self.wuid_path) as f:
            f.write("%i\n" % self.wuid)


class MinModeExplorer(Explorer):
    def __init__(self, states, previous_state, state, superbasin=None, config: ConfigClass = None):
        """Init MinModeExplorer.

        If superbasin is passed, all states in the superbasin will be
        searched until all of them have the required confidence. It
        will also lead to a different confidence definition being
        used, which takes only processes exiting the SB into account.

        """
        Explorer.__init__(self, superbasin, config = config)
        self.states = states
        self.state = state
        self.previous_state = previous_state
        self.comm = communicator.get_communicator(self.config)

        if self.config.recycling_on:
            self.nrecycled = 0
            self.recycler = recycling.Recycling(
                self.states,
                self.previous_state,
                self.state,
                self.config.recycling_move_distance,
                self.config.recycling_save_sugg,
                config=self.config,
            )

        # If we plan to only displace atoms that moved getting to the current state.
        if self.config.disp_moved_only and self.state.number != 0:
            moved_atoms = self.recycler.process_atoms
        else:
            moved_atoms = None

        if self.config.kdb_on:
            Path(self.config.kdb_scratch_path).mkdir(parents=True, exist_ok=True)
            # queried is written inside query, and only after lookup returns.
            if not catalog.was_queried(self.state, self.config):
                catalog.query(self.state, self.config)

        # If a per-state displacement atom list script was used, inject the
        # cached result into the config so DisplacementManager's ListedAtoms
        # picks it up.
        if self.config.displace_atom_kmc_state_script:
            from eon import _utils as utl
            atom_list_str = str(self.state.info.get("Saddle Search", "displace_atom_list", ""))
            if atom_list_str:
                self.config.disp_listed_atoms = utl.parse_atom_list_str(atom_list_str)
                # Script saw savecon(Structure); do not remap as file-order.
                self.config.disp_listed_from_script = True
                # Ensure the listed-atom displacement method is active
                if self.config.displace_listed_atom_weight == 0.0:
                    self.config.displace_listed_atom_weight = 1.0

        self.reactant = self.state.get_reactant()
        self.displace = displace.DisplacementManager(self.reactant, moved_atoms, config = self.config)
        if self.config.amsel_displacement == 'direction_cover':
            from eon.amsel_search import AmselSearch
            self.amsel_search = AmselSearch(self.state, self.reactant, self.config)

    def explore(self):
        self.register_results()
        if self.state.get_confidence(self.superbasin) < self.config.akmc_confidence:
            self.make_jobs()
        else:
            num_cancelled = self.comm.cancel_state(self.state.number)
            logger.info("Cancelled %i workunits from state %i",
                        num_cancelled, self.state.number)

    def generate_displacement(self):
        if self.config.recycling_on and self.state.number != 0:
            displacement, mode = self.recycler.make_suggestion()
            if displacement:
                self.nrecycled += 1
                return displacement, mode, 'recycling'

        if self.config.kdb_on:
            displacement, mode = catalog.make_suggestion(self.config, self.state)
            if displacement is not None:
                displacement.mass = self.reactant.mass
                logger.info('Made a KDB suggestion')
                return displacement, mode, 'kdb'
            if self.config.kdb_only:
                return None, None, 'kdb-empty'

        if self.config.saddle_method == 'dynamics':
            return None, None, 'dynamics'

        if self.config.amsel_displacement == 'direction_cover':
            # None: amsel has no start for this state, and the reason is in
            # the state's info file. The state is then searched like any other.
            start = self.amsel_search.make_displacement(getattr(self, 'wuid', None))
            if start is not None:
                return start[0], start[1], 'amsel'

        displacement, mode = self.displace.make_displacement()
        return displacement, mode, 'random'


class ClientMinModeExplorer(MinModeExplorer):
    def __init__(self, states, previous_state, state, superbasin=None, config=None):
        MinModeExplorer.__init__(self, states, previous_state, state, superbasin, config=config)
        job_table_path = str(Path(self.config.path_root) / "jobs.tbl")
        job_table_columns = [ 'state', 'wuid', 'type']
        self.job_table = io.Table(job_table_path, job_table_columns)

        if self.superbasin:
            self.job_table.delete_row_func('state', lambda s: s not in self.superbasin.state_dict)
        else:
            self.job_table.delete_row_func('state', lambda s: s != state.number)

    def make_jobs(self):
        num_in_buffer = self.comm.queued_search_count()
        logger.info("Queue contains %i searches" % num_in_buffer)
        num_to_make = max(self.config.comm_job_buffer_size - num_in_buffer, 0)
        logger.info("Making %i process searches" % num_to_make)

        if num_to_make == 0:
            return

        searches = []

        invariants = {}

        reactIO = io.StringIO()
        io.savecon(reactIO, self.reactant)
        inprocess = self.config.comm_type in (
            "inprocess",
            "local_inprocess",
            "local_lib",
        )
        if not inprocess:
            file_permission = os.stat(Path(self.config.path_root) / "pos.con").st_mode
        else:
            file_permission = 0o644
        invariants['pos.con'] = (reactIO, file_permission)

        if self.config.process_search_known_saddles and self.config.saddle_method == 'min_mode':
            known = self.state.known_saddles()
            if known:
                knownIO = io.StringIO()
                io.save_known_saddles(knownIO, known, self.reactant)
                invariants['known_saddles.dat'] = (knownIO, file_permission)

        t1 = time()
        if self.config.saddle_method == 'dynamics' and \
                self.config.recycling_on and \
                self.config.disp_moved_only and \
                self.state.number != 0:

            moved_atoms = self.recycler.process_atoms
            mass_weights = self.reactant.mass.copy()
            mass_weights *= self.config.recycling_mass_weight_factor

            for i in range(len(self.reactant)):
                if i in moved_atoms:
                    mass_weights[i] = self.reactant.mass[i]

            weightsIO = io.StringIO()
            np.savetxt(weightsIO, mass_weights)
            invariants['masses.dat'] = (weightsIO, file_permission)

        atom_list_str = str(self.state.info.get("Saddle Search", "displace_atom_list", ""))
        for i in range(num_to_make):
            search = {}
            # The search dictionary contains the following key-value pairs:
            # id - CurrentState_WUID
            # displacement - an atoms object containing the point the saddle search will start at
            # mode - an Nx3 numpy array containing the initial mode
            search['id'] = "%d_%d" % (self.state.number, self.wuid)
            displacement, mode, disp_type = self.generate_displacement()
            if disp_type == 'kdb-empty':
                logger.info("kdb_only is set and no catalog suggestion remains")
                break
            self.job_table.add_row( {'state':self.state.number,
                                     'wuid':self.wuid,
                                     'type':disp_type } )

            ini_changes = [ ('Main', 'job', 'process_search'),
                            ('Main', 'random_seed',
                                str(int(np.random.random()*10**9))),
                          ]
            # if we are recycling a saddle, but using "dynamics saddle search" we need
            # to switch to min_mode searches
            if self.config.saddle_method == 'dynamics' and disp_type != 'dynamics':
                ini_changes.append( ('Saddle Search', 'method', 'min_mode') )

            if atom_list_str:
                ini_changes.append(("Saddle Search", "displace_atom_list", atom_list_str))

            if disp_type == 'amsel':
                ini_changes.append(AMSEL_START_IS_LOADED)

            search['config.ini'] = io.modify_config(self.config.config_path, ini_changes)

            if displacement:
                dispIO = io.StringIO()
                io.savecon(dispIO, displacement)
                search['displacement.con'] = dispIO
                if disp_type == 'amsel':
                    # The record holds the file the client is sent.
                    self.amsel_search.hand_out(self.wuid, dispIO.getvalue())
                modeIO = io.StringIO()
                io.save_mode(modeIO, mode, getattr(self.reactant, "free", None))
                search['direction.dat'] = modeIO

            searches.append(search)
            self.wuid += 1
            # eager write
            self.save_wuid()

        if self.config.recycling_on and self.nrecycled > 0:
            logger.info("Recycled %i saddles" % self.nrecycled)

        try:
            self.comm.submit_jobs(searches, invariants)
        except Exception:
            logger.exception("Failed to submit searches")
        else:
            t2 = time()
            logger.info("Created " + str(len(searches)) + " searches")
            elapsed = t2 - t1
            if elapsed > 0:
                logger.debug(
                    "Created %.2f searches per second",
                    num_to_make / elapsed,
                )
        self.job_table.write()

    def register_results(self):
        logger.info("Registering results")
        t1 = time()
        inprocess = self.config.comm_type in (
            "inprocess",
            "local_inprocess",
            "local_lib",
        )
        jobs_in = Path(self.config.path_jobs_in)
        if not inprocess:
            if jobs_in.is_dir():
                try:
                    shutil.rmtree(jobs_in)
                except (OSError, IOError):
                    pass
            if not jobs_in.is_dir():
                jobs_in.mkdir(parents=True, exist_ok=True)

        # Function used by communicator to determine whether to discard a result
        def keep_result(name):
            # note that all processes are assigned to the current state
            state_num = int(name.split("_")[0])
            if self.superbasin:
                return (state_num in self.superbasin.state_dict and
                        self.superbasin.get_confidence() < self.config.akmc_confidence)
            else:
                return (state_num == self.state.number and
                        self.state.get_confidence() < self.config.akmc_confidence)

        num_registered = 0
        for result in self.comm.get_results(self.config.path_jobs_in, keep_result):
            # The result dictionary contains the following key-value pairs:
            # reactant - an array of strings containing the reactant
            # saddle - an atoms object containing the saddle
            # product - an array of strings containing the product
            # mode - an array of strings conatining the mode
            # results - a dictionary containing the key-value pairs in results.dat
            # id - StateNumber_WUID
            #
            # The reactant, product, and mode are passed as lines of the files because
            # the information contained in them is not needed for registering results
            _archive_debug_result(self.config, result)
            if len(result) == 0: continue
            state_num = int(result['name'].split("_")[0])
            id = int(result['name'].split("_")[1])
            searchdata_id = "%d_%d" % (state_num, id)
            # Store information about the search into result_data for the
            # search_results.txt file in the state directory.
            try:
                job_type = self.job_table.get_row('wuid', id)['type']
            except TypeError:
                logger.warning("Could not find job type for search %s"
                               % searchdata_id)
                continue
            result['type'] = job_type
            if job_type is None:
                logger.warning("Could not find search data for search %s"
                               % searchdata_id)
            else:
                self.job_table.delete_row('wuid', id)
            result['wuid'] = id

            # If we are doing a search for a superbasin the results
            # could be for a different state.
            if self.superbasin:
                try:
                    state = self.superbasin.state_dict[state_num]
                except KeyError:
                    logger.warning("State of job %s is not part of "
                                   "the superbasin" % result['name'])
                    continue
            else:
                state = self.state

            # read in the results
            result['results'] = results_mapping(result)
            finds_before = (
                state.get_proc_own_search_count() if job_type == 'amsel' else None
            )
            if result['results']['termination_reason'] == 0:
                state.add_process(result, self.superbasin)
            elif result['results']['termination_reason'] == state.KNOWN_SADDLE:
                state.register_known_saddle(result, self.superbasin)
            else:
                state.register_bad_saddle(result, self.config.debug_keep_bad_saddles, superbasin=self.superbasin)
            if finds_before is not None:
                from eon.amsel_search import register_search
                register_search(state, result, finds_before)
            num_registered += 1

            if ((self.superbasin and self.superbasin.get_confidence() >= self.config.akmc_confidence) or
                (not self.superbasin and self.state.get_confidence() >= self.config.akmc_confidence)):
                if not self.config.debug_register_extra_results:
                    break

        # The in-process path has no client workdir, so the count is the
        # records just read.
        if inprocess:
            tot_searches = num_registered
        else:
            tot_searches = (
                len(os.listdir(self.config.path_jobs_in))
                * self.config.comm_job_bundle_size
            )

        t2 = time()
        logger.info("Processed %i results", num_registered)
        if tot_searches != num_registered:
            logger.info("Discarded approximately %i results" % (tot_searches - num_registered))
        elapsed = t2 - t1
        if elapsed > 0:
            logger.debug("Registered %.1f results per second", num_registered / elapsed)

        self.job_table.write()
        return num_registered


class ServerMinModeExplorer(MinModeExplorer):

    def __init__(self, states, previous_state, state, superbasin=None, config=None):
        self.search_id = 0

        self.wuid_to_search_id = {}
        self.process_searches = {}
        self.job_info = {}

        pickle_path = Path(config.path_root) / "explorer.pickle"
        if pickle_path.is_file():
            with pickle_path.open("rb") as f:
                tmp_dict = pickle.load(f)
            self.__dict__.update(tmp_dict)

        MinModeExplorer.__init__(self, states, previous_state, state, superbasin, config=config)

    def save(self):
        pickle_path = Path(self.config.path_root) / "explorer.pickle"
        d = self.__dict__.copy()
        del d['states']
        del d['previous_state']
        del d['state']
        del d['comm']
        with io.atomic_write(pickle_path, mode="wb") as f:
            pickle.dump(d, f, pickle.HIGHEST_PROTOCOL)

        log_path = Path(self.config.path_results) / "searches.log"
        with io.atomic_write(log_path) as f:
            f.write("%9s %13s %11s %10s\n" % ("search_id", "job_type", "status", "job_name"))
            for search_id in self.job_info:
                fmt = "%9i %13s %11s %10s\n"
                lines = {'saddle_search':None, 'min1':None, 'min2':None}
                for name, job in list(self.job_info[search_id].items()):
                    lines[job['type']] = fmt % (search_id, job['type'], job['status'], name)

                if lines['saddle_search']:
                    f.write(lines['saddle_search'])
                if lines['min1']:
                    f.write(lines['min1'])
                else:
                    f.write(fmt % (search_id, 'min1', 'not_running', ''))
                if lines['min2']:
                    f.write(lines['min2'])
                else:
                    f.write(fmt % (search_id, 'min2', 'not_running', ''))

    def explore(self):
        Path(self.config.path_jobs_in).mkdir(parents=True, exist_ok=True)

        MinModeExplorer.explore(self)

    def register_results(self):
        logger.info("Registering results")
        t1 = time()
        jobs_in = Path(self.config.path_jobs_in)
        if jobs_in.is_dir():
            try:
                shutil.rmtree(jobs_in)
            except OSError as msg:
                logger.error("Error cleaning up %s: %s", self.config.path_jobs_in, msg)
            else:
                jobs_in.mkdir(parents=True, exist_ok=True)

        Path(self.config.path_incomplete).mkdir(parents=True, exist_ok=True)

        # Function used by communicator to determine whether to keep a result
        def keep_result(name):
            # note that all processes are assigned to the current state
            state_num = int(name.split("_")[0])
            return (state_num == self.state.number and \
                    self.state.get_confidence(self.superbasin) < self.config.akmc_confidence)

        num_registered = 0
        for result in self.comm.get_results(self.config.path_jobs_in, keep_result):
            _archive_debug_result(self.config, result)
            state_num = int(result['name'].split("_")[0])
            id = int(result['name'].split("_")[1])
            searchdata_id = "%d_%d" % (state_num, id)

            if id not in self.wuid_to_search_id:
                logger.warning("No search id for result %s; skipping",
                               searchdata_id)
                continue
            search_id = self.wuid_to_search_id[id]
            if search_id not in self.process_searches:
                continue
            self.job_info[search_id][searchdata_id]['status'] = 'complete'
            final_result = self.process_searches[search_id].process_result(result)
            if final_result:
                results_dict = results_mapping(final_result)
                reason = results_dict['termination_reason']
                if reason == 0:
                    self.state.add_process(final_result)
                else:
                    final_result['wuid'] = id
                    self.state.register_bad_saddle(final_result, self.config.debug_keep_bad_saddles)
            else:
                ps = self.process_searches[search_id]
                saddle = ps.get_saddle()
                if saddle:
                    barrier = ps.data['barrier_reactant_to_product']
                    if self.state.find_repeat(ps.get_saddle_file(), barrier):
                        self.state.add_process(ps.build_result())
                        del self.process_searches[search_id]
            num_registered += 1
            if self.state.get_confidence(self.superbasin) >= self.config.akmc_confidence:
                if not self.config.debug_register_extra_results:
                    break

        # Approximate number of searches received
        tot_searches = len(os.listdir(self.config.path_jobs_in)) * self.config.comm_job_bundle_size

        t2 = time()
        logger.info("Processed %i results", num_registered)
        if tot_searches != num_registered:
            logger.info("Discarded approximately %i results" % (tot_searches - num_registered))
        elapsed = t2 - t1
        if elapsed > 0:
            logger.debug("Registered %.1f results per second", num_registered / elapsed)

        self.save()
        return num_registered

    def make_jobs(self):
        num_unsent = self.comm.queued_search_count()
        logger.info("Queued %i jobs" % num_unsent)
        num_in_progress = self.comm.in_progress_search_count()
        logger.info("Running %i jobs" % num_in_progress)
        num_total = num_unsent + num_in_progress
        num_to_make = max(self.config.comm_job_buffer_size - num_unsent, 0)
        if self.config.comm_job_max_size != 0:
            if num_total + num_to_make>= self.config.comm_job_max_size:
                num_to_make = max(0, self.config.comm_job_max_size - num_total)
                logger.info("Reached max_jobs")
        logger.info("Making %i jobs" % num_to_make)

        if num_to_make == 0:
            return

        jobs = []

        invariants = {}

        t1 = time()

        # start new searches
        for i in range(num_to_make):
            job = None
            for ps in list(self.process_searches.values()):
                job, job_type = ps.get_job(self.state.number)
                if job:
                    self.wuid_to_search_id[self.wuid] = ps.search_id
                    sid = ps.search_id
                    break

            if not job:
                displacement, mode, disp_type = self.generate_displacement()
                reactant = self.state.get_reactant()
                process_search = ProcessSearch(
                    reactant, displacement, mode, disp_type, self.search_id,
                    self.state.number, config=self.config,
                )
                self.process_searches[self.search_id] = process_search
                self.wuid_to_search_id[self.wuid] = self.search_id
                job, job_type = process_search.get_job(self.state.number)
                sid = self.search_id
                self.search_id += 1

            job['id'] = "%i_%i" % (self.state.number, self.wuid)
            job_entry = {'type':job_type, 'status':'running'}

            if sid not in self.job_info:
                self.job_info[sid] = {}
            self.job_info[sid][job['id']] = job_entry

            self.wuid += 1
            self.save_wuid()
            jobs.append(job)

        self.save()
        if self.config.recycling_on and self.nrecycled > 0:
            logger.info("Recycled %i saddles" % self.nrecycled)

        try:
            self.comm.submit_jobs(jobs, invariants)
        except Exception:
            logger.exception("Failed to submit searches")
        else:
            t2 = time()
            logger.info("Created " + str(len(jobs)) + " searches")
            elapsed = t2 - t1
            if elapsed > 0:
                logger.debug(
                    "Created %.2f searches per second",
                    num_to_make / elapsed,
                )


class ProcessSearch:
    def __init__(self, reactant, displacement, mode, disp_type, search_id,
                 state_number, config: ConfigClass = None):
        if config is None:
            raise TypeError("ProcessSearch requires a ConfigClass instance")
        self.config = config
        self.reactant = reactant
        self.displacement = displacement
        self.mode = mode
        self.search_id = search_id
        self.displacement_type = disp_type
        self.state_number = state_number

        # valid statuses are 'not_started', 'running', 'complete', 'unneeded', and 'error'
        self.job_statuses = {
                             'saddle_search':'not_started',
                             'min1':'not_started',
                             'min2':'not_started'
                            }

        unknown = "unknown_exit_code"
        self.job_termination_reasons = {
                'saddle_search':[ "good", unknown, "no_convex", "high_energy",
                                  "max_concave_iterations",
                                  "max_iterations", unknown, unknown, unknown,
                                  unknown, unknown, "potential_failed",
                                  "nonnegative_abort", "nonlocal abort",
                                  unknown, "md_trajectory_too_short",
                                  "no_negative_mode_at_saddle",
                                  "no_barrier", "zero_mode_abort",
                                  "optimizer_error", "dimer_lost_mode",
                                  "dimer_restored_best", "artn_error",
                                  "known_saddle"],
                'minimization':[ "good", "max_iterations", "potential_failed", ]}

        self.finished_jobs = []

        self.finished_saddle_name = None
        self.finished_min1_name = None
        self.finished_min2_name = None
        self.finished_reactant_name = None
        self.finished_product_name = None

        self.data = {
                      'termination_reason':0,
                      'potential_energy_saddle':None,
                      'potential_energy_reactant':None,
                      'potential_energy_product':None,
                      'barrier_reactant_to_product':None,
                      'barrier_product_to_reactant':None,
                      'prefactor_reactant_to_product':self.config.process_search_default_prefactor,
                      'prefactor_product_to_reactant':self.config.process_search_default_prefactor,
                      'displacement_saddle_distance':0.0,
                      'force_calls_saddle':0,
                      'force_calls_minimization':0,
                      'force_calls_prefactors':0,
                    }

    def get_job(self, state_number):
        if state_number != self.state_number:
            return None, None

        if True in [ s == 'error' for s in list(self.job_statuses.values()) ]:
            return None, None

        if self.job_statuses['saddle_search'] == 'not_started':
            self.job_statuses['saddle_search'] = 'running'
            return self.start_search(), 'saddle_search'

        if self.job_statuses['min1'] == 'not_started' and \
           self.job_statuses['saddle_search'] == 'complete':
            self.job_statuses['min1'] = 'running'
            return self.start_minimization('min1'), 'min1'

        if self.job_statuses['min2'] == 'not_started' and \
           self.job_statuses['saddle_search'] == 'complete':
            self.job_statuses['min2'] = 'running'
            return self.start_minimization('min2'), 'min2'

        return None, None

    def process_result(self, result):
        results_dat = results_mapping(result)
        job_type = results_dat['job_type']
        termination_code = results_dat['termination_reason']

        self.save_result(result)
        self.finished_jobs.append(result['name'])

        if job_type == 'saddle_search':
            self.data['termination_reason'] = termination_code
            logger.info("Search_id: %i saddle search complete" % self.search_id)
            if termination_code == 0:
                self.job_statuses[job_type] = 'complete'
            else:
                self.job_statuses[job_type] = 'error'
            self.finished_saddle_name = result['name']
            self.finish_search(result)

        elif job_type == 'minimization':
            if self.job_statuses['min1'] == 'running':
                min_name = 'min1'
                min_number = 1
                self.finished_min1_name = result['name']
            else:
                min_name = 'min2'
                min_number = 2
                self.finished_min2_name = result['name']

            self.job_statuses[min_name] = 'complete'
            logger.info("Search_id: %i minimization %i complete" % (self.search_id, min_number))

            if min_number == 2:
                self.finish_minimization(result)

        done = False not in  [ s == 'complete' for s in list(self.job_statuses.values()) ]
        if not done:
            done = True in [ s == 'error' for s in list(self.job_statuses.values()) ]

        if done:
            return self.build_result()

    def build_result(self):
        result = {}
        saddle_result = self.load_result(self.finished_saddle_name)

        if self.finished_reactant_name and self.finished_product_name:
            reactant_result = self.load_result(self.finished_reactant_name)
            result['reactant.con'] = reactant_result['min.con']
            product_result = self.load_result(self.finished_product_name)
            result['product.con'] = product_result['min.con']

        result['saddle.con'] = saddle_result['saddle.con']
        result['mode.dat'] = saddle_result['mode.dat']
        result['results'] = self.data

        results_string = '\n'.join([ "%s %s" % (v,k) for k,v in list(self.data.items()) ])
        result['results'] = self.data
        result['results.dat'] = io.StringIO(results_string)
        result['type'] = self.displacement_type
        result['search_id'] = self.search_id

        return result

    def get_saddle(self):
        if self.finished_saddle_name:
            saddle_result = self.load_result(self.finished_saddle_name)
            saddle = io.loadcon(saddle_result['saddle.con'])
        else:
            saddle = None
        return saddle

    def get_saddle_file(self):
        if self.finished_saddle_name:
            saddle_result = self.load_result(self.finished_saddle_name)
            saddle = saddle_result['saddle.con']
        else:
            saddle = None
        return saddle

    def start_minimization(self, which_min):
        job = {}

        saddle_path = Path(self.config.path_incomplete) / self.finished_saddle_name

        with (saddle_path / "mode.dat").open() as mode_file:
            mode = io.load_mode(mode_file)

        with (saddle_path / "saddle.con").open() as reactant_file:
            reactant = io.loadcon(reactant_file)

        if which_min == "min2":
            mode = -mode

        reactant.r += self.config.process_search_minimization_offset*mode

        reactIO = io.StringIO()
        io.savecon(reactIO, reactant)
        job['pos.con'] = reactIO

        ini_changes = [ ('Main', 'job', 'minimization') ]
        job['config.ini'] = io.modify_config(self.config.config_path, ini_changes)

        return job

    def finish_minimization(self, result):
        result1 = self.load_result(self.finished_min1_name)
        result2 = result

        atoms1 = io.loadcon(result1['min.con'])
        atoms2 = io.loadcon(result2['min.con'])

        results_dat1 = results_mapping(result1)
        results_dat2 = results_mapping(result2)
        self.data['force_calls_minimization'] += results_dat1['total_force_calls']
        self.data['force_calls_minimization'] += results_dat2['total_force_calls']

        is_reactant = lambda a: atoms.match(a, self.reactant, self.config.comp_eps_r, self.config.comp_neighbor_cutoff, False, check_rotation=self.config.comp_check_rotation, use_identical=self.config.comp_use_identical, remove_translation=self.config.comp_remove_translation)

        tc1 = results_mapping(result1)['termination_reason']
        tc2 = results_mapping(result2)['termination_reason']

        termination_reason1 = self.job_termination_reasons['minimization'][tc1]
        termination_reason2 = self.job_termination_reasons['minimization'][tc2]
        if termination_reason1 == 'max_iterations' or termination_reason2 == 'max_iterations':
            self.data['termination_reason'] = 9
            self.data['potential_energy_saddle'] = 0.0
            self.data['potential_energy_reactant'] = 0.0
            self.data['potential_energy_product'] = 0.0
            self.data['barrier_reactant_to_product'] = 0.0
            self.data['barrier_product_to_reactant'] = 0.0
            return

        # Check the connectivity of the process
        if (not is_reactant(atoms1) and not is_reactant(atoms2)) or \
           (is_reactant(atoms1) and is_reactant(atoms2)):
            # Not connected
            self.data['termination_reason'] = 6
            self.data['potential_energy_saddle'] = 0.0
            self.data['potential_energy_reactant'] = 0.0
            self.data['potential_energy_product'] = 0.0
            self.data['barrier_reactant_to_product'] = 0.0
            self.data['barrier_product_to_reactant'] = 0.0
            return
        elif is_reactant(atoms1):
            reactant_results_dat = results_dat1
            product_results_dat = results_dat2
            self.finished_reactant_name = self.finished_min1_name
            self.finished_product_name = self.finished_min2_name
        elif is_reactant(atoms2):
            reactant_results_dat = results_dat2
            product_results_dat = results_dat1
            self.finished_reactant_name = self.finished_min2_name
            self.finished_product_name = self.finished_min1_name

        self.data['potential_energy_reactant'] = reactant_results_dat['potential_energy']
        self.data['potential_energy_product'] = product_results_dat['potential_energy']

        self.data['barrier_reactant_to_product'] = self.data['potential_energy_saddle'] - \
                self.data['potential_energy_reactant']
        self.data['barrier_product_to_reactant'] = self.data['potential_energy_saddle'] - \
                self.data['potential_energy_product']

    def start_search(self):
        job = {}

        dispIO = io.StringIO()
        io.savecon(dispIO, self.displacement)
        job['displacement.con'] = dispIO

        modeIO = io.StringIO()
        io.save_mode(modeIO, self.mode, getattr(self.reactant, "free", None))
        job['direction.dat'] = modeIO

        reactIO = io.StringIO()
        io.savecon(reactIO, self.reactant)
        job['pos.con'] = reactIO

        ini_changes = [ ('Main', 'job', 'saddle_search') ]
        if self.displacement_type == 'amsel':
            ini_changes.append(AMSEL_START_IS_LOADED)
        job['config.ini'] = io.modify_config(self.config.config_path, ini_changes)

        return job

    def finish_search(self, result):
        results_dat = results_mapping(result)
        self.data.update(results_dat)
        reactant_energy = results_dat['potential_energy_reactant']
        barrier = results_dat['potential_energy_saddle'] - reactant_energy
        self.data['potential_energy_reactant'] = reactant_energy
        self.data['barrier_reactant_to_product'] = barrier

    def save_result(self, result):
        dir_path = Path(self.config.path_incomplete) / result["name"]
        dir_path.mkdir(parents=True, exist_ok=True)
        for k in result:
            if hasattr(result[k], "getvalue"):
                (dir_path / k).write_text(result[k].getvalue())
        # A mapping under results is the in-process record. The next
        # minimum is loaded from disk, and that load only sees files.
        scalars = result.get("results")
        results_dat = result.get("results.dat")
        if isinstance(scalars, dict) and not hasattr(results_dat, "getvalue"):
            buf = io.StringIO()
            io.save_results_dat(buf, scalars)
            (dir_path / "results.dat").write_text(buf.getvalue())

    def load_result(self, result_name):
        dir_path = Path(self.config.path_incomplete) / result_name
        result = {}
        for file_path in dir_path.iterdir():
            result[file_path.name] = io.StringIO(file_path.read_text())
        return result
