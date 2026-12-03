// Isolated TU: rgpot only (no eOn Potential.h) — avoids Cap'n Proto Potential
// clash.
// on_exit is a glibc extension. -std=c++20 hides it unless this is set
// before the libc headers.
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include "eon/potentials/Rgpot/RGPotEngine.h"
#include "eon/potentials/RgpotAdapter/ProcessMutex.h"
#include "eon/potentials/Rgpot/Backend.h"
#include "eon/potentials/Rgpot/CpmdMessage.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#if !defined(_WIN32)
#include <dlfcn.h>
#endif
#include "eon/potentials/Rgpot/RgpotGroupMpi.h"

#include <capnp/message.h>
#include <capnp/serialize.h>

#include "eon/potentials/Rgpot/GenericEngineLoader.h"
#include "eon/potentials/Rgpot/MetatomicEngineLoader.h"
#include "eon/potentials/Rgpot/XTBEngineLoader.h"
#include "rgpot/CPMDPot/CPMDPot.hpp"
#include "rgpot/CalculatorGroup.hpp"
#include "rgpot/EAMTable/EAMTablePot.hpp"
#include "rgpot/NWChemPot/NWChemPot.hpp"
#include "rgpot/rpc/Potentials.capnp.h"

using rgpot::types::AtomMatrix;

namespace {

// Serialized Cap'n Proto message (standard segment framing, word-aligned) as
// written by `capnp encode` or messageToFlatArray.
std::vector<::capnp::word> read_params_file(const std::string &path) {
  std::ifstream in(path, std::ios::binary | std::ios::ate);
  if (!in)
    throw std::runtime_error("RGPOT: cannot open params_path: " + path);
  const std::streamsize bytes = in.tellg();
  if (bytes <= 0 || (static_cast<size_t>(bytes) % sizeof(::capnp::word)) != 0)
    throw std::runtime_error(
        "RGPOT: params_path is not a capnp flat message: " + path);
  std::vector<::capnp::word> words(static_cast<size_t>(bytes) /
                                   sizeof(::capnp::word));
  in.seekg(0);
  in.read(reinterpret_cast<char *>(words.data()), bytes);
  if (!in)
    throw std::runtime_error("RGPOT: short read on params_path: " + path);
  return words;
}

std::string to_lower(std::string s) {
  for (char &c : s)
    c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  return s;
}

std::array<std::array<double, 3>, 3> box_from_row_major(const double *box) {
  std::array<std::array<double, 3>, 3> out{};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      out[static_cast<size_t>(i)][static_cast<size_t>(j)] = box[i * 3 + j];
  return out;
}

bool looks_like_dft_xc(const std::string &s) {
  if (s.empty())
    return false;
  static const char *k[] = {"b3lyp", "blyp", "pbe",    "pw91",    "bp86",
                            "hcth",  "ft97", "hfexch", "xperpbe", nullptr};
  for (int i = 0; k[i]; ++i) {
    if (s.size() >= std::char_traits<char>::length(k[i]) &&
        s.compare(0, std::char_traits<char>::length(k[i]), k[i]) == 0)
      return true;
  }
  return false;
}

/** Map eOn/native XTB paramset names to RGPOT_XTB_METHOD_* ABI codes. */
int xtb_method_from_paramset(const std::string &paramset) {
  const std::string p = to_lower(paramset);
  if (p == "gfnff" || p == "gfn-ff")
    return RGPOT_XTB_METHOD_GFNFF;
  if (p == "gfn0xtb" || p == "gfn0" || p == "gfn0-xtb")
    return RGPOT_XTB_METHOD_GFN0;
  if (p == "gfn1xtb" || p == "gfn1" || p == "gfn1-xtb")
    return RGPOT_XTB_METHOD_GFN1;
  if (p == "gfn2xtb" || p == "gfn2" || p == "gfn2-xtb" || p.empty())
    return RGPOT_XTB_METHOD_GFN2;
  throw std::runtime_error(
      "RGPOT(xtb): paramset must be GFNFF, GFN0xTB, GFN1xTB, or GFN2xTB "
      "(got '" +
      paramset + "')");
}

// Ranks mpirun assigned. 1 when this process was not started under mpirun,
// so a one-process test does not call MPI_Init.
int mpi_world_hint() {
  const char *s = std::getenv("OMPI_COMM_WORLD_SIZE");
  if (s == nullptr || s[0] == '\0')
    s = std::getenv("PMI_SIZE");
  if (s == nullptr || s[0] == '\0')
    return 1;
  return std::atoi(s);
}

void pin_cpmd_library(const std::string &path) {
#if !defined(_WIN32)
  // A later dlclose must not run Fortran destructors. The mapping stays
  // until process exit, and the grouped exit path does not run them.
  const char *name = path.empty() ? "libcpmdc.so" : path.c_str();
  dlopen(name, RTLD_NOW | RTLD_NOLOAD | RTLD_GLOBAL | RTLD_NODELETE);
#else
  static_cast<void>(path);
#endif
}

// librgpot_pot_mpi, the MPI half of the calculator groups, or nullptr.
// Loaded on first use only, so a process started without an MPI launcher
// never maps libmpi. Search: EON_RGPOT_MPI_LIBRARY, the file next to this
// library, then the linker path.
const EonRgpotGroupMpi *group_mpi() {
#if defined(__linux__)
  static const EonRgpotGroupMpi *api = [] {
    std::vector<std::string> candidates;
    if (const char *e = std::getenv("EON_RGPOT_MPI_LIBRARY"); e && *e)
      candidates.emplace_back(e);
    Dl_info info{};
    if (dladdr(reinterpret_cast<void *>(&group_mpi), &info) != 0 &&
        info.dli_fname != nullptr) {
      std::string self(info.dli_fname);
      const auto slash = self.rfind('/');
      if (slash != std::string::npos)
        candidates.push_back(self.substr(0, slash + 1) + "librgpot_pot_mpi.so");
    }
    candidates.emplace_back("librgpot_pot_mpi.so");
    for (const auto &path : candidates) {
      void *h = dlopen(path.c_str(), RTLD_NOW | RTLD_GLOBAL);
      if (h == nullptr)
        continue;
      using Entry = const EonRgpotGroupMpi *(*)();
      auto entry = reinterpret_cast<Entry>(dlsym(h, "eon_rgpot_group_mpi_v1"));
      const EonRgpotGroupMpi *table = entry ? entry() : nullptr;
      if (table != nullptr && table->version == EON_RGPOT_GROUP_MPI_VERSION)
        return table;
    }
    return static_cast<const EonRgpotGroupMpi *>(nullptr);
  }();
  return api;
#else
  return nullptr;
#endif
}

// Every rank calls this when started under an MPI launcher. False when any
// rank failed; message is then the lowest failing rank's text.
bool agree_construction(std::string &message) {
  const EonRgpotGroupMpi *api = group_mpi();
  if (api == nullptr)
    return message.empty();
  std::array<char, 4096> shared{};
  if (api->agree(message.c_str(), shared.data(), shared.size()) != 0)
    return true;
  message.assign(shared.data());
  return false;
}

} // namespace

std::string nwchemDftInputBlock(const std::string &theory,
                                const std::string &scfType, int multiplicity,
                                const std::string &existing) {
  if (!existing.empty()) {
    return existing;
  }
  const std::string theoryKey = to_lower(theory);
  const std::string scfKey = to_lower(scfType);
  if (theoryKey == "dft" && looks_like_dft_xc(scfKey)) {
    return "dft\n  xc " + scfType + "\n  mult " + std::to_string(multiplicity) +
           "\nend";
  }
  if (looks_like_dft_xc(theoryKey)) {
    return "dft\n  xc " + theory + "\n  mult " + std::to_string(multiplicity) +
           "\nend";
  }
  return {};
}

namespace eon {
::CPMDParams::Builder fillCpmdParams(::capnp::MallocMessageBuilder &msg,
                                     const RGPotEngineOptions &opt) {
  ::CPMDParams::Builder params = msg.initRoot<::CPMDParams>();
  if (!opt.params_path.empty()) {
    const auto words = read_params_file(opt.params_path);
    ::capnp::FlatArrayMessageReader reader(
        kj::arrayPtr(words.data(), words.size()));
    msg.setRoot(reader.getRoot<::CPMDParams>());
    params = msg.getRoot<::CPMDParams>();
  } else {
    params.setFunctional(opt.functional);
    params.setCutOffRy(opt.cutoff_ry);
    params.setCharge(opt.charge);
    params.setMultiplicity(opt.multiplicity);
    if (!opt.title.empty())
      params.setTitle(opt.title);
    if (opt.memory_mb > 0)
      params.setMemoryMb(static_cast<uint32_t>(opt.memory_mb));
  }
  if (!opt.engine_path.empty())
    params.setEnginePath(opt.engine_path);
  else if (!opt.engine_library.empty())
    params.setEnginePath(opt.engine_library);
  if (!opt.engine_root.empty())
    params.setCpmdRoot(opt.engine_root);
  if (!opt.scratch_dir.empty())
    params.setScratchDir(opt.scratch_dir);
  if (!opt.permanent_dir.empty())
    params.setPermanentDir(opt.permanent_dir);

  std::string block = opt.input_block;
  if (block.empty()) {
    if (const char *env = std::getenv("RGPOT_CPMD_INPUT_BLOCK"))
      block = env;
  }
  if (!block.empty()) {
    std::vector<std::string> kept;
    {
      auto existing = params.getInputBlocks();
      kept.reserve(existing.size());
      for (auto text : existing)
        kept.emplace_back(text.cStr());
    }
    auto blocks = params.initInputBlocks(kept.size() + 1);
    for (std::size_t i = 0; i < kept.size(); ++i)
      blocks.set(i, kept[i]);
    blocks.set(kept.size(), block);
  }
  return params;
}
} // namespace eon

struct RGPotEngine::Impl {
  enum class Backend { Nwchemc, Cpmdc, Eam, Metatomic, Uma, Orca, Xtb };
  Backend backend{Backend::Nwchemc};
  std::unique_ptr<rgpot::NWChemPot> nwchem;
  std::unique_ptr<rgpot::CPMDPot> cpmd;
  std::unique_ptr<rgpot::EAMTablePot> eam;
  std::unique_ptr<MetatomicEngineLoader> metatomic;
  std::unique_ptr<GenericEngineLoader> plugin;
  std::unique_ptr<XTBEngineLoader> xtb;
  // Calculator groups (cpmdc, ranks_per_image > 0). One group when off.
  int groups{1};
  int group{0};
  int world{1};
  bool module_down{false};
};

RGPotEngine::RGPotEngine(const RGPotEngineOptions &opt)
    : impl_(std::make_unique<Impl>()) {
  backend_ = eonc::canonicalRgpotBackend(opt.backend);
  if (backend_ == "nwchemc") {
    impl_->backend = Impl::Backend::Nwchemc;
    ::capnp::MallocMessageBuilder msg;
    auto params = msg.initRoot<::NWChemParams>();
    params.setBasis(opt.basis);
    params.setTheory(opt.theory);
    params.setScfType(opt.scf_type);
    params.setCharge(opt.charge);
    params.setMultiplicity(opt.multiplicity);
    if (!opt.engine_path.empty())
      params.setEnginePath(opt.engine_path);
    else if (!opt.engine_library.empty())
      params.setEnginePath(opt.engine_library);
    if (!opt.engine_root.empty())
      params.setNwchemRoot(opt.engine_root);
    if (!opt.title.empty())
      params.setTitle(opt.title);
    if (opt.memory_mb > 0)
      params.setMemoryMb(static_cast<uint32_t>(opt.memory_mb));
    if (!opt.scratch_dir.empty())
      params.setScratchDir(opt.scratch_dir);
    // DFT XC as inputBlocks when theory=dft and scfType is an XC label
    std::string block = opt.input_block;
    if (block.empty()) {
      if (const char *env = std::getenv("RGPOT_NWCHEM_INPUT_BLOCK"))
        block = env;
    }
    if (block.empty()) {
      block = nwchemDftInputBlock(opt.theory, opt.scf_type, opt.multiplicity,
                                  block);
    }
    if (!block.empty()) {
      auto blocks = params.initInputBlocks(1);
      blocks.set(0, block);
    }
    impl_->nwchem = std::make_unique<rgpot::NWChemPot>(params.asReader());
    if (!impl_->nwchem->available())
      throw std::runtime_error(
          "RGPOT(nwchemc): engine not available (set NWCHEMC_LIBRARY / "
          "RGPOT_NWCHEMC_ENGINE or [RgpotPot] engine_path)");
  } else if (backend_ == "cpmdc") {
    impl_->backend = Impl::Backend::Cpmdc;
    std::string local_error;
    ::capnp::MallocMessageBuilder msg;
    try {
      static_cast<void>(eon::fillCpmdParams(msg, opt));
    } catch (const std::exception &ex) {
      local_error = ex.what();
    }
    // Several ranks: agree before MPI_Comm_split. One rank that cannot
    // read params_path must not leave the others inside the split.
    if (mpi_world_hint() <= 1 && !local_error.empty())
      throw std::runtime_error(local_error);
    // rgpot reports MPI only once MPI_Init has run, and agree_construction
    // is what initialises it, so the agreement keys on the launch size.
    if (mpi_world_hint() > 1 && !agree_construction(local_error)) {
      armGroupedExit();
      throw std::runtime_error(
          local_error.empty()
              ? std::string(
                    "RGPOT(cpmdc): a rank failed before the calculator split")
              : local_error);
    }
    if (!local_error.empty())
      throw std::runtime_error(local_error);
    if (::rgpot::calculatorsUseMpi()) {
      // Collective on MPI_COMM_WORLD, before the engine holds a session.
      // cpmdc adopts a calculator communicator only while no session is
      // live, and CPMD's mp_start reads that communicator. The CPMDPot
      // built below finds the split made and hands its engine the group
      // communicator before it creates its session.
      // ranks_per_image = 0 is one calculator on the whole world.
      const rgpot::CalculatorGroup g =
          ::rgpot::bindCalculators(opt.ranks_per_image);
      ::rgpot::finalizeMpiAtExit();
      if (mpi_world_hint() > 1)
        armGroupedExit();
      if (g.index < 0)
        throw std::runtime_error(
            "RGPOT(cpmdc): ranks_per_image=" +
            std::to_string(opt.ranks_per_image) +
            " does not divide the MPI world into calculator groups");
      impl_->groups = ::rgpot::calculatorCount();
      impl_->group = g.index;
      impl_->world = ::rgpot::calculatorWorldSize();
    } else if (opt.ranks_per_image > 0) {
      throw std::runtime_error(
          "RGPOT(cpmdc): ranks_per_image needs rgpot built with MPI "
          "(-Drgpot:with_mpi=enabled)");
    }
    try {
      impl_->cpmd = std::make_unique<rgpot::CPMDPot>(
          msg.getRoot<::CPMDParams>().asReader());
      pin_cpmd_library(opt.engine_path.empty() ? opt.engine_library
                                               : opt.engine_path);
      if (!impl_->cpmd->available())
        throw std::runtime_error(
            "RGPOT(cpmdc): engine not available (set CPMDC_LIBRARY / "
            "RGPOT_CPMDC_ENGINE or [RgpotPot] engine_path)");
    } catch (const std::exception &ex) {
      local_error = ex.what();
    }
    // A rank whose engine did not load or refused the group communicator
    // must not leave the others waiting in the first force.
    if (mpi_world_hint() > 1 && !agree_construction(local_error))
      throw std::runtime_error(
          local_error.empty()
              ? std::string("RGPOT(cpmdc): a rank failed to load the engine")
              : local_error);
    if (!local_error.empty())
      throw std::runtime_error(local_error);
  } else if (backend_ == "eam" || backend_ == "eamtable") {
    backend_ = "eam";
    impl_->backend = Impl::Backend::Eam;
    if (opt.table_path.empty())
      throw std::runtime_error(
          "RGPOT(eam): [RgpotPot] table_path is empty or missing; set it to "
          "the EAM table file");
    rgpot::EAMTableConfig config;
    config.path = opt.table_path;
    config.skin = opt.neighbor_skin;
    const std::string format = to_lower(opt.table_format);
    if (format == "funcfl" || format == "eam")
      config.format = rgpot::EAMTableFormat::Funcfl;
    else if (format == "setfl" || format == "eam/alloy" || format == "alloy")
      config.format = rgpot::EAMTableFormat::Setfl;
    else if (format == "fs" || format == "eam/fs" ||
             format == "finnis-sinclair")
      config.format = rgpot::EAMTableFormat::FinnisSinclair;
    else
      throw std::runtime_error("RGPOT(eam): unknown table format '" +
                               opt.table_format + "'");
    impl_->eam = std::make_unique<rgpot::EAMTablePot>(config);
  } else if (backend_ == "metatomic" || backend_ == "mta" ||
             backend_ == "metatomicpot") {
    backend_ = "metatomic";
    impl_->backend = Impl::Backend::Metatomic;
    MetatomicEngineOptions mopt;
    mopt.model_path = opt.model_path;
    mopt.device = opt.device;
    mopt.length_unit = opt.length_unit;
    mopt.extensions_directory = opt.extensions_directory;
    mopt.check_consistency = opt.check_consistency;
    mopt.uncertainty_threshold = opt.uncertainty_threshold;
    mopt.engine_path =
        !opt.engine_path.empty() ? opt.engine_path : opt.engine_library;
    mopt.torch_determinism_strict = opt.torch_determinism_strict;
    impl_->metatomic = std::make_unique<MetatomicEngineLoader>(mopt);
    if (!impl_->metatomic->available())
      throw std::runtime_error(
          "RGPOT(metatomic): engine not available (set RGPOT_METATOMIC_ENGINE "
          "or [RgpotPot] engine_path to librgpot_metatomic_engine.so)");
  } else if (backend_ == "orca") {
    impl_->backend = Impl::Backend::Orca;
    if (opt.params_path.empty())
      throw std::runtime_error(
          "RGPOT(orca): params_path needs a serialized OrcaParams message");
    auto words = read_params_file(opt.params_path);
    const auto bytes = kj::arrayPtr(words.data(), words.size()).asBytes();
    GenericEngineOptions gopt;
    gopt.library = "liborca_engine.so";
    gopt.env_var = "RGPOT_ORCA_ENGINE";
    gopt.engine_path =
        opt.engine_path.empty() ? opt.engine_library : opt.engine_path;
    gopt.tag = "orca";
    gopt.config.assign(bytes.begin(), bytes.end());
    impl_->plugin = std::make_unique<GenericEngineLoader>(gopt);
  } else if (backend_ == "uma") {
    impl_->backend = Impl::Backend::Uma;
    GenericEngineOptions gopt;
    gopt.library = "libuma_engine.so";
    gopt.env_var = "RGPOT_UMA_ENGINE";
    gopt.engine_path =
        !opt.engine_path.empty() ? opt.engine_path : opt.engine_library;
    gopt.tag = "uma";
    {
      ::capnp::MallocMessageBuilder msg;
      auto params = msg.initRoot<::UmaParams>();
      params.setModelPath(opt.model_path);
      params.setTaskName(opt.task_name);
      params.setDevice(opt.device);
      params.setCharge(opt.charge);
      params.setSpin(opt.multiplicity);
      const auto words = ::capnp::messageToFlatArray(msg);
      const auto bytes = words.asBytes();
      gopt.config.assign(bytes.begin(), bytes.end());
    }
    impl_->plugin = std::make_unique<GenericEngineLoader>(gopt);
    if (!impl_->plugin->available())
      throw std::runtime_error(
          "RGPOT(uma): engine not available (set RGPOT_UMA_ENGINE or "
          "[RgpotPot] engine_path to libuma_engine.so)");
  } else if (backend_ == "xtb") {
    impl_->backend = Impl::Backend::Xtb;
    XTBEngineOptions xopt;
    xopt.method = xtb_method_from_paramset(opt.xtb_paramset);
    xopt.accuracy = opt.xtb_accuracy;
    xopt.electronic_temperature = opt.xtb_electronic_temperature;
    xopt.max_iterations = opt.xtb_max_iterations;
    xopt.charge = opt.xtb_charge;
    xopt.uhf = opt.xtb_uhf;
    xopt.engine_path =
        !opt.engine_path.empty() ? opt.engine_path : opt.engine_library;
    impl_->xtb = std::make_unique<XTBEngineLoader>(xopt);
    if (!impl_->xtb->available())
      throw std::runtime_error(
          "RGPOT(xtb): engine not available (set RGPOT_XTB_ENGINE or "
          "[RgpotPot] engine_path to librgpot_xtb_engine.so)");
  } else {
    throw std::runtime_error(
        "RGPOT: unknown backend '" + opt.backend +
        "' (expected nwchemc, cpmdc, eam, metatomic, orca, uma, or xtb)");
  }
}

std::string RGPotEngine::pluginVersion() const {
  return impl_->plugin ? impl_->plugin->version() : std::string{};
}

void RGPotEngine::attachCache(const std::string &path) {
  if (!impl_->plugin)
    throw std::runtime_error(
        "RGPOT(" + backend_ +
        "): result cache requires an engine with the cache ABI");
  impl_->plugin->attachCache(path);
}

void RGPotEngine::detachCache() noexcept {
  if (impl_->plugin)
    impl_->plugin->detachCache();
}

std::array<std::uint64_t, 2> RGPotEngine::cacheCounts() const {
  if (!impl_->plugin)
    throw std::runtime_error("RGPOT(" + backend_ + "): no engine cache");
  return impl_->plugin->cacheCounts();
}

RGPotEngine::~RGPotEngine() = default;

int RGPotEngine::calculatorGroups() const noexcept {
  return impl_ ? impl_->groups : 1;
}

int RGPotEngine::calculatorIndex() const noexcept {
  return impl_ ? impl_->group : 0;
}

int RGPotEngine::calculatorWorld() const noexcept {
  return impl_ ? impl_->world : 1;
}

int RGPotEngine::worldRank() const noexcept {
  if (!impl_ || impl_->world <= 1)
    return 0;
  const rgpot::CalculatorGroup &g = ::rgpot::thisCalculator();
  return g.index * g.ranks + g.rank_in_group;
}

void RGPotEngine::finalizeMpiAtExit() const {
  if (impl_ && impl_->world > 1)
    ::rgpot::finalizeMpiAtExit();
}

bool RGPotEngine::mpiAbortRequested() noexcept {
  return ::rgpot::mpiAbortRequested();
}

void RGPotEngine::armGroupedExit() const {
#if defined(__linux__)
  if (mpi_world_hint() <= 1)
    return;
  const EonRgpotGroupMpi *api = group_mpi();
  if (api == nullptr || api->hard_exit == nullptr)
    return;
  // A library loaded during the run can register an exit handler after
  // the first call. Registering again puts this handler last, so it runs
  // first and _Exit skips those destructors. The handler does not return.
  ::on_exit(api->hard_exit, nullptr);
#else
  static_cast<void>(this);
#endif
}

void RGPotEngine::shutdownModule() noexcept {
  if (!impl_ || impl_->module_down)
    return;
  impl_->module_down = true;
#if !defined(_WIN32)
  if (auto *fin =
          reinterpret_cast<void (*)()>(dlsym(RTLD_DEFAULT, "cpmdc_finalize")))
    fin();
  pin_cpmd_library({});
#endif
}

void RGPotEngine::broadcastFromDriver(void *data, std::size_t bytes) const {
  if (!impl_ || impl_->world <= 1 || bytes == 0)
    return;
  // World rank 0 is the first rank of calculator 0.
  if (::rgpot::shareFromCalculator(0, data, bytes) == 0)
    throw std::runtime_error("RGPOT: could not broadcast from the driver rank");
}

bool RGPotEngine::shareResult(int owner, long N, double *F, double *U, bool ok,
                              std::string &error) const {
  if (!impl_ || impl_->world <= 1) {
    static_cast<void>(error);
    return ok;
  }
  // Slot 0 carries the owner's status, so a failed evaluation reaches
  // every rank through the same broadcast as a good one.
  std::vector<double> buf(static_cast<size_t>(3 * N + 2));
  if (owner == impl_->group) {
    buf[0] = ok ? 1.0 : 0.0;
    buf[1] = *U;
    std::copy(F, F + 3 * N, buf.begin() + 2);
  }
  if (::rgpot::shareFromCalculator(owner, buf.data(),
                                   buf.size() * sizeof(double)) == 0)
    throw std::runtime_error("RGPOT: could not share a calculator result");
  *U = buf[1];
  std::copy(buf.begin() + 2, buf.end(), F);
  // The owner's engine text travels with the status. Other ranks hold an
  // empty string until this broadcast.
  std::array<char, 512> msg{};
  if (owner == impl_->group && !error.empty()) {
    const auto n = std::min(error.size(), msg.size() - 1);
    std::memcpy(msg.data(), error.data(), n);
  }
  if (::rgpot::shareFromCalculator(owner, msg.data(), msg.size()) == 0)
    throw std::runtime_error("RGPOT: could not share a calculator error");
  if (msg[0] != '\0')
    error.assign(msg.data());
  return buf[0] == 1.0;
}

bool RGPotEngine::available() const {
  if (!impl_)
    return false;
  if (impl_->backend == Impl::Backend::Nwchemc && impl_->nwchem)
    return impl_->nwchem->available();
  if (impl_->backend == Impl::Backend::Cpmdc && impl_->cpmd)
    return impl_->cpmd->available();
  if (impl_->backend == Impl::Backend::Eam && impl_->eam)
    return true;
  if (impl_->backend == Impl::Backend::Metatomic && impl_->metatomic)
    return impl_->metatomic->available();
  if (impl_->plugin)
    return impl_->plugin->available();
  if (impl_->backend == Impl::Backend::Xtb && impl_->xtb)
    return impl_->xtb->available();
  return false;
}

namespace {
// rgpot gained per-key orbitals after 3.4.0; an older rgpot has neither
// call, and its CPMD session keeps one stored copy.
template <class Pot> void select_orbitals(Pot &pot, std::int64_t key) {
  if constexpr (requires { pot.selectOrbitals(key); })
    pot.selectOrbitals(key);
}

template <class Pot> bool keeps_orbitals_per_key(const Pot &pot) {
  if constexpr (requires { pot.keepsOrbitalsPerKey(); })
    return pot.keepsOrbitalsPerKey();
  else
    return false;
}
} // namespace

void RGPotEngine::selectOrbitals(std::int64_t key) const {
  if (impl_ && impl_->backend == Impl::Backend::Cpmdc && impl_->cpmd)
    select_orbitals(*impl_->cpmd, key);
}

bool RGPotEngine::keepsOrbitalsPerKey() const {
  return impl_ && impl_->backend == Impl::Backend::Cpmdc && impl_->cpmd &&
         keeps_orbitals_per_key(*impl_->cpmd);
}

void RGPotEngine::force(long N, const double *R, const int *atomicNrs,
                        double *F, double *U, const double *box) const {
  // The generic plugin ABI does not expose a reentrancy declaration.
  // The engine also owns native NWChem and CPMD process-global state.
  const std::lock_guard lock(eonc::rgpotProcessMutex());
  forceEngine(N, R, atomicNrs, F, U, box);
  // Set on one rank by the multi-rank failure test. The text is the
  // engine error that rank has to deliver to rank 0. It is raised after
  // the engine call, where an engine error surfaces, so the rank has
  // already taken part in every collective the engine runs.
  if (const char *fail = std::getenv("RGPOT_FORCE_FAIL")) {
    if (fail[0] != '\0')
      throw std::runtime_error(fail);
  }
}

void RGPotEngine::forceEngine(long N, const double *R, const int *atomicNrs,
                              double *F, double *U, const double *box) const {
  if (N <= 0)
    throw std::runtime_error("RGPotEngine::force called with N <= 0");

  AtomMatrix positions(static_cast<int>(N), 3);
  for (long i = 0; i < N; ++i) {
    const int ii = static_cast<int>(i);
    positions(ii, 0) = R[3 * i + 0];
    positions(ii, 1) = R[3 * i + 1];
    positions(ii, 2) = R[3 * i + 2];
  }
  std::vector<int> atmtypes(atomicNrs, atomicNrs + N);
  const auto cell = box_from_row_major(box);

  if (impl_->backend == Impl::Backend::Metatomic) {
    impl_->metatomic->force(N, R, atomicNrs, F, U, nullptr, box);
    return;
  }
  if (impl_->backend == Impl::Backend::Orca) {
    const std::array<double, 9> isolatedBox{};
    impl_->plugin->force(N, R, atomicNrs, F, U, nullptr, isolatedBox.data());
    return;
  }
  if (impl_->backend == Impl::Backend::Uma) {
    // A molecular .con may omit the cell. A 25 A diagonal stands in, so
    // a singular box does not reach the neighbor list.
    const bool got_cell = box && box[0] > 0.0 && box[4] > 0.0 && box[8] > 0.0;
    std::array<double, 9> cell_sub{};
    const double *effective_box = box;
    if (!got_cell) {
      cell_sub[0] = cell_sub[4] = cell_sub[8] = 25.0;
      effective_box = cell_sub.data();
    }
    impl_->plugin->force(N, R, atomicNrs, F, U, nullptr, effective_box);
    return;
  }
  if (impl_->backend == Impl::Backend::Xtb) {
    impl_->xtb->force(N, R, atomicNrs, F, U, nullptr, box);
    return;
  }

  // rgpot >= 2.5.0: operator() returns (energy, forces, variance).
  std::tuple<double, AtomMatrix, double> result;
  if (impl_->backend == Impl::Backend::Nwchemc)
    result = (*impl_->nwchem)(positions, atmtypes, cell);
  else if (impl_->backend == Impl::Backend::Eam)
    result = (*impl_->eam)(positions, atmtypes, cell);
  else
    result = (*impl_->cpmd)(positions, atmtypes, cell);

  *U = std::get<0>(result);
  const auto &forces = std::get<1>(result);
  for (long i = 0; i < N; ++i) {
    const int ii = static_cast<int>(i);
    F[3 * i + 0] = forces(ii, 0);
    F[3 * i + 1] = forces(ii, 1);
    F[3 * i + 2] = forces(ii, 2);
  }
}
