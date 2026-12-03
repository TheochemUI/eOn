#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>

struct RGPotEngineOptions {
  std::string backend;
  std::string basis{"sto-3g"};
  std::string theory{"scf"};
  std::string scf_type{"rhf"};
  std::string functional{"BLYP"};
  double cutoff_ry{70.0};
  int charge{0};
  int multiplicity{1};
  std::string engine_path;
  std::string engine_library;
  std::string engine_root;
  std::string title;
  int memory_mb{0};
  std::string scratch_dir;
  // NWChem inputBlocks, or CPMD text appended to inputBlocks.
  std::string input_block;
  std::string permanent_dir; // CPMD FILEPATH for RESTART files (cpmdc)
  // Serialized OrcaParams for ORCA, or an optional CPMDParams for CPMD.
  std::string params_path;
  int ranks_per_image{0}; // cpmdc: ranks per calculator group, 0 = off
  // Metatomic (backend=metatomic): dlopen libmetatomic_engine.so
  std::string model_path;
  std::string device{"cpu"};
  std::string length_unit{"angstrom"};
  std::string extensions_directory;
  bool check_consistency{false};
  double uncertainty_threshold{-1.0};
  bool torch_determinism_strict{false};
  // XTB (backend=xtb): dlopen libxtb_engine.so — not native -Dwith_xtb link
  std::string xtb_paramset{"GFN2xTB"}; // GFNFF / GFN0xTB / GFN1xTB / GFN2xTB
  double xtb_accuracy{1.0};
  double xtb_electronic_temperature{300.0};
  int xtb_max_iterations{250};
  double xtb_charge{0.0};
  int xtb_uhf{0};
  // UMA (backend=uma): dlopen libuma_engine.so through the generic engine
  // C ABI. model_path is the AOTI package; charge and multiplicity ride
  // the shared fields.
  std::string task_name{"omol"};
  // Native rgpot EAMTable (backend=eam).
  std::string table_path;
  std::string table_format{"setfl"};
  double neighbor_skin{1.0};
};

/// NWChem input block for a DFT theory. Empty when `existing` is set or
/// the theory is not DFT. `theory` is matched without regard to case.
std::string nwchemDftInputBlock(const std::string &theory,
                                const std::string &scfType, int multiplicity,
                                const std::string &existing);

/** Opaque rgpot-backed engine (nwchemc / cpmdc / metatomic / orca / uma / xtb).
 */
/** Opaque rgpot-backed engine. */
class RGPotEngine {
public:
  explicit RGPotEngine(const RGPotEngineOptions &opt);
  [[nodiscard]] std::string pluginVersion() const;
  void attachCache(const std::string &path);
  void detachCache() noexcept;
  [[nodiscard]] std::array<std::uint64_t, 2> cacheCounts() const;
  ~RGPotEngine();
  RGPotEngine(const RGPotEngine &) = delete;
  RGPotEngine &operator=(const RGPotEngine &) = delete;

  [[nodiscard]] const std::string &backend() const noexcept { return backend_; }
  [[nodiscard]] bool available() const;
  void force(long N, const double *R, const int *atomicNrs, double *F,
             double *U, const double *box) const;
  /// Names the calculation the next force() belongs to (cpmdc: the engine
  /// keeps converged orbitals per key, so each image or bead starts its
  /// SCF from its own previous orbitals). Other backends ignore it.
  void selectOrbitals(std::int64_t key) const;
  /// True when the engine keeps converged orbitals per key.
  [[nodiscard]] bool keepsOrbitalsPerKey() const;

  /// Number of calculator groups the MPI world is split into (1 when
  /// ranks_per_image is off) and the group this rank belongs to.
  [[nodiscard]] int calculatorGroups() const noexcept;
  [[nodiscard]] int calculatorIndex() const noexcept;
  /// Ranks in the MPI world the groups were bound on (1 without MPI).
  [[nodiscard]] int calculatorWorld() const noexcept;
  /// This process's rank in that world (0 without MPI).
  [[nodiscard]] int worldRank() const noexcept;
  /// Collective on MPI_COMM_WORLD: every rank leaves with world rank 0's
  /// bytes. A no-op on one rank.
  void broadcastFromDriver(void *data, std::size_t bytes) const;
  /// Registers MPI_Finalize at exit (once per process) when the world has
  /// more than one rank.
  void finalizeMpiAtExit() const;
  /// After MPI_Finalize, _Exit. Library destructors do not run on a
  /// finalized MPI world. When rgpot requested an abort at exit (a failed
  /// engine call), MPI_Abort replaces MPI_Finalize. No-op unless this
  /// process was started as one of several ranks.
  void armGroupedExit() const;
  /// True once rgpot asked for MPI_Abort at exit in this process.
  [[nodiscard]] static bool mpiAbortRequested() noexcept;
  /// Calls cpmdc_finalize while the engine is still mapped. MPI stays up.
  void shutdownModule() noexcept;
  /// Collective on MPI_COMM_WORLD: every rank leaves with the energy and
  /// the 3N forces computed by the first rank of group `owner`. Only
  /// CPMD's parent rank holds the true forces, so this also keeps the
  /// ranks of one group on the same step. `ok` is the owner's status;
  /// the return value is the owner's status on every rank. `error` is
  /// the owner's engine message on every rank.
  bool shareResult(int owner, long N, double *F, double *U, bool ok,
                   std::string &error) const;

private:
  // The engine call itself; force() adds the test failure hook after it.
  void forceEngine(long N, const double *R, const int *atomicNrs, double *F,
                   double *U, const double *box) const;
  struct Impl;
  std::unique_ptr<Impl> impl_;
  std::string backend_;
};
