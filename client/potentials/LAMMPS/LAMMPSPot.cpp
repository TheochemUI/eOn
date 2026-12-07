/*
** This file is part of eOn.
**
** SPDX-License-Identifier: BSD-3-Clause
**
** Copyright (c) 2010--present, eOn Development Team
** All rights reserved.
**
** Repo:
** https://github.com/TheochemUI/eOn
*/
#include "eon/potentials/LAMMPS/LAMMPSPot.h"
#include "eon/EonLogger.h"
#include "eon/Parameters.h"
#include "eon/fpe_handler.h"
#include "eon/potentials/LAMMPS/LammpsLoader.h"

#include <atomic>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <format>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>

#if !defined(EONMPI) && !defined(IS_WINDOWS)
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include <csignal>
#include <poll.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

#ifdef EONMPI
#define LAMMPS_LIB_MPI
#include "eon/ParametersMpi.h"
#endif

LAMMPSPot::LAMMPSPot(const eonc::Parameters &p)
    : LAMMPSPot(p, eonc::LammpsLoader::instance(), true) {}

LAMMPSPot::LAMMPSPot(const eonc::Parameters &p, eonc::ILammpsLoader &loader)
    : LAMMPSPot(p, loader, false) {}

LAMMPSPot::LAMMPSPot(const eonc::Parameters &p, eonc::ILammpsLoader &loader,
                     bool isolate_worker)
    : eonc::Potential(p),
      loader_{loader},
      lammpsThr{p.potential_options().LAMMPSThreads},
      lammpsLogging_{p.potential_options().LAMMPSLogging}
#ifdef EONMPI
      ,
      mpiComm{eonc::getMpiClientComm(p)}
#endif
{
  // Fail fast if LAMMPS library not available
  loader_.require_loaded();
  if (lammpsLogging_) {
    static std::atomic<int> ids{0};
    lammpsLogIndex_ = ids.fetch_add(1);
    lammpsScreenPath_ =
        "client_lammps-" + std::to_string(lammpsLogIndex_) + ".log";
  }
#if !defined(EONMPI) && !defined(IS_WINDOWS)
  if (!isolate_worker) {
    return;
  }
  // Fork the worker NOW, at construction, before this process ever opens a
  // LAMMPS instance (and thus before liblammps initialises MPI).  Open MPI
  // does not support using MPI in a process that called MPI_Init before fork,
  // so the worker must be spawned from a still-MPI-clean parent.  Every
  // LAMMPSPot -- endpoints and per-image alike -- runs its LAMMPS in its own
  // child process, so the parent never initialises MPI at all.
  ensureWorker();
#else
  static_cast<void>(isolate_worker);
#endif
}

LAMMPSPot::~LAMMPSPot() { cleanMemory(); }

void LAMMPSPot::setFixedMask(long nAtoms, const double *isFixed) {
  std::unique_lock<std::mutex> lock(maskMutex_, std::defer_lock);
  if (!workerChild_) {
    lock.lock();
  }
  if (nAtoms <= 0 || isFixed == nullptr) {
    fixedMask_.clear();
    maskN_ = 0;
    return;
  }
  fixedMask_.assign(isFixed, isFixed + 3 * nAtoms);
  maskN_ = nAtoms;
}

void LAMMPSPot::applySetforce(long N) {
  std::vector<double> mask;
  {
    // The worker child inherits this mutex across fork. Only the parent locks.
    std::unique_lock<std::mutex> lock(maskMutex_, std::defer_lock);
    if (!workerChild_) {
      lock.lock();
    }
    if (LAMMPSObj == nullptr || maskN_ != N || fixedMask_.empty()) {
      return;
    }
    mask = fixedMask_;
  }
  static constexpr const char *kUnfix[] = {"unfix eon_fx", "unfix eon_fy",
                                           "unfix eon_fz", "unfix eon_freeze"};
  static constexpr const char *kUngroup[] = {
      "group eon_fx delete", "group eon_fy delete", "group eon_fz delete",
      "group eon_frozen delete"};
  for (const char *cmd : kUnfix) {
    try {
      lammpsCommand(cmd);
    } catch (...) {
    }
  }
  for (const char *cmd : kUngroup) {
    try {
      lammpsCommand(cmd);
    } catch (...) {
    }
  }
  // Matter stores per-axis isFixed. A z-only freeze must not leave LAMMPS
  // free to move that atom in z.
  std::string ids[3];
  for (long i = 0; i < N; ++i) {
    for (int ax = 0; ax < 3; ++ax) {
      if (mask[static_cast<size_t>(3 * i + ax)] >= 0.5) {
        ids[ax] += std::format("{} ", i + 1);
      }
    }
  }
  static constexpr const char *kGroup[] = {"eon_fx", "eon_fy", "eon_fz"};
  static constexpr const char *kFix[] = {
      "fix eon_fx eon_fx setforce 0.0 NULL NULL",
      "fix eon_fy eon_fy setforce NULL 0.0 NULL",
      "fix eon_fz eon_fz setforce NULL NULL 0.0"};
  for (int ax = 0; ax < 3; ++ax) {
    if (ids[ax].empty()) {
      continue;
    }
    lammpsCommand(
        ("group " + std::string(kGroup[ax]) + " id " + ids[ax]).c_str());
    lammpsCommand(kFix[ax]);
  }
}

void LAMMPSPot::closeLammpsInstance() {
  if (LAMMPSObj != nullptr) {
    drainLammpsScreen();
    loader_.close(LAMMPSObj);
    LAMMPSObj = nullptr;
  }
#ifdef EONMPI
  if (instComm_ != MPI_COMM_NULL) {
    int finalized = 0;
    MPI_Finalized(&finalized);
    if (!finalized) {
      MPI_Comm_free(&instComm_);
    }
    instComm_ = MPI_COMM_NULL;
  }
#endif
}

void LAMMPSPot::cleanMemory() {
#if !defined(EONMPI) && !defined(IS_WINDOWS)
  stopWorker();
#endif
  closeLammpsInstance();
}

namespace {
// Rejected geometries carry a high energy and a nonzero force so force-based
// optimizers cannot accept a failed evaluation as a stationary structure.
void rejectGeometry(double *U, double *F, long N) {
  *U = 1.0e6;
  // Zero forces would be read as convergence: an optimiser judges a point
  // converged on force magnitude alone, so a rejected geometry with no force
  // is accepted as a minimum and the wall energy is recorded as that
  // minimum's energy. It then reaches the barrier as E_saddle - 1e6, which
  // eOn reports as a negative barrier and discards -- a real 0.062 eV copper
  // saddle was lost exactly this way. Return a force far above any
  // convergence threshold so the point can never be mistaken for a
  // stationary one, alternating its sign so the frame gains no net force.
  for (long i = 0; i < 3 * N; ++i) {
    F[i] = 0.0;
  }
  for (long i = 0; i < N; ++i) {
    F[3 * i] = (i % 2 == 0) ? 1.0 : -1.0;
  }
}

bool rejectIfNonFinite(double *U, double *F, long N) {
  bool nonfinite = !std::isfinite(*U);
  for (long i = 0; i < 3 * N && !nonfinite; ++i) {
    nonfinite = !std::isfinite(F[i]);
  }
  if (nonfinite) {
    EONC_LOG_WARNING("[LAMMPSPot] non-finite force or energy; rejecting "
                     "geometry");
    rejectGeometry(U, F, N);
  }
  return nonfinite;
}
} // namespace

#if !defined(EONMPI) && !defined(IS_WINDOWS)
// Process-per-image worker plumbing (POSIX only).
namespace {
// Blocking read/write of exactly n bytes over a pipe.  Returns false on EOF or
// error, so a dead peer is detected rather than silently producing garbage.
bool readExact(int fd, void *buf, size_t n) {
  auto *p = static_cast<char *>(buf);
  while (n > 0) {
    ssize_t r = read(fd, p, n);
    if (r <= 0) {
      if (r < 0 && errno == EINTR)
        continue;
      return false;
    }
    p += r;
    n -= static_cast<size_t>(r);
  }
  return true;
}
bool writeExact(int fd, const void *buf, size_t n) {
  const auto *p = static_cast<const char *>(buf);
  while (n > 0) {
    ssize_t w = write(fd, p, n);
    if (w < 0) {
      if (errno == EINTR)
        continue;
      return false;
    }
    p += w;
    n -= static_cast<size_t>(w);
  }
  return true;
}
} // namespace

void LAMMPSPot::ensureWorker() {
  if (workerSpawned)
    return;

  int reqPipe[2]; // parent -> child
  int resPipe[2]; // child -> parent
  if (pipe(reqPipe) != 0) {
    throw std::runtime_error("LAMMPSPot: failed to create worker pipes");
  }
  if (pipe(resPipe) != 0) {
    close(reqPipe[0]);
    close(reqPipe[1]);
    throw std::runtime_error("LAMMPSPot: failed to create worker pipes");
  }

  // Fork BEFORE opening any LAMMPS instance in this process, so MPI is first
  // initialised inside the child.  Each child is its own process with its own
  // MPI_COMM_WORLD; concurrent children never share a communicator.
  pid_t pid = fork();
  if (pid < 0) {
    close(reqPipe[0]);
    close(reqPipe[1]);
    close(resPipe[0]);
    close(resPipe[1]);
    throw std::runtime_error("LAMMPSPot: fork for worker failed");
  }

  if (pid == 0) {
    // Child: keep reqPipe read end and resPipe write end.
    close(reqPipe[1]);
    close(resPipe[0]);
    reqFd = reqPipe[0];
    resFd = resPipe[1];
    // Client main arms feenableexcept unconditionally. The worker inherits
    // that mask; LAMMPS EAM (PairEAM::compute) performs IEEE divisions that
    // can raise FE_DIVBYZERO on near-coincident pairs during saddle / product
    // minimisations. Under trapping that SIGFPEs, and the continue handler
    // without MXCSR masking re-storms forever in the child (GB of identical
    // "FPE (continuing)" lines). External pot code expects soft IEEE defaults;
    // demote trapping for the whole worker process before any LAMMPS call.
    eonc::disableFPE();
    runWorkerLoop(); // never returns
  }

  // Parent: keep reqPipe write end and resPipe read end.
  //
  // Writing to a worker that has already exited raises SIGPIPE, whose default
  // action kills the client outright -- before writeExact can return the
  // error the caller is written to handle. A search that had converged on a
  // saddle at 0.062 eV died this way with signal 13 as its endpoints were
  // about to be minimised. Ignoring it turns the same condition into an
  // EPIPE return, which reaches the geometry-rejection path and respawns.
  std::signal(SIGPIPE, SIG_IGN);
  close(reqPipe[0]);
  close(resPipe[1]);
  reqFd = reqPipe[1];
  resFd = resPipe[0];
  workerPid = pid;
  workerSpawned = true;
}

// A weak reference does not pull the counter writer out of libgcov, and the
// child then leaves its counters at zero. The strong call is compiled only
// into a coverage build, which links that writer.
#ifdef EON_GCOV_DUMP
extern "C" void __gcov_dump(void);
#endif

namespace {
void workerExit(int code) {
#ifdef EON_GCOV_DUMP
  __gcov_dump();
#endif
  _exit(code);
}
} // namespace

void LAMMPSPot::runWorkerLoop() {
  workerChild_ = true;
  // Running in the forked child.  Evaluate forces with an in-process LAMMPS
  // (this child's own MPI_COMM_WORLD) and stream results back to the parent.
  for (;;) {
    long N = 0;
    if (!readExact(reqFd, &N, sizeof(N))) {
      workerExit(0); // request pipe closed -> shut down cleanly
    }
    if (N < 0) {
      workerExit(0); // explicit shutdown sentinel from stopWorker()
    }
    std::vector<int> atomicNrs(static_cast<size_t>(N));
    std::vector<double> R(static_cast<size_t>(3 * N));
    double box[9];
    if (!readExact(reqFd, atomicNrs.data(),
                   sizeof(int) * static_cast<size_t>(N)) ||
        !readExact(reqFd, box, sizeof(box)) ||
        !readExact(reqFd, R.data(),
                   sizeof(double) * static_cast<size_t>(3 * N))) {
      workerExit(1);
    }
    std::vector<double> mask(static_cast<size_t>(3 * N), 0.0);
    if (!readExact(reqFd, mask.data(),
                   sizeof(double) * static_cast<size_t>(3 * N))) {
      workerExit(1);
    }
    setFixedMask(N, mask.data());

    std::vector<double> F(static_cast<size_t>(3 * N), 0.0);
    double U = 0.0;
    int status = 0;
    try {
      forceLocal(N, R.data(), atomicNrs.data(), F.data(), &U, box);
    } catch (const std::exception &e) {
      // The worker must not call the process logger.
      std::fprintf(stderr, "[LAMMPSPot] %s\n", e.what());
      status = 1;
      haveStress_ = false;
    } catch (...) {
      status = 1;
      haveStress_ = false;
    }
    double stressRaw[9] = {};
    if (haveStress_) {
      for (int i = 0; i < 9; ++i) {
        stressRaw[i] = stress_(i / 3, i % 3);
      }
    }

    if (!writeExact(resFd, &status, sizeof(status)) ||
        !writeExact(resFd, &U, sizeof(U)) ||
        !writeExact(resFd, F.data(),
                    sizeof(double) * static_cast<size_t>(3 * N)) ||
        !writeExact(resFd, stressRaw, sizeof(stressRaw))) {
      workerExit(1);
    }
  }
}

void LAMMPSPot::stopWorker() {
  if (!workerSpawned)
    return;
  if (reqFd >= 0) {
    // Send an explicit shutdown sentinel, then close.  A sentinel (rather than
    // relying on pipe EOF) guarantees the child exits even when sibling worker
    // processes hold an inherited copy of this write end.
    long sentinel = -1;
    writeExact(reqFd, &sentinel, sizeof(sentinel));
    close(reqFd);
    reqFd = -1;
  }
  if (resFd >= 0) {
    close(resFd);
    resFd = -1;
  }
  if (workerPid > 0) {
    // A wedged worker never acts on the sentinel or the closed pipe, and an
    // unconditional wait then blocks the client forever at no CPU cost -- the
    // hang this teardown exists to avoid. Give the child a brief chance to
    // exit on its own, then insist.
    int st = 0;
    bool reaped = false;
    for (int i = 0; i < 100; ++i) { // up to ~1 s
      pid_t r = waitpid(workerPid, &st, WNOHANG);
      if (eonc::lammpsWorkerReaped(r, workerPid, errno)) {
        reaped = true;
        break;
      }
      usleep(10000);
    }
    if (!reaped) {
      kill(workerPid, SIGKILL);
      for (;;) {
        pid_t r = waitpid(workerPid, &st, 0);
        if (r == workerPid || (r < 0 && errno != EINTR)) {
          break;
        }
      }
    }
    workerPid = -1;
  }
  workerSpawned = false;
}

bool LAMMPSPot::noteScreenGeometry(long N, const double *box) {
  bool changed = !screenHaveGeom_ || N != screenAtoms_;
  if (!changed) {
    for (int i = 0; i < 9; ++i) {
      if (screenBox_[i] != box[i]) {
        changed = true;
        break;
      }
    }
  }
  screenHaveGeom_ = true;
  screenAtoms_ = N;
  std::memcpy(screenBox_, box, sizeof(screenBox_));
  return changed;
}
#endif // !EONMPI && !IS_WINDOWS

void LAMMPSPot::force(long N, const double *R, const int *atomicNrs, double *F,
                      double *U, double *variance, const double *box) {
  variance = nullptr;

#if defined(EONMPI) || defined(IS_WINDOWS)
  std::lock_guard<std::mutex> stateLock(workerMutex);
  try {
    forceLocal(N, R, atomicNrs, F, U, box);
    rejectIfNonFinite(U, F, N);
  } catch (const std::exception &error) {
    EONC_LOG_WARNING("[LAMMPSPot] evaluation failed; rejecting geometry: {}",
                     error.what());
    cleanMemory();
    haveStress_ = false;
    stress_.setZero();
    rejectGeometry(U, F, N);
  }
#else
  // Drive the dedicated worker process so this image's LAMMPS runs in its own
  // process (own MPI_COMM_WORLD).  Per-image NEB threads thus evaluate forces
  // as truly concurrent processes with no shared-communicator contention.
  std::lock_guard<std::mutex> workerLock(workerMutex);
  if (workerRespawnsLeft <= 0) {
    rejectGeometry(U, F, N);
    return;
  }
  const bool newWorker = !workerSpawned;
  ensureWorker();
  const bool screenRestart = newWorker || noteScreenGeometry(N, box);

  std::vector<double> mask(static_cast<size_t>(3 * N), 0.0);
  {
    std::lock_guard<std::mutex> lock(maskMutex_);
    if (maskN_ == N && fixedMask_.size() == static_cast<size_t>(3 * N)) {
      mask = fixedMask_;
    }
  }
  if (!writeExact(reqFd, &N, sizeof(N)) ||
      !writeExact(reqFd, atomicNrs, sizeof(int) * static_cast<size_t>(N)) ||
      !writeExact(reqFd, box, sizeof(double) * 9) ||
      !writeExact(reqFd, R, sizeof(double) * static_cast<size_t>(3 * N)) ||
      !writeExact(reqFd, mask.data(),
                  sizeof(double) * static_cast<size_t>(3 * N))) {
    // A worker stopped by an earlier rejected geometry leaves the request
    // pipe closed, so the first send after it fails. Respawning happens on
    // the next evaluation; reject this one rather than end the client.
    --workerRespawnsLeft;
    EONC_LOG_WARNING("[LAMMPSPot] send to worker failed; {} respawns left",
                     workerRespawnsLeft);
    stopWorker();
    rejectGeometry(U, F, N);
    return;
  }

  // A worker stuck on a pathological geometry (LAMMPS spinning, or
  // a NaN it never returns) would make the blocking read below hang until the
  // akmc pass times out. Bound the wait: if the worker is silent past a
  // generous per-eval deadline, kill and reap it (a stuck worker never reaches
  // EOF, so a plain waitpid would block too) and fail this evaluation so the
  // search discards the geometry; ensureWorker respawns on the next call.
  {
    struct pollfd pfd;
    pfd.fd = resFd;
    pfd.events = POLLIN;
    pfd.revents = 0;
    int pr = poll(&pfd, 1, 90000); // 90 s: orders beyond a normal force eval
    if (pr <= 0) {
      if (workerPid > 0) {
        kill(workerPid, SIGKILL);
      }
      --workerRespawnsLeft;
      EONC_LOG_WARNING(
          "[LAMMPSPot] worker force eval timed out; {} respawns left",
          workerRespawnsLeft);
      stopWorker();
      rejectGeometry(U, F, N);
      return;
    }
  }
  int status = 0;
  double stressRaw[9] = {};
  if (!readExact(resFd, &status, sizeof(status)) ||
      !readExact(resFd, U, sizeof(double)) ||
      !readExact(resFd, F, sizeof(double) * static_cast<size_t>(3 * N)) ||
      !readExact(resFd, stressRaw, sizeof(stressRaw))) {
    --workerRespawnsLeft;
    EONC_LOG_WARNING(
        "[LAMMPSPot] worker died during force eval; {} respawns left",
        workerRespawnsLeft);
    stopWorker();
    rejectGeometry(U, F, N);
    return;
  }
  if (screenRestart) {
    lammpsScreenRestart_ = true;
  }
  stress_.setZero();
  for (int row = 0; row < 3; ++row) {
    for (int col = 0; col < 3; ++col) {
      stress_(row, col) = stressRaw[row * 3 + col];
    }
  }
  haveStress_ = status == 0 && stress_.allFinite();
  if (status != 0) {
    drainLammpsScreen();
    --workerRespawnsLeft;
    EONC_LOG_WARNING(
        "[LAMMPSPot] worker reported an evaluation error; {} respawns left",
        workerRespawnsLeft);
    stopWorker();
    rejectGeometry(U, F, N);
    return;
  }
  drainLammpsScreen();
  // A saddle search that never terminates silently truncates the event
  // table: the KMC residence time is 1/sum_j k_j over the discovered
  // mechanisms, so a dropped search removes a term and biases the clock
  // (Pedersen and Jónsson, Math. Comput. Simul. 80, 1487 (2010),
  // doi:10.1016/j.matcom.2009.02.010, Fig. 1; Alexander and Schuh,
  // Modelling Simul. Mater. Sci. Eng. 24, 065014 (2016),
  // doi:10.1088/0965-0393/24/6/065014, on catalog completeness).
  // An over-aggressive saddle-search kick can drive atoms on top of
  // each other; the EAM force overflows to NaN/Inf and LAMMPS returns it
  // rather than crashing. The min-mode search then spins on non-finite
  // gradients until the akmc pass times out (0 processes). Reject the
  // evaluation so the search discards that displacement and continues.
  // Reject the geometry, not the process. Nothing between this call and
  // main catches a throw here, so the client terminates: a search that was
  // making progress is lost, and every other search sharing the pass goes
  // with it. A large finite energy with zeroed forces reads to the
  // optimiser as an impassable wall, so it backs out of the step and the
  // search abandons this configuration and carries on.
  rejectIfNonFinite(U, F, N);
#endif
}

void LAMMPSPot::forceLocal(long N, const double *R, const int *atomicNrs,
                           double *F, double *U, const double *box) {
  // Same contract as ASE / Metatomic: external pot libraries are not written
  // for FE traps. Cover in-process (EONMPI / Windows) and any path that still
  // has trapping armed when forceLocal runs. Always restore so FE traps do not
  // stay demoted for the rest of the process after the first force call.
  eonc::FPEHandler fpeh;
  fpeh.eat_fpe();
  try {
    auto &lmp = loader_;

    bool newLammps = false;
    for (int i = 0; i < 9; i++) {
      if (oldBox[i] != box[i])
        newLammps = true;
    }
    if (numberOfAtoms != N)
      newLammps = true;
    if (newLammps) {
      makeNewLAMMPS(N, R, atomicNrs, box);
    }
    if (!LAMMPSObj) {
      throw std::runtime_error("Should have a LAMMPS instance by now");
    }

    lmp.scatter_atoms(LAMMPSObj, "x", 1, 3, const_cast<double *>(R));
    lmp.check_error(LAMMPSObj, "scatter_atoms");
    applySetforce(N);
    // New instance / box change: rebuild neighbors. create_atoms sits at
    // the origin; pre no would evaluate on that neighbor list.
    if (newLammps) {
      lammpsCommand("run 1 pre yes post no");
    } else {
      lammpsCommand("run 1 pre no post no");
    }

    auto *pe =
        static_cast<double *>(lmp.extract_variable(LAMMPSObj, "pe", nullptr));
    auto *fx =
        static_cast<double *>(lmp.extract_variable(LAMMPSObj, "fx", "all"));
    auto *fy =
        static_cast<double *>(lmp.extract_variable(LAMMPSObj, "fy", "all"));
    auto *fz =
        static_cast<double *>(lmp.extract_variable(LAMMPSObj, "fz", "all"));
    if (!pe || !fx || !fy || !fz) {
      if (pe)
        free(pe);
      if (fx)
        free(fx);
      if (fy)
        free(fy);
      if (fz)
        free(fz);
      throw std::runtime_error(
          "LAMMPS: extract_variable returned null (pe/fx/fy/fz)");
    }
    *U = *pe;
    free(pe);

    for (long i = 0; i < N; i++) {
      F[3 * i + 0] = fx[i];
      F[3 * i + 1] = fy[i];
      F[3 * i + 2] = fz[i];
    }

    // Convert kCal/mol -> eV if LAMMPS is using real units
    if (realunits) {
      constexpr double kcalPerEv = 23.0609;
      *U /= kcalPerEv;
      for (long i = 0; i < 3 * N; i++) {
        F[i] /= kcalPerEv;
      }
    }

    free(fx);
    free(fy);
    free(fz);

    // LAMMPS pressure is positive when the cell pushes outward. sigma =
    // (1/V) dE/dε has the opposite sign. metal reports bars, real reports
    // atmospheres. 1 eV/Angstrom^3 = 1.6021766208e6 bar.
    auto *sxx = static_cast<double *>(
        lmp.extract_variable(LAMMPSObj, "eon_sxx", nullptr));
    auto *syy = static_cast<double *>(
        lmp.extract_variable(LAMMPSObj, "eon_syy", nullptr));
    auto *szz = static_cast<double *>(
        lmp.extract_variable(LAMMPSObj, "eon_szz", nullptr));
    auto *sxy = static_cast<double *>(
        lmp.extract_variable(LAMMPSObj, "eon_sxy", nullptr));
    auto *sxz = static_cast<double *>(
        lmp.extract_variable(LAMMPSObj, "eon_sxz", nullptr));
    auto *syz = static_cast<double *>(
        lmp.extract_variable(LAMMPSObj, "eon_syz", nullptr));
    const bool got = sxx && syy && szz && sxy && sxz && syz;
    auto release = [&]() {
      if (sxx)
        free(sxx);
      if (syy)
        free(syy);
      if (szz)
        free(szz);
      if (sxy)
        free(sxy);
      if (sxz)
        free(sxz);
      if (syz)
        free(syz);
    };
    if (!got) {
      release();
      haveStress_ = false;
      stress_.setZero();
    } else {
      constexpr double barPerEvA3 = 1.6021766208e6;
      constexpr double barPerAtm = 1.01325;
      const double toEv =
          realunits ? -(barPerAtm / barPerEvA3) : -(1.0 / barPerEvA3);
      stress_.setZero();
      stress_(0, 0) = (*sxx) * toEv;
      stress_(1, 1) = (*syy) * toEv;
      stress_(2, 2) = (*szz) * toEv;
      stress_(0, 1) = stress_(1, 0) = (*sxy) * toEv;
      stress_(0, 2) = stress_(2, 0) = (*sxz) * toEv;
      stress_(1, 2) = stress_(2, 1) = (*syz) * toEv;
      haveStress_ = stress_.allFinite();
      release();
    }
  } catch (...) {
    // The next call rebuilds: an instance that failed part way keeps its box
    // and atom count and would be taken as ready.
    closeLammpsInstance();
    numberOfAtoms = 0;
    fpeh.restore_fpe();
    throw;
  }
  fpeh.restore_fpe();
}

void LAMMPSPot::drainLammpsScreen() {
  // makeNewLAMMPS runs in the worker. The child writes the screen file and
  // must not call the process logger; the parent copies it after the reply.
  if (workerChild_ || !lammpsLogging_ || lammpsScreenPath_.empty()) {
    return;
  }
  std::error_code ec;
  const auto sz = std::filesystem::file_size(lammpsScreenPath_, ec);
  if (ec) {
    return;
  }
  const auto fileSize = static_cast<std::int64_t>(sz);
  lammpsScreenPos_ = eonc::lammpsScreenCursor(lammpsScreenPos_, fileSize,
                                              lammpsScreenRestart_);
  lammpsScreenRestart_ = false;
  std::ifstream in(lammpsScreenPath_, std::ios::in | std::ios::binary);
  if (!in) {
    return;
  }
  in.seekg(static_cast<std::streamoff>(lammpsScreenPos_));
  std::string line;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r') {
      line.pop_back();
    }
    if (!line.empty()) {
      EONC_LOG_INFO("{}", line);
    }
  }
  in.clear();
  in.seekg(0, std::ios::end);
  const auto end = in.tellg();
  if (end >= 0) {
    lammpsScreenPos_ = static_cast<std::int64_t>(end);
  }
}

void LAMMPSPot::lammpsCommand(const char *cmd) {
  loader_.command(LAMMPSObj, cmd);
  loader_.check_error(LAMMPSObj, cmd);
  // The forked worker must not call the process logger. The parent copies
  // the screen file after the child returns the force.
  if (!workerChild_) {
    drainLammpsScreen();
  }
}

void LAMMPSPot::makeNewLAMMPS(long N, const double *R, const int *atomicNrs,
                              const double *box) {
  auto &lmp = loader_;

  numberOfAtoms = N;
  std::memcpy(oldBox, box, 9 * sizeof(double));

  closeLammpsInstance();

  // Map atomic numbers to LAMMPS type indices (1-based)
  std::map<int, int> type_map;
  int ntypes = 0;
  for (long i = 0; i < N; i++) {
    if (type_map.count(atomicNrs[i]) == 0) {
      type_map.insert({atomicNrs[i], ++ntypes});
    }
  }

#ifdef EONMPI
  const bool useMpi = lmp.open_mpi != nullptr;
  if (!useMpi) {
    int initialized = 0;
    MPI_Initialized(&initialized);
    int ranks = 1;
    if (initialized) {
      MPI_Comm_size(mpiComm, &ranks);
    }
    if (ranks > 1) {
      throw std::runtime_error("LAMMPS calculator uses multiple MPI ranks but "
                               "lammps_open is missing.\n"
                               "Install an MPI-enabled LAMMPS build.");
    }
  }
#else
  constexpr bool useMpi = false;
#endif
  const std::vector<std::string> argStore =
      eonc::lammpsOpenArgs(lammpsLogging_, useMpi, lammpsScreenPath_);
  std::vector<char *> argPtrs;
  argPtrs.reserve(argStore.size());
  for (const std::string &arg : argStore) {
    argPtrs.push_back(const_cast<char *>(arg.c_str()));
  }
  int lmpargc = static_cast<int>(argPtrs.size());
#ifdef EONMPI
  if (useMpi) {
    MPI_Comm_dup(mpiComm, &instComm_); // private comm per per-image instance
    LAMMPSObj = lmp.open_mpi(lmpargc, argPtrs.data(), instComm_, nullptr);
    if (!LAMMPSObj) {
      closeLammpsInstance();
    }
  } else
#endif
  {
    LAMMPSObj = lmp.open_no_mpi(lmpargc, argPtrs.data(), nullptr);
  }
  // -screen opens with truncation. The next copy starts at the new file.
  lammpsScreenRestart_ = true;

  // One thread is LAMMPS's default. The command needs the OPENMP package, and a
  // build without it answers with an error.
  if (lammpsThr > 1) {
    std::string cmd = std::format("package omp {} force/neigh", lammpsThr);
    lammpsCommand(cmd.c_str());
  }

  // Detect units from in.lammps: look for "#!units real" marker
  realunits = false;
  if (std::filesystem::exists("in.lammps")) {
    std::ifstream infile("in.lammps");
    std::string line;
    while (std::getline(infile, line)) {
      if (line == "#!units real") {
        realunits = true;
        break;
      }
    }
  } else {
    closeLammpsInstance();
    throw std::runtime_error(
        "LAMMPS: in.lammps not found in working directory");
  }

  if (realunits) {
    lammpsCommand("units real");
  } else {
    lammpsCommand("units metal");
  }

  lammpsCommand("atom_style charge");
  lammpsCommand("atom_modify map array sort 0 0");
  lammpsCommand("neigh_modify delay 1");

  // LAMMPS restricted triclinic: (ax, by, cz, bx, cx, cy).
  // Row-major Matter cell also has ay, az, bz at box[1], box[2], box[5].
  constexpr double kTiltCut = 1.0e-8;
  if (std::abs(box[1]) > kTiltCut || std::abs(box[2]) > kTiltCut ||
      std::abs(box[5]) > kTiltCut) {
    throw std::runtime_error(
        "LAMMPS: cell is not restricted triclinic (ay/az/bz must be ~0)");
  }
  std::string region_cmd =
      std::format("region cell prism 0 {} 0 {} 0 {} {} {} {} units box", box[0],
                  box[4], box[8], box[3], box[6], box[7]);
  lammpsCommand(region_cmd.c_str());

  std::string create_box_cmd = std::format("create_box {} cell", ntypes);
  lammpsCommand(create_box_cmd.c_str());

  // Initialize atoms
  for (long i = 0; i < N; i++) {
    std::string atom_cmd =
        std::format("create_atoms {} single {} {} {} units box",
                    type_map[atomicNrs[i]], 0.0, 0.0, 0.0);
    lammpsCommand(atom_cmd.c_str());
  }

  lammpsCommand("mass * 1.0");

  // Load user LAMMPS input script
  lmp.file(LAMMPSObj, "in.lammps");
  lmp.check_error(LAMMPSObj, "in.lammps");

  // Define variables for force/energy extraction
  lammpsCommand("variable fx atom fx");
  lammpsCommand("variable fy atom fy");
  lammpsCommand("variable fz atom fz");
  lammpsCommand("variable pe equal pe");
  // Kinetic part omitted. The six components are pxx pyy pzz pxy pxz pyz.
  lammpsCommand("compute eon_press all pressure NULL virial");
  lammpsCommand("variable eon_sxx equal c_eon_press[1]");
  lammpsCommand("variable eon_syy equal c_eon_press[2]");
  lammpsCommand("variable eon_szz equal c_eon_press[3]");
  lammpsCommand("variable eon_sxy equal c_eon_press[4]");
  lammpsCommand("variable eon_sxz equal c_eon_press[5]");
  lammpsCommand("variable eon_syz equal c_eon_press[6]");
}
