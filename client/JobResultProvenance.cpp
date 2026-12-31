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
#include "eon/JobResult.h"

#include "eon/Parameters.h"
#include "eon/potentials/Rgpot/Backend.h"
#ifdef WITH_RGPOT
#include "eon/potentials/Rgpot/RgpotPot.h"
#endif
#include "version.h"

#include <algorithm>
#include <cctype>
#include <string>

#ifdef WITH_RGMIN
#include "eon/Optimizer.h"
#include <rgmin.h>
#endif
#ifdef WITH_EINDIR
#include <eindir-core.h>
#endif

namespace eonc {
namespace {

std::string lower_name(std::string name) {
  std::ranges::transform(name, name.begin(), [](unsigned char c) {
    return static_cast<char>(std::tolower(c));
  });
  return name;
}

} // namespace

JobResultProvenance provenanceForJob(const Parameters &params,
                                     const Potential *potential) {
  JobResultProvenance provenance;
  provenance.backend = lower_name(
      std::string(magic_enum::enum_name(params.optimizer_options().method)));
  provenance.engine_version = VERSION;
  provenance.engine_build_identity = GIT_HASH;
  provenance.rgpot_name = lower_name(
      std::string(magic_enum::enum_name(params.potential_options().potential)));
  if (params.potential_options().potential == PotType::RGPOT)
    provenance.rgpot_backend =
        configuredRgpotBackend(params.rgpot_options().backend);
  provenance.rgpot_version = LINKED_RGPOT_VERSION;
#ifdef WITH_RGPOT
  if (const auto *engine = dynamic_cast<const RgpotPot *>(potential))
    provenance.rgpot_engine_version = engine->pluginVersion();
#endif
#ifdef WITH_RGMIN
  if (params.optimizer_options().method == OptType::XTSCI ||
      helpers::create::rgminBackendMethod(params.optimizer_options().method,
                                          params)) {
    provenance.xtsci = true;
    const auto stamp = rgmin_abi_stamp();
    provenance.xts_abi_major = stamp.abi_major;
    provenance.xts_abi_minor = stamp.abi_minor;
    provenance.xts_abi_layout = stamp.layout_revision;
#ifdef WITH_EINDIR
    // Such an optimizer reads the objective through an eindir handle.
    const auto eindir = eindir_core_abi_stamp();
    provenance.has_eindir = true;
    provenance.eindir_abi_major = eindir.abi_major;
    provenance.eindir_abi_minor = eindir.abi_minor;
    provenance.eindir_objective_layout = eindir.objective_layout;
    provenance.eindir_objective_size = eindir.objective_size;
    provenance.eindir_objective_align = eindir.objective_align;
    provenance.eindir_dlpack_major = eindir.dlpack_major;
    provenance.eindir_dlpack_minor = eindir.dlpack_minor;
    provenance.eindir_features = eindir.features;
#endif
  }
#endif
  return provenance;
}

} // namespace eonc
