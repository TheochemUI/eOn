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
#pragma once
#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <readcon-core.hpp>
#include <string>
#include <utility>
#include <vector>

namespace eonc {
class Matter;

namespace io {

/// Structured I/O result for the client surface (nanobind-friendly).
/// Prefer comparing to IoStatus::Ok rather than treating as bool.
enum class IoStatus : std::uint8_t {
  Ok = 0,
  ReadError = 1,
  WriteError = 2,
  AppendError = 3,
  OpenError = 4,
  InvalidArgument = 5,
};

[[nodiscard]] constexpr bool io_ok(IoStatus s) noexcept {
  return s == IoStatus::Ok;
}

/// Human-readable label for logging / bindings.
[[nodiscard]] constexpr const char *io_status_name(IoStatus s) noexcept {
  switch (s) {
  case IoStatus::Ok:
    return "ok";
  case IoStatus::ReadError:
    return "read_error";
  case IoStatus::WriteError:
    return "write_error";
  case IoStatus::AppendError:
    return "append_error";
  case IoStatus::OpenError:
    return "open_error";
  case IoStatus::InvalidArgument:
    return "invalid_argument";
  }
  return "unknown";
}

struct ConMetadataValue {
  std::string key;
  double value;
};

struct ConMetadataText {
  std::string key;
  std::string value;
};

struct ConFrameMetadata {
  std::optional<uint64_t> frame_index;
  std::optional<double> energy;
  std::optional<double> time;
  std::optional<double> timestep;
  std::optional<uint64_t> neb_bead;
  std::optional<uint64_t> neb_band;
  std::optional<std::string> potential_type;
  std::vector<ConMetadataValue> scalars;
  std::vector<ConMetadataText> strings;
  std::optional<std::string> raw_json;
  /// Per-atom displacement, row-major N x 3 in Angstrom (a normal mode, a
  /// dimer direction). Written as the readcon displacements section when
  /// not empty.
  std::vector<double> displacements;
  /// Per-atom root-mean-square spread of the position distribution about
  /// the written coordinates, row-major N x 3 in Angstrom (a ring-polymer
  /// centroid's beads, a path-integral trajectory). Written as the readcon
  /// spreads section when not empty.
  std::vector<double> spreads;
  /// When set, this write includes or omits force sections regardless of
  /// Parameters.main_options().writeConForces or the process-wide flag.
  std::optional<bool> write_con_forces;
};

/// Extract known frame-level fields from a parsed readcon frame.
ConFrameMetadata metadata_from_frame(const readcon::ConFrame &frame);

/// Warn when a spec >= 2 .con frame fixes only a single axis (column-4 values
/// 1, 2, or 4) on more than a few atoms, which commonly happens when a legacy
/// writer emits 1 intending a fully fixed atom (7 in spec >= 2).
[[nodiscard]] std::optional<std::string>
single_axis_fixed_warning(const readcon::ConFrame &frame);

/**
 * Whether written .con frames carry "Forces of Component" sections.
 *
 * Force sections enable force+energy co-loading on re-read (warm NEB
 * restarts without re-evaluating the potential) but are not part of the
 * classic con layout: external readers such as ASE's eon parser reject
 * frames that carry them. Off unless [Main] write_con_forces enables it.
 * A ConFrameMetadata.write_con_forces value, then the Matter Parameters
 * field, override this process-wide flag for a single write.
 * Reading force-bearing frames is always supported regardless of this flag.
 */
void set_write_con_forces(bool enabled) noexcept;
[[nodiscard]] bool write_con_forces() noexcept;

// Reading
[[nodiscard]] IoStatus con2matter(Matter &m, std::string filename);
[[nodiscard]] IoStatus con2matter(Matter &m, const readcon::ConFrame &frame,
                                  ConFrameMetadata *out_metadata = nullptr);
[[nodiscard]] IoStatus convel2matter(Matter &m, std::string filename);

// Writing

/**
 * Append a frame to a .con, or truncate and write one frame.
 *
 * With `append`, an uncompressed target is extended in place through
 * readcon::ConFrameWriter OpenMode::Append, so N appends cost N frame writes
 * rather than N(N+1)/2. Earlier frames are never re-serialized, and the
 * writer is flushed before the call returns, so every intermediate state on
 * disk is a complete multi-frame .con.
 *
 * A target that eOn did not write, or that changed size or mtime since eOn
 * last wrote it, is parsed once before anything is added; an unparseable
 * target yields IoStatus::AppendError with its bytes untouched. Gzip and zstd
 * targets keep the read-all-and-rewrite path because a compressed member
 * cannot be extended in place.
 */
[[nodiscard]] IoStatus matter2con(Matter &m, std::string filename,
                                  bool append = false,
                                  const ConFrameMetadata *metadata = nullptr);

/**
 * Drop the per-path bookkeeping that lets append-mode writes skip re-parsing
 * frames this process wrote.
 *
 * Appends already re-parse a target whose size or mtime moved, so this only
 * matters when a file is replaced with different content of the same size
 * inside one filesystem timestamp tick.
 */
void resetConAppendState();
/**
 * Drop the append-mode bookkeeping entry for a single path, e.g. after
 * deleting a temporary .con file written by writeConFrames().
 */
void forgetConAppendState(std::string filename);
/// Number of paths currently tracked in the process-wide append stamp map.
[[nodiscard]] size_t conAppendStampCount() noexcept;
[[nodiscard]] IoStatus matter2convel(Matter &m, std::string filename);

/**
 * Write one extended-XYZ frame: Lattice= cell and 17-digit coordinates.
 *
 * `append` concatenates another frame. A tail that does not end in a
 * newline gets one before the next atom count, so the frames stay
 * separate. A target whose last frame has a different atom count yields
 * InvalidArgument and is left unchanged.
 * Chemfiles in readcon is ingress (XYZ/PDB/GRO into ConFrame), not
 * XYZ egress, so this writer emits the Lattice= comment ASE and
 * chemfiles already read.
 */
[[nodiscard]] IoStatus matter2xyz(Matter &m, std::string filename,
                                  bool append = false);

/// Debug table (positions, optional cached forces). Not a structure format.
[[nodiscard]] IoStatus writeTibble(Matter &m, std::string filename);

/**
 * Build a single stamped ConFrame from Matter (same builder as matter2con).
 * Does not write to disk.
 */
[[nodiscard]] readcon::ConFrame
matterToConFrame(Matter &m, const ConFrameMetadata *metadata = nullptr);

/**
 * Build NEB band ConFrames without writing (clone builder path of
 * writeNebPath). Empty vector on invalid input.
 *
 * @param path images, endpoints included
 * @param metadata_per_image one record per image; length must equal path
 */
[[nodiscard]] std::vector<readcon::ConFrame>
buildNebPathFrames(const std::vector<std::shared_ptr<Matter>> &path,
                   const std::vector<ConFrameMetadata> &metadata_per_image);

/**
 * Write already-built ConFrames to a multi-frame .con (temp or durable).
 */
[[nodiscard]] IoStatus
writeConFrames(std::string filename,
               const std::vector<readcon::ConFrame> &frames);

/**
 * Write a full NEB path as one multi-frame .con using ConFrameBuilder::clone().
 *
 * Seeds identity (symbols/fixed/mass/id/cell headers) from path[0] only, then
 * for each image clones that template and bulk-updates positions/forces +
 * metadata. Images must share atom count and topology with path[0] (standard
 * NEB band invariant); heterogeneous multi-frame movies should not use this.
 * Avoids re-reading the output file per image (legacy append path).
 *
 * @param filename output path
 * @param path length must be numImages+2 (endpoints included)
 * @param metadata_per_image length must equal path.size()
 */
[[nodiscard]] IoStatus
writeNebPath(std::string filename,
             const std::vector<std::shared_ptr<Matter>> &path,
             const std::vector<ConFrameMetadata> &metadata_per_image);

// Cell lengths and CON header-line-4 angles (alpha, beta, gamma) in degrees.
std::pair<std::array<double, 3>, std::array<double, 3>>
cell_to_lengths_angles(const Matter &m);

} // namespace io
} // namespace eonc
