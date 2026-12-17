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
#include "eon/potentials/PluginLoader.h"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <filesystem>
#include <sstream>
#include <vector>

namespace {

// Config paths are colon-separated on every platform. A Windows drive
// prefix (C:\ or C:/) is not a separator. Windows also accepts ';', the
// environment-list separator, so an older config still loads.
std::vector<std::string> split_config_paths(const std::string &text) {
  std::vector<std::string> out;
  std::string cur;
  for (size_t i = 0; i < text.size(); ++i) {
    const char c = text[i];
#ifdef _WIN32
    if (c == ';') {
      if (!cur.empty()) {
        out.push_back(std::move(cur));
        cur.clear();
      }
      continue;
    }
    if (c == ':' && cur.size() == 1 &&
        std::isalpha(static_cast<unsigned char>(cur[0])) &&
        i + 1 < text.size() && (text[i + 1] == '\\' || text[i + 1] == '/')) {
      cur.push_back(c);
      continue;
    }
#endif
    if (c == ':') {
      if (!cur.empty()) {
        out.push_back(std::move(cur));
        cur.clear();
      }
      continue;
    }
    cur.push_back(c);
  }
  if (!cur.empty()) {
    out.push_back(std::move(cur));
  }
  return out;
}

} // namespace

namespace eonc {

PluginLoader &PluginLoader::instance() {
  static PluginLoader loader;
  return loader;
}

PluginLoader::PluginLoader(Key)
    : PluginLoader() {}

PluginLoader::PluginLoader() {
  // Seed from EON_POTENTIALS_PATH env var (colon-separated on POSIX).
  // Config-file paths are prepended later via add_config_paths().
  const char *env = std::getenv("EON_POTENTIALS_PATH");
  if (env && *env) {
#ifdef _WIN32
    append_paths(env, ';');
#else
    append_paths(env, ':');
#endif
  }
}

PluginLoader::~PluginLoader() {
  for (auto &[name, handle] : m_handles) {
    dynlib::close(handle);
  }
}

void PluginLoader::append_paths(const std::string &path_str, char sep) {
  std::string::size_type start = 0;
  while (start < path_str.size()) {
    auto pos = path_str.find(sep, start);
    if (pos == std::string::npos)
      pos = path_str.size();
    if (pos > start) {
      std::string p = path_str.substr(start, pos - start);
      bool dup = false;
      for (const auto &existing : m_search_paths) {
        if (existing == p) {
          dup = true;
          break;
        }
      }
      if (!dup)
        m_search_paths.push_back(std::move(p));
    }
    start = pos + 1;
  }
}

void PluginLoader::add_config_paths(const std::string &colon_paths) {
  if (colon_paths.empty())
    return;
  std::lock_guard<std::mutex> lock(m_mutex);
  // Config paths have higher priority than env-var paths: promote existing
  // entries and insert new entries at the front in config order.
  std::vector<std::string> new_paths;
  for (std::string p : split_config_paths(colon_paths)) {
    if (std::find(new_paths.begin(), new_paths.end(), p) != new_paths.end()) {
      continue;
    }
    m_search_paths.erase(
        std::remove(m_search_paths.begin(), m_search_paths.end(), p),
        m_search_paths.end());
    new_paths.push_back(std::move(p));
  }
  m_search_paths.insert(m_search_paths.begin(), new_paths.begin(),
                        new_paths.end());
}

std::vector<std::string> PluginLoader::lib_names(const char *lib_base) const {
  std::vector<std::string> names;
#ifdef _WIN32
  names.push_back(std::string(lib_base) + ".dll");
  names.push_back(std::string("lib") + lib_base + ".dll");
#elif defined(__APPLE__)
  names.push_back(std::string("lib") + lib_base + ".dylib");
#else
  names.push_back(std::string("lib") + lib_base + ".so");
#endif
  return names;
}

dynlib::Handle PluginLoader::open_lib(const char *lib_base) {
  std::lock_guard<std::mutex> lock(m_mutex);

  auto it = m_handles.find(lib_base);
  if (it != m_handles.end()) {
    return it->second;
  }

  auto names = lib_names(lib_base);
  dynlib::Handle h{};
  std::string last_err;
  bool any_file = false;

  // Probe the filesystem first. dlopen of a present plugin runs that
  // library's static initializers (Fortran / LAMMPS banners), so skip
  // names that are not on disk.
  for (const auto &dir : m_search_paths) {
    for (const auto &name : names) {
      std::string full = (std::filesystem::path(dir) / name).string();
      std::error_code ec;
      if (!std::filesystem::exists(full, ec))
        continue;
      any_file = true;
      h = dynlib::open(full.c_str());
      if (h) {
        m_handles[lib_base] = h;
        return h;
      }
      // Capture immediately after LoadLibrary/dlopen (GetLastError/dlerror).
      last_err = dynlib::error();
    }
  }

  // Fall back to system search (LD_LIBRARY_PATH, etc.)
  for (const auto &name : names) {
    h = dynlib::open(name.c_str());
    if (h) {
      m_handles[lib_base] = h;
      return h;
    }
    last_err = dynlib::error();
  }

  // Stash diagnostics for throw_not_found (thread-local; open is
  // mutex-guarded).
  m_last_load_error = last_err;
  m_last_load_saw_file = any_file;
  m_handles[lib_base] = nullptr;
  return nullptr;
}

bool PluginLoader::lib_present(const char *lib_base) const {
  std::lock_guard<std::mutex> lock(m_mutex);
  auto names = lib_names(lib_base);
  for (const auto &dir : m_search_paths) {
    for (const auto &name : names) {
      std::error_code ec;
      if (std::filesystem::exists(std::filesystem::path(dir) / name, ec))
        return true;
    }
  }
  return false;
}

std::vector<std::string> PluginLoader::search_paths() const {
  std::lock_guard<std::mutex> lock(m_mutex);
  return m_search_paths;
}

void PluginLoader::throw_not_found(const char *lib_base,
                                   const char *description) const {
  std::lock_guard<std::mutex> lock(m_mutex);
  auto names = lib_names(lib_base);
  std::ostringstream oss;
  oss << description << " requested but library not found.\n"
      << "Looked for: ";
  for (size_t i = 0; i < names.size(); ++i) {
    if (i > 0)
      oss << ", ";
    oss << names[i];
  }
  oss << "\n";
  if (!m_search_paths.empty()) {
    oss << "Search paths (config potentials_path + EON_POTENTIALS_PATH):\n";
    for (const auto &p : m_search_paths) {
      oss << "  " << p << "\n";
    }
  }
  if (m_last_load_saw_file) {
    oss << "A matching file was present but LoadLibrary/dlopen failed";
    if (!m_last_load_error.empty())
      oss << ": " << m_last_load_error;
    oss << "\n(often a missing flang_rt / FortranRuntime dependency on "
           "PATH).\n";
  } else if (!m_last_load_error.empty()) {
    oss << "Loader error: " << m_last_load_error << "\n";
  }
  oss << "Set [Potential] potentials_path in config.ini, "
         "or set EON_POTENTIALS_PATH,\n"
         "or ensure the libraries are in LD_LIBRARY_PATH.";
  throw std::runtime_error(oss.str());
}

} // namespace eonc
