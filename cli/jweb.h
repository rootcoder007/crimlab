// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The headers jweb.inc (the network clients' requests and answers) needs
// beyond those jrun.cpp includes: jrun.cpp includes the .inc files inside
// its namespace, where no standard header may be included.
#ifndef CLAB_JWEB_H
#define CLAB_JWEB_H
#include <sys/stat.h>
#include <cstdio>
#ifdef _WIN32
#include <direct.h>
#else
#include <fcntl.h>
#include <unistd.h>
#endif
#include "ver.h"

// A file the caller named, opened for writing as fopen(p, "wb") opens it,
// but made with mode 0644 before the umask rather than 0666, so that no
// umask leaves it writable by others. Windows has no such bits.
inline std::FILE *wfopen(const char *p) {
#ifdef _WIN32
  return std::fopen(p, "wb");
#else
  const int fd = ::open(p, O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0644);
  if (fd < 0) return nullptr;
  std::FILE *f = ::fdopen(fd, "wb");
  if (f == nullptr) ::close(fd);
  return f;
#endif
}
#endif
