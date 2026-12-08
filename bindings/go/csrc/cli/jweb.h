// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The headers jweb.inc (the network clients' requests and answers) needs
// beyond those jrun.cpp includes: jrun.cpp includes the .inc files inside
// its namespace, where no standard header may be included.
#ifndef CLAB_JWEB_H
#define CLAB_JWEB_H
#include <sys/stat.h>
#include <cerrno>
#include <cstdio>
#include <random>
#include <string>
#ifdef _WIN32
#include <direct.h>
#include <fcntl.h>
#include <io.h>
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

// A download's own file (one wfnew made): opened for writing without
// following a link, and written only when it is still a plain file of
// this user's with one name (not a hard link to another file of theirs
// put in its place), so a name another user changed is never written
// through. Windows has no such links in a folder of the user's own.
inline std::FILE *wfopenx(const char *p) {
#ifdef _WIN32
  return std::fopen(p, "wb");
#else
  const int fd = ::open(p, O_WRONLY | O_CREAT | O_NOFOLLOW | O_CLOEXEC, 0600);
  if (fd < 0) return nullptr;
  struct stat st;
  if (::fstat(fd, &st) != 0 || !S_ISREG(st.st_mode) || st.st_nlink != 1 || st.st_uid != ::geteuid() ||
      ::ftruncate(fd, 0) != 0) {
    ::close(fd);
    return nullptr;
  }
  std::FILE *f = ::fdopen(fd, "wb");
  if (f == nullptr) ::close(fd);
  return f;
#endif
}

// Makes the download file t, which must not exist: O_EXCL and
// O_NOFOLLOW, mode 0600, so never a file or a link put there first.
inline bool wfnew(const std::string &t) {
#ifdef _WIN32
  const int fd = ::_open(t.c_str(), _O_WRONLY | _O_CREAT | _O_EXCL | _O_BINARY, _S_IREAD | _S_IWRITE);
  if (fd < 0) return false;
  ::_close(fd);
#else
  const int fd = ::open(t.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_NOFOLLOW | O_CLOEXEC, 0600);
  if (fd < 0) return false;
  ::close(fd);
#endif
  return true;
}

// Whether the download file t is still the user's own plain file with
// one name, before its bytes are hashed and it is renamed.
inline bool wfmine(const std::string &t) {
#ifdef _WIN32
  (void)t;
  return true;
#else
  struct stat st;
  return ::lstat(t.c_str(), &st) == 0 && S_ISREG(st.st_mode) && st.st_nlink == 1 && st.st_uid == ::geteuid();
#endif
}

// A random key drawn once per process (8 bytes), for download names no
// one else can guess but every run of a client in this process repeats.
inline const std::string &wfkey() {
  static std::string k;
  if (k.empty()) {
    std::random_device rd;
    for (int i = 0; i < 8; ++i) k += static_cast<char>(rd() & 255u);
  }
  return k;
}
#endif
