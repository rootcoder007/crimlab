// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// The headers jweb.inc (the network clients' requests and answers) needs
// beyond those jrun.cpp includes: jrun.cpp includes the .inc files inside
// its namespace, where no standard header may be included.
#ifndef CLAB_JWEB_H
#define CLAB_JWEB_H
#include <sys/stat.h>
#ifdef _WIN32
#include <direct.h>
#endif
#include "ver.h"
#endif
