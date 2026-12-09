// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab: the shared numerical helpers of kutil.h that are not inline.
#include "kutil.h"

#include <chrono>

#include "crimlab.h"

namespace {

// The host's check and how much work runs between two calls of it; per
// thread, what has been done since the last call and whether the host
// asked to stop.
int (*hook)(void) = nullptr;
double every = 4194304.0;  // 2^22 operations: a few milliseconds
thread_local double done = 0.0;
thread_local bool hit = false;
// The clock: a poll's work w is an estimate, and some loops count far less
// than they cost (a bootstrap replicate counted as n p m runs a simplex of
// many pivots), so the host is also asked once `tick` has passed since it
// last was. The clock is read on a poll of much work (w >= 2^14) and on
// every 64th poll otherwise, so a poll of a hot loop still costs an
// addition and a compare.
using clk = std::chrono::steady_clock;
constexpr auto tick = std::chrono::milliseconds(200);
thread_local clk::time_point last{};
thread_local unsigned calls = 0;
thread_local bool oom = false;

}  // namespace

namespace kutil {

void oomset() noexcept { oom = true; }

bool oomtake() noexcept {
  const bool r = oom;
  oom = false;
  return r;
}

bool stop(double w) {
  if (hit) return true;
  if (hook == nullptr) return false;
  done += w;
  if (done < every) {
    if (w < 16384.0 && ++calls < 64) return false;
    calls = 0;
    if (clk::now() - last < tick) return false;
  }
  done = 0.0;
  calls = 0;
  last = clk::now();
  hit = hook() != 0;
  return hit;
}

}  // namespace kutil

extern "C" {

void clab_onintr(int (*f)(void), double ev) CLAB_TRY {
  hook = f;
  every = ev >= 0.0 ? ev : 4194304.0;
  done = 0.0;
  hit = false;
  calls = 0;
  last = clk::time_point{};
} CLAB_CATCHV

int clab_intrd(int clr) CLAB_TRY {
  const int r = hit ? 1 : 0;
  if (clr != 0) {
    hit = false;
    done = 0.0;
  }
  return r;
} CLAB_CATCH(CLAB_ENOMEM)

}  // extern "C"
