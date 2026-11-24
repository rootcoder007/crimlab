/* SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
 *
 * Every function of the Python package by name, with JSON in and JSON out:
 * the one entry point the command-line program and the Rust, Java and
 * JavaScript bindings call. The functions, their arguments and their
 * checks are those of the Python package (py/ext/clab.cpp), so a binding
 * holds no per-function code.
 */
#ifndef CLAB_JRUN_H
#define CLAB_JRUN_H

#include "crimlab.h"

#ifdef __cplusplus
extern "C" {
#endif

/* out was too small: *need bytes (with the final NUL) are needed */
#define CLAB_ESIZE 3

/* Runs function fn (an R function name, such as "orrisk") on in, a JSON
 * object of named arguments ("{}" or NULL for none). Writes to out, of
 * cap bytes, a NUL-terminated JSON result (CLAB_OK) or a one-line message
 * "fn: what is wrong" (CLAB_EARG; CLAB_ENOMEM, "fn: not enough memory for
 * this size.", when an allocation failed); *need is the size either
 * needs. No exception and no abort leaves it where the build has
 * exceptions; without them (WebAssembly) a failed allocation stops the
 * module and clab_oomed() says so. A
 * number the JSON cannot hold is written as the string "NaN", "Inf" or
 * "-Inf"; a missing value (R's NA) as null. Thread-safe. */
int clab_jrun(const char *fn, const char *in, char *out, int cap, int *need);

/* A function of the caller, for clab_jrunf(). The caller puts it in the
 * arguments as the object {"call": "<tag>"}, at the place of an argument
 * that is a function (abcbf()'s sim0, sim1 and dist, optbs()'s fit and
 * perf, rul()'s expr), and clab_jrunf() calls cb(ud, tag, in, res) with
 * in a JSON array of the function's arguments. cb hands its JSON result
 * to clab_jset(res, json) and returns CLAB_OK; when the caller's function
 * failed it hands its message the same way and returns CLAB_EARG (what
 * follows is the function's own rule: abcbf() stops with the message,
 * optbs() drops that resample, valrules() reports the rule as one that
 * could not be evaluated); CLAB_ESTOP stops the whole call at once (an
 * interrupt), and clab_jrunf() then returns CLAB_ESTOP. cb runs on the
 * thread that called clab_jrunf(), before it returns, and must not unwind
 * (no exception, panic or longjmp) through it. */
#define CLAB_ESTOP 6
typedef int (*clab_jcb)(void *ud, const char *tag, const char *in, void *res);

/* clab_jrun() with the functions of the caller run by cb (NULL: none, an
 * argument {"call": tag} is then refused); ud is passed to cb unchanged.
 * The result or the message is written to *out, a NUL-terminated string
 * from malloc() that the caller frees with clab_jfree(), so that the
 * caller's functions run once (clab_jrun()'s CLAB_ESIZE would run them
 * again); *out is NULL only when that copy could not be made
 * (CLAB_ENOMEM). Thread-safe as clab_jrun(). */
int clab_jrunf(const char *fn, const char *in, clab_jcb cb, void *ud, char **out);
void clab_jfree(char *p);

/* The JSON result (or the message) of a function of the caller: copied
 * into res, the last argument cb was given; NULL json is "null". */
void clab_jset(void *res, const char *json);

/* The functions and their arguments, as a JSON object
 * {"orrisk": ["or", "rate", "share"], ...}. Static storage. */
const char *clab_jfns(void);

/* 1 when the module stopped because an allocation failed (a build without
 * exceptions, where nothing can be unwound), 0 otherwise. */
int clab_oomed(void);

#ifdef __cplusplus
}
#endif

#endif
