// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)

package crimlab

/*
#include <stdint.h>
#include <stdlib.h>
void clab_jset(void *res, const char *json);
*/
import "C"

import (
	"errors"
	"fmt"
	"runtime/cgo"
	"unsafe"
)

// Func is a function of the caller for Jrunf: it takes the JSON array of
// its arguments and returns its JSON result. An error is its failure
// (what follows is the function's own rule: abcbf stops with the
// message, optbs drops that resample, valrules reports the rule as one
// that could not be evaluated); an error that wraps ErrStop stops the
// whole call, as does a panic, which Jrunf then returns as an error.
type Func func(args string) (string, error)

// ErrStop, wrapped in the error of a Func, stops the whole call.
var ErrStop = errors.New("crimlab: stopped")

type jcall struct {
	fns    map[string]Func
	failed error // a panic or an ErrStop, returned by Jrunf
}

//export clabGoCb
func clabGoCb(ud unsafe.Pointer, tag, in *C.char, res unsafe.Pointer) (rc C.int) {
	j := cgo.Handle(uintptr(ud)).Value().(*jcall)
	set := func(s string) {
		cs := C.CString(s)
		C.clab_jset(res, cs)
		C.free(unsafe.Pointer(cs))
	}
	defer func() {
		if p := recover(); p != nil {
			j.failed = fmt.Errorf("crimlab: the function %q panicked: %v", C.GoString(tag), p)
			set("interrupted")
			rc = 6 // CLAB_ESTOP
		}
	}()
	f := j.fns[C.GoString(tag)]
	if f == nil {
		set("no function of that tag")
		return 1
	}
	out, err := f(C.GoString(in))
	if err != nil {
		set(err.Error())
		if errors.Is(err, ErrStop) {
			j.failed = err
			return 6
		}
		return 1 // CLAB_EARG
	}
	set(out)
	return 0
}
