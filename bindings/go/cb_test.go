// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)

package crimlab

import (
	"encoding/json"
	"errors"
	"fmt"
	"strings"
	"sync"
	"testing"
)

// a simulator of n summaries: n copies of v
func fixed(v float64) Func {
	return func(args string) (string, error) {
		var a []int
		if err := json.Unmarshal([]byte(args), &a); err != nil {
			return "", err
		}
		s := make([]string, a[0])
		for i := range s {
			s[i] = fmt.Sprint(v)
		}
		return "[" + strings.Join(s, ",") + "]", nil
	}
}

const abc = `{"obs": 0.8, "sim0": {"call": "s0"}, "sim1": {"call": "s1"}, "n": 400, "tol": 0.15, "seed": 3}`

func TestCallbackResults(t *testing.T) {
	r, err := Jrunf("abcbf", abc, map[string]Func{"s0": fixed(0.9), "s1": fixed(0.5)})
	if err != nil {
		t.Fatal(err)
	}
	var o struct {
		Acc map[string]float64 `json:"acc"`
		N   map[string]float64 `json:"n"`
	}
	if err := json.Unmarshal([]byte(r), &o); err != nil {
		t.Fatal(err)
	}
	// every H0 draw is within the tolerance, no H1 draw is
	if o.Acc["h0"] != o.N["h0"] || o.Acc["h1"] != 0 || o.N["h0"]+o.N["h1"] != 400 {
		t.Fatal(r)
	}
	// the propositions are those of the built-in simulators for the same seed
	b, _ := Jrun("abcbf", `{"obs": 0.8, "sim0": {"norm": {"mean": 1}}, "sim1": {"norm": {}}, "n": 400, "tol": 0.15, "seed": 3}`)
	if !strings.Contains(b, fmt.Sprintf(`"n":{"h0":%v,`, o.N["h0"])) {
		t.Fatal(b, r)
	}
}

func TestCallbackErrors(t *testing.T) {
	boom := func(string) (string, error) { return "", errors.New("the simulator broke") }
	_, err := Jrunf("abcbf", abc, map[string]Func{"s0": boom, "s1": fixed(0)})
	if err == nil || !strings.Contains(err.Error(), "abcbf: `sim0(n)` failed: the simulator broke") {
		t.Fatal(err)
	}
	pan := func(string) (string, error) { panic("oops") }
	_, err = Jrunf("abcbf", abc, map[string]Func{"s0": pan, "s1": fixed(0)})
	if err == nil || !strings.Contains(err.Error(), "panicked: oops") {
		t.Fatal(err)
	}
	stop := func(string) (string, error) { return "", fmt.Errorf("enough: %w", ErrStop) }
	_, err = Jrunf("abcbf", abc, map[string]Func{"s0": stop, "s1": fixed(0)})
	if !errors.Is(err, ErrStop) {
		t.Fatal(err)
	}
	// optbs drops a resample whose fit fails
	k := 0
	fit := func(string) (string, error) {
		k++
		if k%3 == 0 {
			return "", errors.New("no fit")
		}
		return "0", nil
	}
	perf := func(string) (string, error) { return "1", nil }
	r, err := Jrunf("optbs", `{"fit": {"call": "f"}, "perf": {"call": "p"}, "data": {"i": [1, 2, 3]}, "nboot": 9, "seed": 1}`,
		map[string]Func{"f": fit, "p": perf})
	if err != nil || !strings.Contains(r, `"nok":6`) {
		t.Fatal(r, err)
	}
	// valrules: a rule whose function fails could not be evaluated
	r, err = Jrunf("valrules", `{"data": {"a": [1, 2]}, "rules": {"rule": "fn", "name": "r", "col": "a", "expr": {"call": "e"}}}`,
		map[string]Func{"e": boom})
	if err != nil || !strings.Contains(r, "the rule could not be evaluated: the simulator broke") {
		t.Fatal(r, err)
	}
	// no callback outside Jrunf
	if _, err := Jrun("abcbf", abc); err == nil {
		t.Fatal("no error")
	}
}

func TestCallbackGoroutines(t *testing.T) {
	want, err := Jrunf("abcbf", abc, map[string]Func{"s0": fixed(0.9), "s1": fixed(0.7)})
	if err != nil {
		t.Fatal(err)
	}
	var wg sync.WaitGroup
	got := make([]string, 8)
	for i := range got {
		wg.Add(1)
		go func(i int) {
			defer wg.Done()
			got[i], _ = Jrunf("abcbf", abc, map[string]Func{"s0": fixed(0.9), "s1": fixed(0.7)})
		}(i)
	}
	wg.Wait()
	for _, g := range got {
		if g != want {
			t.Fatal(g)
		}
	}
}
