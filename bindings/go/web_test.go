// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)

package crimlab

import (
	"encoding/json"
	"net/http"
	"net/http/httptest"
	"os"
	"strings"
	"testing"
	"time"
)

const wds = `{"status":"SUCCESS","object":"https://www150.statcan.gc.ca/n1/tbl/csv/35100177-eng.zip"}`

// a client run on saved answers and on a fetch function of the test's
func TestWebSaved(t *testing.T) {
	r, err := Jrun("scres", `{"pid":"35-10-0177-01","resp":[{"code":200,"body":`+strconvQ(wds)+`}]}`)
	if err != nil || r != `"https://www150.statcan.gc.ca/n1/tbl/csv/35100177-eng.zip"` {
		t.Fatalf("scres: %s %v", r, err)
	}
	var asked []string
	old := Fetch
	defer func() { Fetch = old }()
	Fetch = func(q string) (string, error) {
		asked = append(asked, q)
		return `{"code":200,"body":` + strconvQ(wds) + `}`, nil
	}
	if r2, err := Scres(`{"pid":35100177}`); err != nil || r2 != r {
		t.Fatalf("scres by Fetch: %s %v", r2, err)
	}
	if len(asked) != 1 || !strings.Contains(asked[0], `/getFullTableDownloadCSV/35100177/en"`) {
		t.Fatalf("asked: %v", asked)
	}
	Fetch = func(string) (string, error) { return `{"code":404}`, nil }
	if _, err := Ckanres(`{"portal":"https://data.ontario.ca","id":"a"}`); err == nil ||
		!strings.Contains(err.Error(), "does not serve the dataset `a` (404)") {
		t.Fatalf("404: %v", err)
	}
}

func strconvQ(s string) string { b, _ := json.Marshal(s); return string(b) }

func strconvI(n int) string { b, _ := json.Marshal(n); return string(b) }

func TestStdFetch(t *testing.T) {
	s := httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		switch r.URL.Path {
		case "/redir":
			http.Redirect(w, r, "/wds", http.StatusFound)
		case "/away":
			http.Redirect(w, r, "http://example.invalid/wds", http.StatusFound)
		case "/big":
			w.Write([]byte(strings.Repeat("x", 5000)))
		case "/slow":
			time.Sleep(2 * time.Second)
		case "/ua":
			w.Write([]byte(r.Header.Get("User-Agent")))
		default:
			w.Write([]byte(wds))
		}
	}))
	defer s.Close()
	q := func(path string, extra string) string {
		return `{"url":"` + s.URL + path + `","hdr":{"User-Agent":"crimlab/test"},"wait":5,"max":1000000` + extra + `}`
	}
	get := func(req string) map[string]any {
		a, err := StdFetch(req)
		if err != nil {
			t.Fatal(err)
		}
		var m map[string]any
		json.Unmarshal([]byte(a), &m)
		return m
	}
	if a := get(q("/redir", "")); a["code"] != 200.0 || a["body"] != wds {
		t.Fatalf("redirect: %v", a)
	}
	if a := get(q("/away", "")); !strings.Contains(a["err"].(string), "another server refused") {
		t.Fatalf("away: %v", a)
	}
	if a := get(q("/redir", `,"redir":0`)); a["code"] != 302.0 {
		t.Fatalf("no redirect: %v", a)
	}
	if a := get(q("/big", `,"max":1000`)); !strings.Contains(a["err"].(string), "larger than the 1000 bytes") {
		t.Fatalf("cap: %v", a)
	}
	if a := get(strings.Replace(q("/slow", ""), `"wait":5`, `"wait":0.5`, 1)); a["tmo"] != true {
		t.Fatalf("timeout: %v", a)
	}
	d := t.TempDir() + "/t.json"
	if a := get(q("/ua", "")); a["body"] != "crimlab/test" {
		t.Fatalf("user agent: %v", a)
	}
	r, err := Srcget(`{"url":"` + s.URL + `/wds","dest":"` + d + `"}`)
	b, _ := os.ReadFile(d)
	if err != nil || string(b) != wds ||
		!strings.Contains(r, `"sha256":"a4`) && !strings.Contains(r, `"bytes":`+strconvI(len(wds))) {
		t.Fatalf("srcget: %s %v", r, err)
	}
	if _, err := Srcget(`{"url":"` + s.URL + `/wds","dest":"` + d + `"}`); err == nil ||
		!strings.Contains(err.Error(), "exists; `over = TRUE` replaces it") {
		t.Fatalf("srcget again: %v", err)
	}
}

func TestWebNet(t *testing.T) {
	if os.Getenv("CRIMLAB_NET") != "1" {
		t.Skip("the public services: CRIMLAB_NET=1")
	}
	if r, err := Scres(`{"pid":"35-10-0177-01"}`); err != nil || !strings.HasPrefix(r, `"https://www150.statcan.gc.ca/`) {
		t.Fatalf("scres: %s %v", r, err)
	}
}
