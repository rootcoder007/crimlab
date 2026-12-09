// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)

package crimlab

// The network clients of the R package (ckanres, odtab, fbiget, ...): the
// request each makes and the reading of each answer are the kernels'
// (cli/jweb.inc). When a client asks for a request, Jrun fetches it with
// Fetch and calls the client again with the answers so far, until its
// result. Answers saved before go in the arguments as "resp", an array of
// objects in order; they are used first.

import (
	"encoding/json"
	"errors"
	"io"
	"net"
	"net/http"
	"net/url"
	"os"
	"strconv"
	"strings"
	"time"
)

// Fetch answers one request of a client: req is a JSON object (url, hdr,
// wait, max, redir, head, dest), the answer a JSON object (code, body,
// loc, after, err, tmo). It is StdFetch unless the caller sets another,
// such as one that reads saved answers.
var Fetch = StdFetch

func samehost(a, b string) bool { return a == b || "www."+a == b || a == "www."+b }

// StdFetch is Fetch by net/http: https:// unless the address is http://,
// certificates and host names verified (the default transport), redirects
// followed only to the same host and never from https to http, the whole
// request within wait seconds, the body cut at max bytes, the client's
// User-Agent and no other header of ours, no cookies, no cache.
func StdFetch(req string) (string, error) {
	var q struct {
		URL   string            `json:"url"`
		Hdr   map[string]string `json:"hdr"`
		Wait  float64           `json:"wait"`
		Max   float64           `json:"max"`
		Redir *int              `json:"redir"`
		Head  bool              `json:"head"`
		Dest  string            `json:"dest"`
	}
	if err := json.Unmarshal([]byte(req), &q); err != nil {
		return "", err
	}
	if q.Wait <= 0 {
		q.Wait = 60
	}
	if q.Max <= 0 {
		q.Max = 1 << 26
	}
	hops := 5
	if q.Redir != nil {
		hops = *q.Redir
	}
	a := map[string]any{"url": q.URL}
	ans := func() (string, error) { b, err := json.Marshal(a); return string(b), err }
	fail := func(m string, tmo bool) (string, error) {
		a["err"] = m
		if tmo {
			a["tmo"] = true
		}
		return ans()
	}
	c := &http.Client{
		Timeout: time.Duration(q.Wait * float64(time.Second)),
		CheckRedirect: func(r *http.Request, via []*http.Request) error {
			return http.ErrUseLastResponse
		},
	}
	u := q.URL
	for hop := 0; ; hop++ {
		p, err := url.Parse(u)
		if err != nil || (p.Scheme != "https" && p.Scheme != "http") {
			return fail("not an address the transport can ask: "+u, false)
		}
		m := http.MethodGet
		if q.Head {
			m = http.MethodHead
		}
		r, err := http.NewRequest(m, u, nil)
		if err != nil {
			return fail(err.Error(), false)
		}
		for k, v := range q.Hdr {
			r.Header.Set(k, v)
		}
		res, err := c.Do(r)
		if err != nil {
			var ne net.Error
			return fail(err.Error(), errors.As(err, &ne) && ne.Timeout())
		}
		loc := res.Header.Get("Location")
		if res.StatusCode >= 300 && res.StatusCode < 400 && res.StatusCode != 304 && loc != "" && hops > 0 {
			res.Body.Close()
			n, err := p.Parse(loc)
			switch {
			case err != nil:
				return fail("a redirect to an address that cannot be read: "+loc, false)
			case hop >= hops:
				return fail("more than "+strconv.Itoa(hops)+" redirects", false)
			case p.Scheme == "https" && n.Scheme != "https":
				return fail("a redirect from https:// to "+n.String()+" refused", false)
			case !samehost(strings.ToLower(p.Hostname()), strings.ToLower(n.Hostname())):
				return fail("a redirect to another server refused: "+n.String(), false)
			}
			u = n.String()
			continue
		}
		defer res.Body.Close()
		lim := io.LimitReader(res.Body, int64(q.Max)+1)
		var got int64
		if q.Dest != "" {
			f, err := os.Create(q.Dest)
			if err != nil {
				return fail("cannot open destfile '"+q.Dest+"'", false)
			}
			got, err = io.Copy(f, lim)
			f.Close()
			if err != nil {
				var ne net.Error
				return fail(err.Error(), errors.As(err, &ne) && ne.Timeout())
			}
		} else {
			b, err := io.ReadAll(lim)
			if err != nil {
				var ne net.Error
				return fail(err.Error(), errors.As(err, &ne) && ne.Timeout())
			}
			got = int64(len(b))
			a["body"] = string(b)
		}
		if float64(got) > q.Max {
			delete(a, "body")
			return fail("the answer is larger than the "+strconv.FormatFloat(q.Max, 'f', 0, 64)+" bytes allowed", false)
		}
		a["code"] = res.StatusCode
		if loc != "" {
			a["loc"] = loc
		}
		if ra := res.Header.Get("Retry-After"); ra != "" {
			a["after"] = ra
		}
		return ans()
	}
}

// web runs the client name to its result: first is its answer to args
// (a request).
func web(name, args, first string) (string, error) {
	in := map[string]json.RawMessage{}
	if err := json.Unmarshal([]byte(args), &in); err != nil {
		return "", &Error{name + ": the arguments are not one JSON object."}
	}
	// the answers given were read by the first call
	var resp []json.RawMessage
	if r, ok := in["resp"]; ok {
		json.Unmarshal(r, &resp)
	}
	out := first
	for step := 0; step <= 10000; step++ {
		// only a request is parsed: a large result (odtab()) is not
		var r map[string]json.RawMessage
		if !strings.HasPrefix(out, `{"_req":`) || json.Unmarshal([]byte(out), &r) != nil || len(r) != 1 || r["_req"] == nil {
			return out, nil
		}
		var q struct {
			Pause float64 `json:"pause"`
		}
		json.Unmarshal(r["_req"], &q)
		if q.Pause > 0 {
			time.Sleep(time.Duration(q.Pause * float64(time.Second)))
		}
		a, err := Fetch(string(r["_req"]))
		if err != nil {
			return "", &Error{name + ": " + err.Error()}
		}
		resp = append(resp, json.RawMessage(a))
		b, _ := json.Marshal(resp)
		in["resp"] = b
		next, _ := json.Marshal(in)
		s, err := jrun1(name, string(next))
		if err != nil {
			return "", err
		}
		out = s
	}
	return "", &Error{name + ": more than 10000 requests."}
}
