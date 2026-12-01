// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)

package crimlab

import (
	"go/ast"
	"go/parser"
	"go/token"
	"strings"
	"testing"
)

// The doc comments of fns.go carry the formulas (in plain text) and the
// references of the R help pages (cli/fdoc.txt, made by dev/rdoc.R).
func TestDoc(t *testing.T) {
	f, err := parser.ParseFile(token.NewFileSet(), "fns.go", nil, parser.ParseComments)
	if err != nil {
		t.Fatal(err)
	}
	want := map[string][2]string{
		"Vodtst": {"ratio_g = (D_g / D_r) / (N_g / N_r)", "10.1198/016214506000000168"},
		"Tfrp":   {"prod_h (1 - L_h)", "10.1016/S1355-0306(98)72068-4"},
		"Bnet":   {"P(x_1, ..., x_V) = prod over v", "10.1111/j.2517-6161.1988.tb01721.x"},
		"Abcbf":  {"(A_0(t) / A_1(t))", "10.1145/42372.42381"},
	}
	got := map[string]string{}
	for _, d := range f.Decls {
		if fd, ok := d.(*ast.FuncDecl); ok && fd.Doc != nil {
			got[fd.Name.Name] = fd.Doc.Text()
		}
	}
	for n, w := range want {
		d := strings.Join(strings.Fields(got[n]), " ")
		for _, s := range w {
			if !strings.Contains(d, s) {
				t.Errorf("%s: the doc comment lacks %q", n, s)
			}
		}
	}
}
