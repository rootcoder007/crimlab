# Proofs

The Lean 4 theorems `crimlab::proof()` names. Each file imports Mathlib;
facts that several files use (the weighted mean, the inverse logit, shares
and centred sums) are proved once in `Base.lean` and imported from there.

To check them (the first run downloads a prebuilt Mathlib, about 5 GB):

```sh
lake exe cache get
lake build
```

A clean build with no `sorry` is the check; CI runs it on every change here.
