# Awesome-OS capability recipe for crimlab / libcrimlab (upstream-provided)

I maintain crimlab, and I wrote this so `cap-forensic` builds the core instead of
describing it. The wrapper names the library but does not build it, and
`prebuilt/manifest` carries one placeholder digest reused across four platforms
(`win32_x86_64`, `linux_x86_64`, `linux_aarch64`, `darwin_arm64`) with no release
behind it. Somebody downstream will pin that digest, which makes it worse than a
missing line.

## What to copy where

| file here | destination in the capability repo |
| :--- | :--- |
| `scripts/build-native.mts` | `scripts/build-native.mts` |
| `tests/capability.test.mts` | `tests/capability.test.mts` |
| `NOTICE.txt` | `NOTICE`, appended to the existing one |
| this `README.md` | keep it under `contrib/awesome-os/`, or fold it into your own |

## Running it

```bash
node scripts/build-native.mts            # build, stage, hash, write prebuilt/manifest
node scripts/build-native.mts --dry-run  # configure and build, write nothing
node scripts/build-native.mts --build-dir /tmp/b  # reuse a build tree
node --test tests/capability.test.mts    # manifest shape, version agreement, no reused digest
```

The script finds the repository root by walking up to `CMakeLists.txt` and takes
the version from `DESCRIPTION`, the only place crimlab keeps it. It builds the
C++17 core with `-DCMAKE_BUILD_TYPE=Release`, stages
`libcrimlab.{so,dylib,dll,a}` and the `crimlab` tool, packs them into one
deterministic tarball (`--sort=name --mtime=@0 --owner=0 --group=0`), and writes
the SHA-256 of that tarball under the platform it actually built on. Other
platforms stay absent until somebody builds them there.

The build tree goes to the system temp directory unless you pass `--build-dir`,
and the script writes a `prebuilt/.gitignore` that keeps the staged layer and the
tarball out of `git add -A`. Only `prebuilt/manifest` is meant to be committed.

The manifest carries two hashes. `source` is the SHA-256 of `git archive` at the
commit being built: it is the same on every machine and every run, so it is the
value to check against upstream. The per-platform line is the SHA-256 of the
layer this run produced; for a compiled layer it can change between builds
because of linker build-ids and archive headers, which is normal. The source pin
is what makes the artefact comparable, and it is the line to check first.

Requirements: CMake 3.16 or newer and a C++17 compiler. The R, Python, Go, Rust,
Java and JavaScript bindings are not built. The capability wraps the C-ABI core,
and that is all `cap-forensic` uses.

## Licence and attribution

crimlab is GPL-3.0-or-later. The Apache-2.0 licence of the capability
repository applies to the files in that repository. It does not alter the
licence of libcrimlab, which remains GPL-3.0-or-later wherever it is
distributed.

A distributed image, package or layer that includes the core is required by
Section 6 of the GPL to carry the corresponding source code and the notice in
`NOTICE.txt` alongside it.

Author: **Vansh Singh Ruhela** (`rootcoder007`), ORCID
[0009-0004-1750-3592](https://orcid.org/0009-0004-1750-3592),
<https://github.com/rootcoder007/crimlab>, <https://crimlab.dev>.

## If something does not build

Open an issue at <https://github.com/rootcoder007/crimlab/issues> with the CMake
log rather than carrying a local patch. The core already builds on Fedora,
Debian and macOS, so a failure on your target is a bug worth fixing upstream.
