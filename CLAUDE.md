# gas_studies — working notes for Claude

Garfield++ microscopic-tracking study of **the gas, not a detector**: where an electron born at a
known energy with an isotropic direction in a uniform field has its first collision, with what
energy, and which way it goes afterwards. C++ binary + PyQt5/PyROOT GUI sharing one JSON schema.

**Read [HANDOFF.md](HANDOFF.md) before doing anything non-trivial** — environment, repository
layout, the Garfield++ API semantics verified against source, and the traps already hit and fixed.
[README.md](README.md) is the physics and the full config reference.

## Hard rules

- **`simulation.enable_rkn_steps` stays `false`.** It invalidates the reconstructed pre-collision
  direction (which reproduces Garfield's *closed-form* step) and dominates runtime. With a uniform
  field and no magnetic field the closed form is already exact.
- **Verify, don't assert.** After any change to the physics or the bookkeeping, run all three:
  `ctest --test-dir build`, a scan (the zero-field self-check must print `OK`, with `never collided`
  and `left the box` both `0`), and `tools/verify_reconstruction.py` on the output.
- **ROOT titles must be ASCII** — `TLatex` is byte-oriented and renders a UTF-8 em-dash as `â`.
- **Every histogram needs an explicit `h->SetDirectory(dir)`** — `TH1::AddDirectory(false)` is set
  globally, so otherwise `TDirectory::Write()` writes an empty directory with no error.
- **Histogram axis ranges are resolved once per run** (`HistRanges` in `main`), never per scan point:
  overlays silently clip to the first curve's axis.
- **Check `git remote -v` before committing.** This directory is its own repo
  (`lmoleri/gas_studies`); the parent `Garfield++/` tree is a *different* repo that deliberately
  gitignores it.
- For GitHub-rendered math in `.md`, use fenced ` ```math ` blocks, never inline `$…$`.

## Commands

```bash
cmake --build build -j4
ctest --test-dir build --output-on-failure
GARFIELD_INSTALL=../../local/garfield ./build/gas_study --config config/default_gas_study.json
python3 tools/verify_reconstruction.py results/default_scan/gas_study.root
python3 gui/app.py          # needs the miniforge python (PyROOT + PyQt5)
```

Configure-from-scratch flags are in [HANDOFF.md §3](HANDOFF.md). Exit code `2` means the run wrote
everything but a self-check flagged something; `0` is clean.

## Conventions

- Output is µm / ns / eV / degrees; internals are Garfield's cm / ns / eV.
- Config schema, CLI, output layout and GUI structure deliberately mirror the sibling projects —
  `../double_THGEM` is the closest model. Match them rather than inventing a new style.
- `vendor/garfieldpp/Source/` is the authoritative reference for Garfield behaviour; cite it by
  file and line rather than relying on documentation.
