# HANDOFF — notes for the next agent

This file is for whoever (human or model) picks the project up next. The
[README](README.md) explains *what the project does and why the numbers look the way they do* —
read it first, it is the real documentation. This file covers only what the README deliberately
leaves out: the machine it was built on, how the repositories nest, the Garfield++ API facts that
were verified against source rather than assumed, and the traps that cost time the first time round.

**State as of 2026-08-31:** complete and verified end to end. Build clean (no warnings), CTest 1/1,
zero-field self-check passing, the full 36-point default scan reproduced, every GUI tab exercised
against real output. There is no work in progress and nothing half-finished. Two commits on `main`,
pushed.

---

## 1. Repository topology — read this before you run `git` anywhere

The project lives **inside** another git repository, but is **not part of it**:

```
~/Documents/software/Garfield++/        <- workspace repo:  lmoleri/tgc-garfield
├── local/garfield/                     <- the Garfield++ install this links against
├── vendor/garfieldpp/                  <- Garfield++ source (read it; it is the real reference)
└── projects/
    ├── tgc/  THGEM/  THGEM_corner/     <- tracked by the workspace repo
    ├── parallel_plate/                 <- own repo, excluded
    ├── THGEM/ double_THGEM/            <- own repos, excluded  (the siblings this is modelled on)
    ├── THGEM_mesh/                     <- own repo, excluded
    └── gas_studies/                    <- THIS project. Own repo: lmoleri/gas_studies. Excluded.
```

The exclusion is one line, `projects/gas_studies/`, in the **workspace** `.gitignore`
(`~/Documents/software/Garfield++/.gitignore`, committed there as `8b4fd5d`). Consequences:

- `git status` run from the project directory talks about `lmoleri/gas_studies`. Run from anywhere
  above it, it talks about `lmoleri/tgc-garfield` and will not see this project at all. Check
  `git remote -v` before you commit anything.
- Both remotes are **SSH** (`git@github.com:…`). On a machine without `lmoleri`'s key, fetch will
  fail; switch the remote to HTTPS or add a key rather than assuming the repo is gone.
- `build/` and `results/` are gitignored in both repos. **A fresh clone has no binary and no data** —
  you must build and re-run before any plot exists. A full default scan is only ~20 s, so this is
  cheap (see §3).

Unrelated loose end you will see and should leave alone: four `projects/tgc/docs/*.tex` files are
untracked in the workspace repo. They were untracked before this project started and are not ours.

## 2. The machine it was built on

| | |
|---|---|
| macOS | Darwin 25.6 (Apple Silicon) |
| ROOT | 6.36.06 |
| Python | 3.12 from **miniforge** (`/Users/luca/miniforge3/bin/python3`) — PyROOT and PyQt5 both live there |
| CMake | 3.29.6 |
| Garfield++ install | `~/Documents/software/Garfield++/local/garfield` |
| Garfield++ source | `~/Documents/software/Garfield++/vendor/garfieldpp` |
| Compiler | AppleClang, C++20 |

Two environment quirks that the build commands in the README encode, and that you will have to
re-derive if you move machines:

- ROOT's `FindVdt.cmake` does not find Vdt in this workspace, so `-DVDT_INCLUDE_DIR` and
  `-DVDT_LIBRARY` are passed explicitly, pointing into miniforge.
- Sourcing `setupGarfield.sh` does **not** propagate into `cmake`; the Garfield install is found via
  `CMAKE_PREFIX_PATH` instead. At *runtime* the binary wants `GARFIELD_INSTALL` set so Magboltz can
  find its cross-section database — the GUI sets it for you, a bare shell run does not.
- The GUI must run under the **miniforge** python (the one that has PyROOT). `/usr/bin/python3`
  will not import `ROOT`.

JSON parsing uses a vendored `third_party/nlohmann/json.hpp` — no package manager involved.

## 3. First five minutes

```bash
cd ~/Documents/software/Garfield++/projects/gas_studies
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DVDT_INCLUDE_DIR=/Users/luca/miniforge3/include \
  -DVDT_LIBRARY=/Users/luca/miniforge3/lib/libvdt.dylib \
  -DCMAKE_PREFIX_PATH="/Users/luca/Documents/software/Garfield++/local/garfield;/Users/luca/miniforge3"
cmake --build build -j4
ctest --test-dir build --output-on-failure            # ~0.5 s, 2x2 smoke scan
GARFIELD_INSTALL=../../local/garfield ./build/gas_study --config config/default_gas_study.json
python3 tools/verify_reconstruction.py results/default_scan/gas_study.root
python3 gui/app.py
```

If those five commands pass you have reproduced the entire verified state. Expected: build with no
warnings, CTest 1/1, the scan ending in `Self-checks` with `mean free path : OK`, `never collided
: 0`, `left the box : 0`, and `verify_reconstruction.py` reporting `PASS` with a max direction error
of order 10⁻⁶ degrees.

**Exit codes are meaningful**: `0` clean, `2` the run finished and wrote everything but a self-check
flagged something (failed mean-free-path validation, or electrons that left the box / never
collided), anything else a real error. The GUI distinguishes them; so should you.

## 4. Garfield++ facts verified against source — not from documentation

These were read out of `vendor/garfieldpp/Source/AvalancheMicroscopic.cc`, in the **gas, no-B-field**
path (`TransportElectron`; `TransportElectronSc` is the semiconductor path and has *different
conventions*). They are the foundation of the whole measurement, so do not take them on trust from
anywhere else, including from me.

`SetUserHandleCollision(void(*)(x,y,z,t,type,level,medium,e0,e1,dx0,dy0,dz0,dx1,dy1,dz1))`:

- Called **only for real collisions** — the null-collision `continue` sits above the
  `CallUserHandles` call site, so you never have to filter null steps out yourself.
- `x,y,z,t` are the **collision point and time**: coordinates are advanced to the end of the free
  flight before the handle runs.
- `e0` = energy just **before** the collision, `e1` = just **after**.
- `(dx0,dy0,dz0)` is the direction at the **start of the free flight**, *not* just before the
  collision. This is the single most misleading part of the API: at 50 kV/cm the electron gains
  >10 eV during one flight, so that vector is useless as a stand-in for the incoming direction.
- `(dx1,dy1,dz1)` is the direction **after** the collision, and is handed over directly.
- In a **gas** all of these are **unit vectors**. In the semiconductor path they are **momenta**.
- The handle is a plain C function pointer — no `std::function`, no user-data argument. Hence the
  file-scope `g_collector` singleton in `src/gas_study.cc`. That is not laziness; there is no other
  way to carry state in.

**Reconstructing the pre-collision direction** (what the binary does, and why it is exact):

```
c1   = SpeedOfLight * sqrt(2/ElectronMass)
b1   = sqrt(e_flight_start / e0)
b2   = 0.5 * c1 * dt / sqrt(e0)
k_in = normalise(k_start * b1 + E_internal * b2)
```

`e_flight_start` is the previous collision's `e1` (the launch energy for the first flight), `dt` the
time since it, and `E_internal` the **sign-flipped** field Garfield uses internally for electrons
(= −`Ez` of the component). This reproduces Garfield's own closed-form step, which is an exact
parabola when the field is uniform and there is no magnetic field — so the reconstruction is exact,
not approximate. **It is only valid with `EnableRKNSteps(false)`** (see §5).

**The electron charge is negative.** To push electrons toward +z the component is set to
`Ez = −|E|`, and the collector stores `fieldInternalZ = +|E|`.

**RNG seeding is split.** `AvalancheMicroscopic` does **not** draw from ROOT's `gRandom`; it uses
Garfield's own engine. Both must be seeded, and `Random::SetEngine` copies the engine *by value*, so
seed before installing it:

```cpp
gRandom->SetSeed(seed);                 // non-Garfield draws only
Garfield::RandomEngineRoot eng;
eng.SetSeed(seed);                      // must come first
Garfield::Random::SetEngine(eng);       // installs a copy
```

Wired to `simulation.random_seed` at [src/gas_study.cc:1316](src/gas_study.cc#L1316).

**No gas table is needed.** `MediumMagboltz::Initialise(false)` builds the collision-rate tables
straight from the Magboltz cross-section database. `GenerateGasTable()` — the multi-hour step the
THGEM projects need — produces drift-velocity / Townsend / diffusion tables, which microscopic
tracking never consults. If anyone proposes generating a `.gas` file for this project, they have
confused it with its siblings.

## 5. Traps already hit — do not reintroduce

1. **`enable_rkn_steps` must stay `false`.** It was shipped `true` in both JSON configs while the C++
   default said `false`; configs win, so every early run used it. It dominated runtime (8 min → 20 s
   when turned off) **and** silently invalidated the reconstructed pre-collision direction, because
   RKN integrates the flight numerically over an adaptive *integer* number of sub-steps instead of
   using the closed form. Nothing in the distributions looked wrong — only
   `tools/verify_reconstruction.py` caught it, via acceleration ratios quantised at 2/3, 5/6, 8/9
   (= 1−1/3k), which gave the sub-step count away. The binary now prints a warning if you turn it
   on. With a uniform field and no B field, RKN buys exactly nothing.
2. **`TH1::AddDirectory(false)` + `TDirectory::Write()` silently writes an empty directory.** It is
   set globally in `main`, so every histogram needs an explicit `h->SetDirectory(dir)`. That is what
   the `mk` lambda in `RunScanPoint` exists for.
3. **Histogram axes must be resolved once per run, not per scan point.** Overlaying histograms with
   different ranges clips the later ones to the first one's axis without complaining — a 50 kV/cm
   energy spectrum with a mean of 3.8 eV drawn on a 0–4 eV axis reads as a plateau and looks
   physical. `HistRanges` is computed once in `main()` and threaded down for exactly this reason.
4. **A live ROOT `TCanvas` at interpreter exit segfaults PyROOT.** `EndOfProcessCleanups` destroys
   it, which emits `Closed()` into a Python callback when no interpreter is left. `ResultsPanel.shutdown()`
   disconnects and drops the canvases from `closeEvent`. (The mirror-image crash — a
   *reused dead* canvas on macOS — is what `_ensure_canvas` guards.)
5. **ROOT `TLatex` titles are byte-oriented**: a UTF-8 em-dash renders as `â`. Keep every ROOT title
   ASCII. Markdown and Python strings are fine.
6. **A flat percentage tolerance on a statistical quantity is meaningless.** The zero-field check
   compares against `max(configured_pct, 3 × SEM)`; at 2000 primaries the SEM alone is ~2.2 %, so a
   flat 5 % band fails at random.
7. **Patching source with Python: anchor on unique strings.** A `s.index("  } catch (const
   std::exception& e) {")` matched the `catch` inside a helper rather than the one in `main` and
   duplicated 1000 lines of the file. Prefer `Edit`, or `sed` with a line range you have checked.
8. **Background jobs started with `&` or `nohup` inside a tool call report "completed" when the
   wrapper shell exits, not when the work finishes** — and are killed when the session tears down.
   Verify long runs from the OS (`pgrep -f build/gas_study`), and `setsid`/`disown` anything that
   must outlive the session. Not a problem at 20 s per scan, but it will be if you raise the
   statistics.
9. **GitHub mangles `$…$` inline math in `.md` files** (CommonMark strips backslashes before ASCII
   punctuation, so `\,` and `\%` die, and `%` then comments out the rest of the expression). The
   README uses fenced ` ```math ` blocks for this reason. Keep it that way.

## 6. A correction worth carrying forward

The original plan for this project claimed that "the energy gained over one mean free path at
50 kV/cm is ~5 meV" and therefore that the first-collision distributions would be nearly
field-independent. That was wrong by a factor of ~1000 — it is ~5–13 **eV**, comparable to or larger
than the launch energy. The field turned out to be the *most* interesting axis in the scan, and the
README's physics section is written around the corrected picture. If you find any older note or
message repeating the "field-independent" claim, it is stale.

The one thing that genuinely *is* field-independent is the fraction of electrons colliding within
100 nm — because 100 nm is far too short for the field to have done any work yet.

## 7. Known limitations and natural next steps

Nothing here is broken; these are the honest edges.

- **Wasted simulation at high field.** The time window is sized from the collision rate at the
  *launch* energy, but the electron heats up, so `n_coll_mean` runs far above
  `collisions_per_electron` (354 against a requested 5 at 0.5 eV / 50 kV/cm). It is wasted work, not
  a wrong result, and the window cannot simply be shortened: a cold electron's *first* collision
  genuinely takes ~1/rate(E₀). A real fix would stop the track on collision count rather than time,
  which the collision handle could do by throwing or by a flag the transport loop checks.
- **Null-collision overhead is irreducible.** The free-flight time is drawn from the maximum
  collision rate over the whole energy grid (13 072 ns⁻¹, peaked at 16 eV from a CO₂ resonance), so
  a 0.5 eV electron wastes ~108 null steps per real collision. Lowering `max_electron_energy_eV`
  does not help — 16 eV is inside the range a 50 kV/cm electron actually reaches, and Garfield would
  raise the ceiling back. (60 eV is the default because it *sharpens the energy grid* and halves the
  mean-free-path validation residual, not because it is faster.)
- **Only Ar:CO₂ 93:7 has been exercised.** The gas is fully configurable and nothing in the code is
  mixture-specific, but no other mixture has been validated. The zero-field check is the thing to
  run first after changing gas.
- **`docs/` is empty.** The siblings keep a LaTeX manual there. If this project ever needs one, that
  is where it goes, and `projects/*/docs/*.pdf` is already gitignored in the workspace.
- Plausible extensions, in rough order of value: magnetic field (which would break the closed-form
  reconstruction — you would need the RKN path *and* a different verification identity); a
  penning-transfer / excitation-channel breakdown of the collision types already recorded in the
  `collisions` tree; mixture scans as a third axis; the bounded-gap variant (two planes 100 nm
  apart) that was explicitly *not* built, because the user chose unbounded gas so the distributions
  would be untruncated.

## 8. How the user works

- They want the physics *verified*, not asserted. Every claim in the README is backed by a check
  that was actually run — the zero-field mean-free-path validation, the parabola identity in
  `tools/verify_reconstruction.py`, electron-loss counts. When you add something, add its check.
- They are a detector physicist and read Garfield source directly. Pointing at
  `vendor/garfieldpp/Source/…:line` is a useful answer; "the documentation says" is not.
- Report failures plainly, including when a verification failed or a claim of theirs (or mine) was
  wrong. The RKN bug and the 1000× energy-estimate error were both reported as such, and that was
  the right call.
- The three sibling projects (`tgc`, `THGEM`, `double_THGEM`) share this project's JSON-config
  shape, CLI conventions, output layout and GUI structure on purpose. Match them rather than
  inventing a new style; `projects/double_THGEM` is the closest model.

## 9. File map

| Path | |
|---|---|
| `src/gas_study.cc` | the whole simulation (~1500 lines): config structs, JSON I/O, the collision collector, the scan loop, the zero-field validation, ROOT output |
| `gui/app.py` | PyQt5 + PyROOT GUI (~1500 lines): config panel, `SimRunner` thread, six result tabs in interactive ROOT canvases |
| `tools/verify_reconstruction.py` | independent parabola-identity check on the output file; exits 1 if the 99th-percentile direction error exceeds 1° |
| `config/default_gas_study.json` | the 4 energies × 9 fields study |
| `config/smoke_gas_study.json` | the 2 × 2 CTest version |
| `CMakeLists.txt` | build + the `smoke_gas_study` CTest target |
| `third_party/nlohmann/json.hpp` | vendored JSON |
| `README.md` | the real documentation — physics, method, every config key |
