# gas_studies — where does an electron have its first collision?

A [Garfield++](https://garfieldpp.web.cern.ch/) study of **single-electron kinematics in a gas**,
rather than of a detector. An electron is born in Ar:CO₂ 93:7 at 1 bar with a known kinetic energy
and an isotropic direction, in a uniform electric field. The project answers three questions:

1. **How far does it travel before its first collision?**
2. **What energy does it have when it gets there?**
3. **Which way does it go afterwards?**

The project ships a C++ simulation binary and a PyQt5 desktop GUI that share one JSON configuration
schema — the same shape as its siblings [tgc-garfield](https://github.com/lmoleri/tgc-garfield),
[THGEM-garfield](https://github.com/lmoleri/THGEM-garfield) and
[double-THGEM](https://github.com/lmoleri/double-THGEM), and the nanoscale `parallel_plate` scan in
the same workspace.

> **Status:** verified end to end — the build, the CTest smoke run, the zero-field mean-free-path
> validation, the full 36-point default scan, and every GUI tab against real output.

> **Picking this up fresh?** [HANDOFF.md](HANDOFF.md) has the environment, the repository
> layout, the Garfield++ API facts verified against source, and the traps already hit.

---

## The default study

| | |
|---|---|
| Gas | Ar 93 % : CO₂ 7 %, 293.15 K, **750.06 Torr = 1 bar** (not 760 Torr = 1 atm) |
| Launch energies | 0.5, 1, 2, 3 eV |
| Emission | isotropic (4π); `forward_hemisphere` and `along_field` also available |
| Fields | 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50 kV/cm |
| Statistics | 20 000 electrons per (energy, field) point, 5 collisions recorded each |
| Reference thickness | 100 nm |

The gas is **unbounded**: every electron is tracked until it really collides, however far that takes,
so the distributions are the full untruncated ones. The 100 nm appears as
`analysis.reference_thickness_nm` — a marker line on the distance plot and a *fraction of electrons
whose first collision happens within 100 nm* column in the summary.

## What the answers look like

At these energies the mean free path in Ar:CO₂ 93:7 at 1 bar runs from **3.4 µm at 0.5 eV** down to
**0.75 µm at 3 eV** — so a 100 nm layer is a small fraction of one mean free path, and only a few
per cent of electrons collide inside it.

**The field matters, a lot.** Over one mean free path 50 kV/cm adds ~10 eV, which is comparable to
or larger than the launch energy. So the electron is accelerating hard during its free flight, the
cross section grows with energy over this range, and it therefore collides **sooner** than a
fixed-energy electron would. Measured, for a 1 eV electron:

| E₀ | field | ⟨r_first⟩ | ⟨r_first⟩ / λ(E₀) | ⟨E_first⟩ | collide within 100 nm |
|---|---|---|---|---|---|
| 0.5 eV | 0.1 kV/cm | 3.46 µm | 1.00 | 0.50 eV | 2.7 % |
| 0.5 eV | 50 kV/cm | 0.82 µm | **0.24** | 3.99 eV | 3.3 % |
| 1 eV | 0.1 kV/cm | 2.26 µm | 1.00 | 1.00 eV | 4.5 % |
| 1 eV | 50 kV/cm | 0.80 µm | **0.35** | 3.88 eV | 4.2 % |
| 3 eV | 0.1 kV/cm | 0.77 µm | 1.01 | 3.00 eV | 11.9 % |
| 3 eV | 50 kV/cm | 0.61 µm | **0.81** | 4.02 eV | 12.4 % |

That ratio is the "field pull-in" panel in the GUI's scan summary. Three things fall out of it:

- The pull-in is **strongest for the lowest launch energy** — a 0.5 eV electron has the longest mean
  free path, so the field has the most room to work on it before it collides.
- ⟨E_first⟩ converges to **~4 eV at 50 kV/cm whatever the launch energy**: by then the field, not the
  starting condition, sets the energy at the first collision.
- The **fraction colliding within 100 nm is essentially field-independent** (it varies by <0.5
  percentage points across the whole 0.1–50 kV/cm range, while the mean distance moves by 4×). 100 nm
  is short enough that the field has not done anything yet — what fixes it is the launch energy
  alone, through the cross section.

**The direction after a collision is close to isotropic.** cos θ_z (against the field axis) is flat
with a small forward tilt that grows with the field; the scattering angle χ peaks near 90°, which is
just the sin χ phase-space factor over a near-isotropic angular distribution.

---

## How it works, and how it differs from the sibling projects

- **No gas table.** Microscopic tracking needs only the collision-rate tables, and
  `MediumMagboltz::Initialise()` builds those straight from the Magboltz cross-section database.
  The multi-hour `GenerateGasTable()` the THGEM projects need — for drift velocity, Townsend and
  diffusion tables — is never called. A full 36-point scan takes minutes.
- **No field solve.** The field is a uniform `ComponentConstant` along z. No neBEM, no
  `field_cache/`, no `ComponentGrid` sampling.
- **The observable is the collision.** Everything comes from
  `AvalancheMicroscopic::SetUserHandleCollision`, which Garfield calls only for *real* collisions —
  the null-collision `continue` sits above the call site, so no filtering is needed.
- **No ionisation cascade.** Argon's threshold is 15.8 eV and the launch energies are ≤ 3 eV, so the
  binary uses `DriftElectron` (no secondaries), not `AvalancheElectron`. Ionising collisions are
  still *recorded* with their type when a strong field carries the electron over threshold between
  collisions.

### Two subtleties worth knowing

**The handle does not give you the pre-collision direction.** It reports `(dx0,dy0,dz0)` = the
direction at the **start of the free flight**. At 50 kV/cm that is a >10 eV-ago direction, so it is
not a usable stand-in. The binary reconstructs the true pre-collision direction with Garfield's own
equation of motion:

```math
\hat{k}_\text{in} \;\propto\; \hat{k}_\text{start}\sqrt{\frac{E_\text{start}}{E_\text{before}}}
\;+\; \vec{E}_\text{internal}\,\frac{c\,\sqrt{2/m_e}\;\Delta t}{2\sqrt{E_\text{before}}}
```

with `E_start` the energy the electron left the previous collision with and `Δt` the time since it.
The field is uniform and there is no magnetic field, so this is exact, not an approximation.
`(dx1,dy1,dz1)` — the direction **after** the collision — *is* handed over directly, as a unit
vector. (In Garfield's semiconductor transport path these are momenta instead; in a gas they are
unit vectors.)

**The electron charge is negative.** To push electrons toward `+z` the component field is set to
`Ez = −|E|`.

### Two caps, both auto-sized

Both are derived at startup from `gas.GetElectronCollisionRate(E₀)`, and both are overridable:

- **Tracking box** — `ComponentConstant::SetArea(±L)`, `L = box_mfp_factor × λ(E₀)` (default 25).
  It exists only to bound the tracking; at 25 λ, leaving before the first collision is an e⁻²⁵
  event. Accelerating electrons collide *sooner* than λ(E₀) suggests, so this is conservative at
  every field. The `left the box` count in the log is the check that it was big enough.
- **Time window** — `SetTimeWindow(0, t_max)` with
  `t_max = collisions_per_electron × safety / rate(E₀)`. This is what actually stops the track;
  without it a low-field electron random-walks inside the box for ~(box/λ)² collisions. It bounds
  the *collision count*, not the first collision — the log reports both so you can see that.
  `safety` defaults to 1.5, which reaches the requested collision count ~93 % of the time; the
  `n_coll_mean` column tells you how much was actually simulated.

### The self-check that matters

At exactly zero field the electron's energy is constant until it collides, so the distance to the
first collision is exactly exponential with mean `λ = v(E₀) / rate(E₀)`. The binary runs a dedicated
**zero-field validation pass** before the scan and checks that ⟨r_first⟩ reproduces λ. It is the one
comparison that validates the collision handle, the geometry, the unit conversions and the tracking
together — and the only place the comparison is meaningful, since inside the scan the field is
*supposed* to pull the first collision in.

Measured agreement is **0.5–1.1 %**. The residual is not physics: λ is computed by interpolating the
same rate table the tracker samples, and that table's energy grid spacing is set by
`gas.max_electron_energy_eV`. Tightening the ceiling from 200 eV to 60 eV halved the residual — which
is why 60 eV is the default. It is *not* a speed knob: the null-collision rate is set by a low-energy
CO₂ resonance, not by the ceiling.

The tolerance is judged against whichever band is wider, the configured percentage or 3× this
sample's statistical error — a flat percentage alone is meaningless when the SEM is already ~2 %.

---

## Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DVDT_INCLUDE_DIR=/Users/luca/miniforge3/include \
  -DVDT_LIBRARY=/Users/luca/miniforge3/lib/libvdt.dylib \
  -DCMAKE_PREFIX_PATH="/Users/luca/Documents/software/Garfield++/local/garfield;/Users/luca/miniforge3"
```

```bash
cmake --build build -j4
```

The explicit `VDT_*` and `CMAKE_PREFIX_PATH` arguments are needed because ROOT's `FindVdt.cmake`
does not locate Vdt on its own in this workspace, and sourcing `setupGarfield.sh` does not propagate
its environment to cmake. Outside this workspace, `GARFIELD_INSTALL` or `CMAKE_PREFIX_PATH` pointing
at any Garfield++ install is enough.

Smoke test (a 2 × 2 scan, ~3 s):

```bash
ctest --test-dir build --output-on-failure
```

## Run

```bash
GARFIELD_INSTALL=../../local/garfield ./build/gas_study --config config/default_gas_study.json
```

```
  --config <path>        JSON config file (default: config/default_gas_study.json)
  --out    <dir>         Output directory (default: results)
  --run-name <name>      Subdirectory name under --out (default: auto)
  --dump-cross-sections  Write the collision rate / mean free path / cross section
                         vs energy for the mixture, then exit.
  --help
```

Exit codes: `0` clean, `2` the run completed and wrote everything but a self-check flagged something,
anything else a real error. The GUI distinguishes these.

## GUI

```bash
python3 gui/app.py
```

Left: every knob in the schema, with a log-scan generator for the field list and "auto" checkboxes
for the derived quantities. Right, in interactive ROOT canvases:

| Tab | Shows |
|---|---|
| **Log** | the binary's stdout, streamed live |
| **First collision** | distance and energy distributions, overlaid across a scan axis, with the reference-thickness marker |
| **Directions** | cos θ_z and scattering angle after the collision, the energy after it, and the launch direction as an isotropy check |
| **Scan summary** | six summary quantities vs field, one curve per launch energy |
| **Table** | `summary.csv`, with CSV export |
| **Cross sections** | collision rate, mean free path and σ vs energy for the configured gas |

Both plot tabs overlay either *fields at a fixed launch energy* or *launch energies at a fixed
field*. Every scan point shares one set of histogram axes — resolved once for the whole run — so the
curves are directly comparable; overlaying histograms with different ranges silently clips them.

## Output

`results/<run>/`

- **`gas_study.root`**
  - `collisions` — one entry per recorded collision: position, time, path length, energy before and
    after, collision type and level, the reconstructed pre-collision direction, the post-collision
    direction, cos θ_z and the scattering angle.
  - `primaries` — one entry per launched electron: launch direction, collision count, first-collision
    distance / energy / time, endpoint status.
  - `points` — one entry per scan point, every summary number.
  - `point_NN__E<e>eV__F<f>kVcm/` — 14 ready-made `TH1D`s per scan point.
- **`summary.csv`** — one row per scan point.
- **`run_config.json`** — the resolved configuration echoed back.

Lengths are **micrometres**, times nanoseconds, energies eV, angles degrees throughout the output.
Internally the code works in Garfield's own cm / ns / eV.

## Verifying the reconstruction

Between two consecutive collisions the trajectory is a parabola under a constant acceleration, so
exactly

```math
\vec{v}_\text{end} \;=\; 2\,\frac{\Delta \vec r}{\Delta t} \;-\; \vec v_\text{start}
```

That identity uses only recorded quantities — the collision positions and times, and the velocity
leaving the previous collision — and is completely independent of the reconstruction formula. So it
is a real check on it:

```bash
python3 tools/verify_reconstruction.py results/<run>/gas_study.root
```

With the shipped configuration it agrees to machine precision (max direction error 1.7 × 10⁻⁶
degrees, speed error 2 × 10⁻¹¹ relative, at both 1 and 50 kV/cm).

This check is what caught `enable_rkn_steps` being left on: with RKN, Garfield integrates the flight
numerically over an adaptive *integer* number of sub-steps instead of using its closed-form step, and
the reconstruction disagreed by up to a few degrees at 50 kV/cm — with the tell-tale quantised ratios
2/3, 5/6, 8/9 that gave the sub-step count away. Nothing in the first-collision distributions looked
wrong; only this identity showed it.

## Runtime

A full 36-point default scan takes **about 20 seconds**. The cost is dominated by the *lowest* launch
energy, and the reason is Garfield's null-collision method: the free-flight time is drawn from the
**maximum** collision rate over the whole energy grid, and everything above the real rate at the
current energy is rejected as a null collision. That maximum sits at 16 eV (13 072 ns⁻¹), so

| launch energy | real rate | wasted null steps per real collision |
|---|---|---|
| 0.5 eV | 121 ns⁻¹ | 108 × |
| 1 eV | 263 ns⁻¹ | 50 × |
| 2 eV | 694 ns⁻¹ | 19 × |
| 3 eV | 1351 ns⁻¹ | 10 × |

Lowering `max_electron_energy_eV` does not help: 16 eV is inside the range a 50 kV/cm electron
actually reaches, and Garfield would raise the ceiling back.

Cost scales as `n_primaries × collisions_per_electron × time_window_safety / rate(E₀)`. The defaults
give a 0.7 % statistical error on ⟨r_first⟩, which is far finer than the physics differences being
measured; raise `n_primaries` to 100 000 for ~0.3 % at ~5× the runtime.

`collisions_per_electron` caps what is *recorded*; the time window, sized from the collision rate at
the **launch** energy, decides what is *simulated*. At a high field the electron heats up and starts
colliding far more often than that estimate assumed, so `n_coll_mean` in the summary runs well above
the requested count (354 against a requested 5 at 0.5 eV / 50 kV/cm). That is wasted work, not a
wrong result — and the window cannot simply be shortened, because the first collision of a cold
electron genuinely takes ~1/rate(E₀) to happen.

## Configuration

`config/default_gas_study.json` is the study above; `config/smoke_gas_study.json` is the CTest
version. `0.0` means "auto" for every derived quantity (box size, time window, histogram range).

| Section | Key | Meaning |
|---|---|---|
| `gas` | `gas1`, `gas1_fraction_pct`, `gas2` | mixture (the second fraction is the remainder) |
| | `pressure_Torr`, `temperature_K` | 750.06 Torr = 1 bar |
| | `enable_thermal_motion` | thermal velocity of the target molecules |
| | `max_electron_energy_eV` | collision-rate table ceiling — sets the energy grid, see above |
| `source` | `initial_energies_eV` | scan axis 1 |
| | `emission` | `isotropic` \| `forward_hemisphere` \| `along_field` |
| `scan` | `field_kv_per_cm` | scan axis 2 |
| `volume` | `box_half_size_um`, `box_mfp_factor`, `box_min_half_size_um` | the tracking box |
| `simulation` | `n_primaries`, `collisions_per_electron` | statistics — see [Runtime](#runtime) |
| | `time_window_ns`, `time_window_safety` | the hard stop |
| | `enable_rkn_steps` | **leave off.** With a uniform field and no magnetic field Garfield's closed-form parabolic step is already exact, so RKN only costs time — and it invalidates the pre-collision direction reconstruction (see below). The binary warns if you turn it on |
| | `random_seed` | seeds **both** ROOT's `gRandom` and Garfield's own engine — `AvalancheMicroscopic` does not draw from `gRandom` |
| `analysis` | `reference_thickness_nm` | the 100 nm marker and summary column |
| | `validate_mean_free_path`, `validation_primaries`, `validation_tolerance_pct` | the zero-field check |
