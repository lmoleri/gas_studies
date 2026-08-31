"""Independently verify the reconstructed pre-collision direction.

Usage:  python3 tools/verify_reconstruction.py results/<run>/gas_study.root
Exit status 0 on pass, 1 on fail.

Between two consecutive collisions the trajectory is a parabola under a constant
acceleration, so exactly

    v_end = 2 * dr/dt - v_start

That identity uses only recorded quantities: the collision positions and times,
and the velocity leaving the previous collision (its energy and its outgoing
direction).  Comparing it against what the binary reconstructed from Garfield's
equation of motion checks the reconstruction, the recorded geometry and the
energy bookkeeping all at once -- and it is independent of the reconstruction
formula itself.

This is what caught `enable_rkn_steps: true` being left on in the shipped
configs: with RKN, Garfield integrates the flight numerically with an adaptive
integer number of sub-steps rather than using its closed-form step, so the
reconstruction — which reproduces the closed form — disagreed by up to a few
degrees at 50 kV/cm.  With RKN off the two agree to machine precision.
"""
import sys
import numpy as np
import uproot

SPEED_OF_LIGHT = 29.9792458      # cm/ns   (Garfield's own units)
ELECTRON_MASS = 0.510998910e6    # eV

def speed(e):                     # cm/ns
    return SPEED_OF_LIGHT * np.sqrt(2.0 * np.maximum(e, 0.0) / ELECTRON_MASS)

path = sys.argv[1]
t = uproot.open(path)["collisions"].arrays(library="np")

um2cm = 1e-4
# Consecutive collisions of the same primary at the same scan point.
same = ((t["point"][1:] == t["point"][:-1]) &
        (t["primary"][1:] == t["primary"][:-1]) &
        (t["icoll"][1:] == t["icoll"][:-1] + 1))
i = np.nonzero(same)[0]          # previous collision index
j = i + 1                        # the collision under test
print(f"consecutive collision pairs: {len(i)}")

dt = t["t_ns"][j] - t["t_ns"][i]
dr = np.stack([(t[f"{a}_um"][j] - t[f"{a}_um"][i]) * um2cm for a in "xyz"])
ok = dt > 0
i, j, dt, dr = i[ok], j[ok], dt[ok], dr[:, ok]

v_start = speed(t["e_after_eV"][i]) * np.stack(
    [t["dx_out"][i], t["dy_out"][i], t["dz_out"][i]])
v_end_expected = 2.0 * dr / dt - v_start          # the parabola identity
v_end_recorded = speed(t["e_before_eV"][j]) * np.stack(
    [t["dx_in"][j], t["dy_in"][j], t["dz_in"][j]])

n_exp = v_end_expected / np.linalg.norm(v_end_expected, axis=0)
n_rec = v_end_recorded / np.linalg.norm(v_end_recorded, axis=0)
cos = np.clip((n_exp * n_rec).sum(axis=0), -1, 1)
ang = np.degrees(np.arccos(cos))

mag_exp = np.linalg.norm(v_end_expected, axis=0)
mag_rec = np.linalg.norm(v_end_recorded, axis=0)
rel = np.abs(mag_rec - mag_exp) / mag_exp

print(f"direction: median {np.median(ang):.3e} deg, 99th pct {np.percentile(ang, 99):.3e} deg, "
      f"max {ang.max():.3e} deg")
print(f"speed    : median {np.median(rel):.3e},    99th pct {np.percentile(rel, 99):.3e},    "
      f"max {rel.max():.3e}")

# Per field, so a high-field failure cannot hide in a low-field average.
print("\n  field [kV/cm]   pairs   median angle [deg]   99th pct [deg]")
for f in np.unique(t["field_kvcm"][j]):
    m = t["field_kvcm"][j] == f
    print(f"  {f:>10g}   {m.sum():>7d}   {np.median(ang[m]):>18.2e}   {np.percentile(ang[m], 99):>14.2e}")

bad = np.percentile(ang, 99) > 1.0
print("\nVERDICT:", "FAIL - reconstruction disagrees with the trajectory" if bad
      else "PASS - reconstruction matches the parabolic trajectory")
sys.exit(1 if bad else 0)
