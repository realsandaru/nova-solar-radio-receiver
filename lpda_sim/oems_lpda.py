"""Full-wave openEMS (FDTD) model of the mini-LPDA: the reference simulation for S11.

Models the real geometry: two solid square booms with the 12 mm gap, each element half on
its own boom (37.4 mm apart in z), crossbars at the tips, and a 50-ohm lumped port across
the gap at the feed point (the coax centre conductor bridging to boom B).
Round tubes are modelled as square bars of side = diameter / 1.18 (same equivalent radius).

usage examples (run inside the openEMS venv):
  python3 oems_lpda.py --view                 # build the model and open it in AppCSXCAD, no run
  python3 oems_lpda.py --res 8                # quick, coarse run (minutes) to test the setup
  python3 oems_lpda.py --res 5                # normal run
  python3 oems_lpda.py --res 4 --nf2ff        # fine run + gain/pattern at 256 MHz
  python3 oems_lpda.py --res 5 --cb-scale 1.1 # crossbars 10 % long (build-error check)
  python3 oems_lpda.py --res 5 --scale 1.02   # whole antenna 2 % oversize

Results go to out_oems/<run name>/: s11.csv, s11.png, summary.txt (+ pattern files).
"""
import argparse, os, sys, time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from CSXCAD import ContinuousStructure
from openEMS import openEMS
from lpda_geometry import *

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--res", type=float, default=5.0, help="finest cell size near the metal, mm (default 5)")
p.add_argument("--big", type=float, default=35.0, help="largest cell size in the air, mm (default 35, about 1/25 wavelength)")
p.add_argument("--margin", type=float, default=600.0, help="air space around the antenna, mm (default 600)")
p.add_argument("--scale", type=float, default=1.0, help="scale every dimension (1.02 = 2 %% oversize)")
p.add_argument("--cb-scale", type=float, default=1.0, help="scale the crossbar lengths only")
p.add_argument("--gap", type=float, default=GAP, help="boom gap, mm (default 12)")
p.add_argument("--end", type=float, default=-30.0, help="stop when the energy has decayed by this many dB (default -30)")
p.add_argument("--engine", default=None, help="openEMS engine, e.g. cpu (experimental, faster) or sse-compressed (default: openEMS picks)")
p.add_argument("--threads", type=int, default=0, help="CPU threads (0 = all)")
p.add_argument("--count", action="store_true", help="only print the mesh size and exit")
p.add_argument("--nf2ff", action="store_true", help="also compute gain and patterns at 256 MHz")
p.add_argument("--view", action="store_true", help="only build the model and open it in AppCSXCAD")
p.add_argument("--name", default=None, help="run name (default from the options)")
a = p.parse_args()

F1, F2 = 100e6, 310e6          # result band
E1, E2 = 70e6, 340e6           # excitation band (a little wider than the result band)
S = a.scale
name = a.name or f"res{a.res:g}" + (f"_s{a.scale:g}" if a.scale != 1 else "") + \
       (f"_cb{a.cb_scale:g}" if a.cb_scale != 1 else "") + (f"_gap{a.gap:g}" if a.gap != GAP else "")
sim_path = os.path.abspath(os.path.join("out_oems", name))
os.makedirs(sim_path, exist_ok=True)

# ---------------- geometry (mm) ----------------
gap = a.gap * S
w = BOOM_W * S
zc = (w + gap) / 2                      # boom centre lines at +zc (A) and -zc (B)
el = EL_DIA * S / 1.18                  # square-bar equivalents of the round tubes
cb = CB_DIA * S / 1.18
pos, half = POS * S, HALF * S
xr, xfeed = X_REAR * S, X_FEED * S
xf = xfeed + FRONT_AHEAD * S

FDTD = openEMS(EndCriteria=10 ** (a.end / 10), NrTS=400000)
FDTD.SetGaussExcite((E1 + E2) / 2, (E2 - E1) / 2)
FDTD.SetBoundaryCond(["PML_8"] * 6)
CSX = ContinuousStructure()
FDTD.SetCSX(CSX)
mesh = CSX.GetGrid()
mesh.SetDeltaUnit(1e-3)
metal = CSX.AddMetal("aluminium")
lines = {"x": [], "y": [], "z": []}
keep = {"x": [], "y": [], "z": []}      # lines that must stay exactly where they are


def edge_lines(d, lo, hi):
    """short sides: uniform lines at res; long sides: 4 lines at res spacing at each end."""
    if hi - lo < 12 * a.res:
        lines[d] += list(np.linspace(lo, hi, max(2, int(np.ceil((hi - lo) / a.res)) + 1)))
    else:
        lines[d] += list(np.linspace(lo, lo + 3 * a.res, 4)) + list(np.linspace(hi - 3 * a.res, hi, 4))


def box(p1, p2, mesh_axes="xyz"):
    """add a metal box and the mesh lines that resolve it"""
    metal.AddBox(p1, p2, priority=10)
    for i, d in enumerate("xyz"):
        if d in mesh_axes:
            lo, hi = sorted((p1[i], p2[i]))
            edge_lines(d, lo, hi)


# booms (solid: the coax inside boom A does not affect the outside fields)
for z in (zc, -zc):
    box([xr, -w / 2, z - w / 2], [xf, w / 2, z + w / 2])
# elements and crossbars
for k in range(N):
    s = side(k)
    lcb = CROSSBAR[k] * S * a.cb_scale
    for zb, sgn in ((zc, s), (-zc, -s)):            # boom-A half, then boom-B half
        tip = sgn * half[k]
        box([pos[k] - el / 2, -sgn * w / 2, zb - el / 2], [pos[k] + el / 2, tip, zb + el / 2])
        if lcb > 0:
            box([pos[k] - cb / 2, tip - cb / 2, zb - lcb / 2], [pos[k] + cb / 2, tip + cb / 2, zb + lcb / 2])
# feed: 50-ohm lumped port across the gap at the feed point (coax centre -> boom B)
pw = 4.0
port = FDTD.AddLumpedPort(1, 50, [xfeed - pw / 2, -pw / 2, -gap / 2], [xfeed + pw / 2, pw / 2, gap / 2], "z", 1.0, priority=20)
keep["x"] += [xfeed - pw / 2, xfeed + pw / 2]
keep["y"] += [-pw / 2, pw / 2]
keep["z"] += list(np.linspace(-gap / 2, gap / 2, max(3, int(np.ceil(gap / a.res)) + 1)))
keep["z"] += [gap / 2 + w, -gap / 2 - w]        # outer faces: keeps the boom size and gap exact
keep["z"] += [zc - el / 2, zc + el / 2, -zc - el / 2, -zc + el / 2]   # element bars, both booms

# air box
ext = {"x": (xr, xf), "y": (-half[0] - cb, half[0] + cb),
       "z": (-zc - max(CROSSBAR[0] * S * a.cb_scale / 2, w), zc + max(CROSSBAR[0] * S * a.cb_scale / 2, w))}
for d in "xyz":
    lo, hi = ext[d]
    lines[d] += [lo - a.margin, hi + a.margin]


def tidy(v, min_gap, fixed=()):
    """sort the lines and drop any line closer than min_gap to the previous one kept
    (avoids tiny cells, which force a tiny time step). Lines in `fixed` (port, gap)
    are always kept exactly; free lines too close to them are dropped."""
    fixed = np.unique(np.round(np.array(fixed, dtype=float), 3))
    v = np.unique(np.round(np.array(v, dtype=float), 3))
    if len(fixed):
        v = v[[np.min(abs(fixed - x)) >= min_gap for x in v]]
    out = []
    for x in np.unique(np.concatenate([v, fixed])):
        is_fixed = len(fixed) and np.min(abs(fixed - x)) < 1e-6
        if not out or x - out[-1][0] >= min_gap or is_fixed:
            if out and x - out[-1][0] < min_gap and not out[-1][1]:
                out.pop()                    # a fixed line replaces a free one too close to it
            out.append((x, bool(is_fixed)))
    return np.array([x for x, _ in out])


for d in "xyz":
    mesh.AddLine(d, tidy(lines[d], a.res / 2, keep[d]))
    mesh.SmoothMeshLines(d, a.big, 1.35)
nx, ny, nz = (len(mesh.GetLines(d)) for d in "xyz")
ncell = nx * ny * nz
print(f"[{name}] mesh {nx} x {ny} x {nz} = {ncell/1e6:.2f} M cells")
if a.count:
    sys.exit(0)

nf2ff = None
if a.nf2ff:
    # recording box halfway between the antenna and the absorbing boundary
    nb = [ext[d][0] - a.margin / 2 for d in "xyz"], [ext[d][1] + a.margin / 2 for d in "xyz"]
    nf2ff = FDTD.CreateNF2FFBox(start=nb[0], stop=nb[1], opt_resolution=[a.big] * 3)

if a.view:
    xml = os.path.join(sim_path, "model.xml")
    CSX.Write2XML(xml)
    app = os.path.expanduser("~/opt/openEMS/bin/AppCSXCAD.sh")
    print(f"model written to {xml}; opening {app} (close the window to finish)")
    os.system(f"'{app}' '{xml}'")
    sys.exit(0)

t0 = time.time()
kw = {"engine": a.engine} if a.engine else {}
FDTD.Run(sim_path, cleanup=True, numThreads=a.threads, **kw)
mins = (time.time() - t0) / 60

# ---------------- results ----------------
f = np.linspace(F1, F2, 421)
port.CalcPort(sim_path, f)
s11 = port.uf_ref / port.uf_inc
zin = port.uf_tot / port.if_tot
s11db = 20 * np.log10(np.abs(s11))
if np.median(np.abs(zin)) > 1e4 or np.median(np.abs(zin)) < 1:
    print("WARNING: the input impedance is unphysical; the port is probably not resolved by the mesh")
fm = f / 1e6
np.savetxt(os.path.join(sim_path, "s11.csv"), np.c_[fm, zin.real, zin.imag, s11db],
           delimiter=",", header="f_MHz,R_ohm,X_ohm,S11_dB", comments="")
i = np.argmin(abs(fm - F_DESIGN))
band = (fm >= BAND[0]) & (fm <= BAND[1])
summary = [f"run {name}: {ncell/1e6:.2f} M cells, {mins:.1f} min",
           f"S11 at {F_DESIGN:.0f} MHz: {s11db[i]:.1f} dB   Zin = {zin[i].real:.1f} {zin[i].imag:+.1f}j ohm",
           f"{BAND[0]:.0f}-{BAND[1]:.0f} MHz at or below -10 dB: {100*np.mean(s11db[band] <= -10):.0f} %"]
if s11db[i] <= -10:                     # continuous -10 dB band that contains 256 MHz
    lo = hi = i
    while lo > 0 and s11db[lo - 1] <= -10: lo -= 1
    while hi < len(fm) - 1 and s11db[hi + 1] <= -10: hi += 1
    summary.append(f"continuous -10 dB band containing {F_DESIGN:.0f} MHz: {fm[lo]:.1f}-{fm[hi]:.1f} MHz")
else:
    summary.append(f"{F_DESIGN:.0f} MHz is NOT below -10 dB in this run")

if nf2ff is not None:
    fd = F_DESIGN * 1e6
    th = np.arange(0, 181, 3.0)                # full sphere, so total power and directivity are right
    ph = np.arange(0, 360, 3.0)
    res = nf2ff.CalcNF2FF(sim_path, fd, th, ph, center=[(xr + xf) / 2 * 1e-3, 0, 0], read_cached=False)  # centre in metres
    Pin = 0.5 * np.real(port.uf_tot[i] * np.conj(port.if_tot[i]))
    D = res.Dmax[0]
    E = res.E_norm[0] / np.max(res.E_norm[0])
    Ddb = 10 * np.log10(D) + 20 * np.log10(E + 1e-12)          # directivity pattern [theta, phi], dBi
    t90, p0, p180 = np.argmin(abs(th - 90)), np.argmin(abs(ph - 0)), np.argmin(abs(ph - 180))
    front, back = Ddb[t90, p0], Ddb[t90, p180]                 # beam = +x (theta 90, phi 0)
    eff = res.Prad[0] / Pin
    summary.append(f"at {F_DESIGN:.0f} MHz: directivity along the beam {front:.1f} dBi "
                   f"(max {10*np.log10(D):.1f} dBi), front-to-back {front-back:.1f} dB, "
                   f"radiation efficiency {100*eff:.0f} %")
    # E-plane (x-y, elements' plane): theta = 90, all phi. H-plane (x-z): phi = 0 and 180.
    e_ang, e_cut = ph, Ddb[t90, :]
    h_ang = np.r_[90 - th, 90 + th[1:]]                        # angle from +x in the x-z plane
    h_cut = np.r_[Ddb[:, p0], Ddb[1:, p180]]
    o = np.argsort(h_ang % 360); h_ang, h_cut = h_ang[o] % 360, h_cut[o]
    np.savetxt(os.path.join(sim_path, "pattern_E_plane_256MHz.csv"), np.c_[e_ang, e_cut], delimiter=",",
               header="angle_from_beam_deg(x-y plane),D_dBi", comments="")
    np.savetxt(os.path.join(sim_path, "pattern_H_plane_256MHz.csv"), np.c_[h_ang, h_cut], delimiter=",",
               header="angle_from_beam_deg(x-z plane),D_dBi", comments="")
    fig, axs = plt.subplots(1, 2, subplot_kw=dict(projection="polar"), figsize=(9, 4.6))
    for ax, ang, cut, ttl in ((axs[0], e_ang, e_cut, "E-plane (plane of the elements)"),
                              (axs[1], h_ang, h_cut, "H-plane (plane of the crossbars)")):
        ax.plot(np.deg2rad(np.r_[ang, ang[0]]), np.maximum(np.r_[cut, cut[0]], -20)); ax.set_rlim(-20, 10)
        ax.set_theta_zero_location("N"); ax.set_title(ttl, fontsize=9)
    fig.suptitle(f"Directivity at {F_DESIGN:.0f} MHz (dBi); 0 deg = beam direction (towards element 15)")
    fig.tight_layout(); fig.savefig(os.path.join(sim_path, "pattern_256MHz.png"), dpi=150)

open(os.path.join(sim_path, "summary.txt"), "w").write("\n".join(summary) + "\n")
print("\n".join(summary))

plt.figure(figsize=(8, 4.2))
plt.plot(fm, s11db, lw=1.5, label=f"openEMS, {name}")
plt.axhline(-10, color="k", ls="--", lw=0.8)
plt.axvline(F_DESIGN, color="grey", ls=":", lw=0.8)
plt.xlabel("Frequency (MHz)"); plt.ylabel("S11 (dB)"); plt.ylim(-35, 0); plt.grid(alpha=0.3)
plt.title("Mini-LPDA S11, full-wave openEMS"); plt.legend(); plt.tight_layout()
plt.savefig(os.path.join(sim_path, "s11.png"), dpi=150)
print(f"saved {sim_path}/s11.csv and s11.png")
