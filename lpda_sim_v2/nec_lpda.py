"""Quick-look NEC-2 model of the mini-LPDA (runs in seconds with nec2c).

What it models: every element as a thin wire (both halves in one plane), the crossbars as
wires at the tips, and the twin booms as an ideal CROSSED transmission line (Z0 = 91 ohm
for the 12 mm gap) joining the element centres. The feed is a source on a dummy wire,
joined to element 15 by a 23 mm line.

What it does NOT model: the real square booms, the 37 mm offset between the two halves of
each element, and the feed strap. For this antenna those details matter, so NEC is only
a quick, approximate check. openEMS (oems_lpda.py) is the reference for S11.

usage:  python3 nec_lpda.py            -> writes out_nec/, prints S11 and gain, saves plots
"""
import os, re, subprocess, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from lpda_geometry import *

Z0_BOOM = 91.0      # boom-pair characteristic impedance (ohm), 12 mm gap
Z_REF = 50.0        # reference impedance for S11
SEG = 25.0          # target segment length (mm)
F1, F2, DF = 100.0, 310.0, 1.0
OUT = "out_nec"


def odd(n):
    n = max(1, int(np.ceil(n)))
    return n if n % 2 == 1 else n + 1


def write_deck(path):
    L = ["CM mini-LPDA, 15 elements, top-loaded, twin-boom feed modelled as crossed TL",
         "CM units: geometry in mm, scaled to metres by the GS card", "CE"]
    tag, centre = 0, []
    r_el, r_cb = EL_DIA / 2, CB_DIA / 2
    for k in range(N):
        a, x = HALF[k], POS[k]
        tag += 1
        ns = odd(2 * a / SEG)
        L.append(f"GW {tag} {ns} {x:.2f} {-a:.2f} 0 {x:.2f} {a:.2f} 0 {r_el:.3f}")
        centre.append((tag, (ns + 1) // 2))
        if CROSSBAR[k] > 0:
            h = CROSSBAR[k] / 2
            nc = max(1, int(np.ceil(h / SEG)))
            for y in (-a, a):
                for zs in (1, -1):
                    tag += 1
                    L.append(f"GW {tag} {nc} {x:.2f} {y:.2f} 0 {x:.2f} {y:.2f} {zs*h:.2f} {r_cb:.3f}")
    feed_tag = 99
    L.append(f"GW {feed_tag} 1 -3000 -6 0 -3000 6 0 1.0")   # dummy source wire, 3 m behind (connected only by the TL card)
    L += ["GS 0 0 0.001", "GE 0", "EK"]
    for k in range(N - 1):                                    # crossed boom line between elements
        t1, s1 = centre[k]; t2, s2 = centre[k + 1]
        L.append(f"TL {t1} {s1} {t2} {s2} {-Z0_BOOM:.1f} {(POS[k+1]-POS[k])/1000:.4f} 0 0 0 0")
    t15, s15 = centre[-1]
    L.append(f"TL {feed_tag} 1 {t15} {s15} {Z0_BOOM:.1f} {FEED_AHEAD/1000:.4f} 0 0 0 0")
    L.append(f"EX 0 {feed_tag} 1 0 1 0")
    L.append("PT -1 0 0 0")                                  # do not print currents
    nf = int(round((F2 - F1) / DF)) + 1
    L.append(f"FR 0 {nf} 0 0 {F1} {DF}")
    L.append("XQ")
    # gain along the beam (+x: theta = 90, phi = 0) from 110 to 310 MHz
    L.append("FR 0 21 0 0 110 10")
    L.append("RP 0 1 1 1000 90 0 0 0")
    L.append("EN")
    open(path, "w").write("\n".join(L) + "\n")


def parse(out_path):
    txt = open(out_path).read()
    freqs = [float(m) for m in re.findall(r"FREQUENCY\s*[=:]\s*([0-9.E+-]+)\s*MHZ", txt, re.I)]
    zin = []
    for blk in re.split(r"-+ ANTENNA INPUT PARAMETERS -+", txt)[1:]:
        for line in blk.splitlines():
            p = line.split()
            if len(p) >= 10 and p[0] == "99":
                zin.append(complex(float(p[6]), float(p[7])))
                break
    gains = []
    for blk in re.split(r"-+ RADIATION PATTERNS -+", txt)[1:]:
        for line in blk.splitlines():
            p = line.split()
            if len(p) >= 7 and re.match(r"^-?\d+\.\d+$", p[0]) and abs(float(p[0]) - 90) < 1e-3:
                gains.append(float(p[4]))
                break
    nf = int(round((F2 - F1) / DF)) + 1          # first FR sweep = the S11 sweep
    return np.array(freqs[:nf]), np.array(zin[:nf]), np.array(gains)


def main():
    os.makedirs(OUT, exist_ok=True)
    deck, out = f"{OUT}/lpda.nec", f"{OUT}/lpda.out"
    write_deck(deck)
    r = subprocess.run(["nec2c", "-i", deck, "-o", out], capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit("nec2c failed:\n" + r.stdout + r.stderr)
    f, z, g = parse(out)
    s11 = 20 * np.log10(np.abs((z - Z_REF) / (z + Z_REF)))
    np.savetxt(f"{OUT}/s11_nec.csv", np.c_[f, z.real, z.imag, s11], delimiter=",",
               header="f_MHz,R_ohm,X_ohm,S11_dB", comments="")
    i = np.argmin(abs(f - F_DESIGN))
    band = (f >= BAND[0]) & (f <= BAND[1])
    print(f"NEC-2: {len(f)} frequencies, {f[0]:.0f}-{f[-1]:.0f} MHz")
    print(f"  at {F_DESIGN:.0f} MHz: Zin = {z[i].real:.1f} {z[i].imag:+.1f}j ohm, S11 = {s11[i]:.1f} dB")
    print(f"  {BAND[0]:.0f}-{BAND[1]:.0f} MHz below -10 dB: {100*np.mean(s11[band] <= -10):.0f} %")
    if len(g):
        fg = np.linspace(110, 310, 21)[:len(g)]
        print("  gain along the beam (dBi):")
        items = [f"{a:.0f} MHz {b:4.1f}" for a, b in zip(fg, g)]
        for r in range(0, len(items), 5):
            print("    " + "   ".join(items[r:r + 5]))
    plt.figure(figsize=(8, 4.2))
    plt.plot(f, s11, lw=1.5, label="NEC-2 (approximate)")
    plt.axhline(-10, color="k", ls="--", lw=0.8); plt.axvline(F_DESIGN, color="grey", ls=":", lw=0.8)
    plt.xlabel("Frequency (MHz)"); plt.ylabel("S11 (dB)"); plt.ylim(-35, 0); plt.grid(alpha=0.3)
    plt.title("Mini-LPDA S11, NEC-2 quick model"); plt.legend(); plt.tight_layout()
    plt.savefig(f"{OUT}/s11_nec.png", dpi=150)
    print(f"  saved {OUT}/s11_nec.csv and {OUT}/s11_nec.png")
    print(f"  NEC input deck: {deck} (open it in xnec2c to view)")


if __name__ == "__main__":
    main()
