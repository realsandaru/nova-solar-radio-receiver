"""Plot several S11 results on one graph: simulation CSVs and nanoVNA Touchstone (.s1p) files.

usage:
  python3 compare.py out_oems/res5/s11.csv out_oems/res4/s11.csv out_nec/s11_nec.csv
  python3 compare.py out_oems/res5/s11.csv measured.s1p -o compare.png
"""
import argparse, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_csv(path):
    d = np.genfromtxt(path, delimiter=",", names=True)
    return d["f_MHz"], d["S11_dB"]


def read_s1p(path):
    unit, fmt, f, s = 1e9, "MA", [], []
    scale = {"HZ": 1, "KHZ": 1e3, "MHZ": 1e6, "GHZ": 1e9}
    for line in open(path):
        line = line.split("!")[0].strip()
        if not line:
            continue
        if line.startswith("#"):
            t = line[1:].upper().split()
            for x in t:
                if x in scale: unit = scale[x]
                if x in ("RI", "MA", "DB"): fmt = x
            continue
        v = [float(x) for x in line.split()[:3]]
        f.append(v[0] * unit / 1e6)
        if fmt == "RI":
            s.append(20 * np.log10(abs(complex(v[1], v[2]))))
        elif fmt == "MA":
            s.append(20 * np.log10(v[1]))
        else:
            s.append(v[1])
    return np.array(f), np.array(s)


p = argparse.ArgumentParser()
p.add_argument("files", nargs="+")
p.add_argument("-o", "--out", default="compare.png")
a = p.parse_args()
plt.figure(figsize=(9, 4.6))
for path in a.files:
    f, s = read_s1p(path) if path.lower().endswith(".s1p") else read_csv(path)
    i = np.argmin(abs(f - 256))
    lab = f"{path}  ({s[i]:.1f} dB at 256 MHz)"
    plt.plot(f, s, lw=1.4, label=lab)
    print(lab)
plt.axhline(-10, color="k", ls="--", lw=0.8)
plt.axvline(256, color="grey", ls=":", lw=0.8)
plt.xlabel("Frequency (MHz)"); plt.ylabel("S11 (dB)"); plt.ylim(-40, 0); plt.grid(alpha=0.3)
plt.legend(fontsize=8); plt.title("Mini-LPDA S11 comparison"); plt.tight_layout()
plt.savefig(a.out, dpi=150)
print("saved", a.out)
