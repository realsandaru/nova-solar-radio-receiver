
# As-built LPDA and interactive radiation patterns

Use `nova_patterns.py` and `nova_final/` for the updated design. The original scripts and outputs in this folder are retained for comparison and use the earlier geometry.

Run from `lpda_sim_v2` with the openEMS and CSXCAD Python bindings active.

```bash
python -m pip install numpy matplotlib plotly
python nova_patterns.py --coax --count
python nova_patterns.py --coax --engine cpu --out nova_local
```

Download [the offline 3D viewer](nova_final/NOVA_openEMS.html) and open it in a WebGL browser. The [S11 plot](nova_final/s11.png), [impedance data](nova_final/s11.csv) and [spherical gain arrays](nova_final/sphere.npz) accompany the seven E/H cuts. The NPZ stores f_MHz and gain_dBi in frequency, theta, phi order at 2° spacing. Theta starts at +z, phi at +x toward +y.

The model uses PEC equivalents, an 8 mm boom gap, a 68 Ω rear load and a 50 Ω port at x = 967 mm. The optional shield runs from x = 935 to 955 mm at y = −3 mm. The hole and separate braid lug are mechanical references.

The reported simulation reached −30.14 dB after 33,408 steps. Worst sampled S11 was −13.98 dB at 167.5 MHz over 108–300 MHz. At 256 MHz, S11 was −18.59 dB and input impedance was 63.275 + j1.134 Ω. At 300 MHz the +x realized gain was 6.30 dBi and the front-to-back ratio was 13.11 dB.

---

## Earlier model and instructions

# Mini-LPDA simulation scripts

Tested on Ubuntu 24.04 with openEMS-Project commit f1d021d and nec2c 1.3.1.
The full step-by-step explanation is in the PDF guide; this file is the command list.

## Files

| File | What it does |
|---|---|
| `lpda_geometry.py` | The final antenna dimensions (mm), shared by both models |
| `nec_lpda.py` | Quick NEC-2 model (nec2c), seconds to run, approximate |
| `oems_lpda.py` | Full-wave openEMS model, the reference for S11 |
| `compare.py` | Plot several S11 results (CSV or nanoVNA .s1p) on one graph |

## 1. Install (once)

```bash
sudo apt update
sudo apt install --no-install-recommends build-essential cmake git \
  libhdf5-dev libvtk9-dev libvtk9-qt-dev libboost-all-dev libcgal-dev \
  libtinyxml-dev qtbase5-dev python3-venv python3-dev nec2c xnec2c

mkdir -p ~/src && cd ~/src
git clone --recursive https://github.com/thliebig/openEMS-Project.git
cd openEMS-Project
git checkout f1d021d
git submodule update --init --recursive
./update_openEMS.sh ~/opt/openEMS --python

source ~/opt/openEMS/venv/bin/activate
pip install matplotlib
python -c "import CSXCAD, openEMS; print('openEMS OK')"
```

## 2. Every new terminal

```bash
source ~/opt/openEMS/venv/bin/activate
cd ~/spectra/lpda_sim
```

## 3. Run

```bash
python nec_lpda.py                          # NEC-2 quick look (about 30 s)
python oems_lpda.py --view                  # check the 3-D model in AppCSXCAD
python oems_lpda.py --res 5 --count         # mesh size only
python oems_lpda.py --res 8                 # coarse full-wave test run
python oems_lpda.py --res 5 --engine cpu    # main full-wave run
python oems_lpda.py --res 4 --engine cpu    # finer run, to check convergence
python oems_lpda.py --res 5 --engine cpu --nf2ff          # + gain and patterns at 256 MHz
python oems_lpda.py --res 5 --engine cpu --cb-scale 1.1   # crossbars 10 % long
python oems_lpda.py --res 5 --engine cpu --scale 1.02     # whole antenna 2 % oversize
python compare.py out_oems/res5/s11.csv out_oems/res4/s11.csv out_nec/s11_nec.csv
```

If `--engine cpu` gives an error, leave it out (openEMS then uses its standard engine, about 2x slower).
