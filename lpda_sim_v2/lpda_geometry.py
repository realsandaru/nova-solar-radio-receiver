"""Final mini-LPDA geometry (SPECTRA 2026). All lengths in millimetres.

Axes used by both models:
  x  along the booms, towards the front (beam direction); x = 0 at element 1
  y  along the elements; +y = LEFT (standing at the rear, facing the front)
  z  boom-stacking direction; boom A (carries the coax) on +z
"""
import numpy as np

N = 15
HALF = np.array([485.0, 426.8, 375.6, 330.5, 290.9, 255.9, 225.2, 198.2,
                 174.4, 153.5, 135.1, 118.9, 104.6, 92.0, 81.0])   # boom centre line -> tip
CROSSBAR = np.array([522, 404, 320, 248, 192, 149, 115, 89, 69, 53,
                     0, 0, 0, 0, 0], dtype=float)                  # total length, 0 = none
POS = np.array([0, 140, 262, 369, 462, 544, 615, 678, 733, 781,
                822, 859, 891, 919, 944], dtype=float)             # element x positions

EL_DIA = 12.7          # element tube outside diameter
CB_DIA = 6.35          # crossbar outside diameter
BOOM_W = 25.4          # square boom side
GAP = 12.0             # air gap between the booms' inner faces
REAR = 20.0            # boom extends this far behind element 1 (open end)
FEED_AHEAD = 23.0      # feed point ahead of element 15
FRONT_AHEAD = 12.0     # boom extends this far ahead of the feed point

ZC = (BOOM_W + GAP) / 2            # boom centre lines at z = +ZC (A) and -ZC (B)
X_FEED = POS[-1] + FEED_AHEAD      # 967
X_REAR = -REAR                     # -20
X_FRONT = X_FEED + FRONT_AHEAD     # 979

F_DESIGN = 256.0                   # MHz
BAND = (108.0, 300.0)              # MHz


def side(k):
    """+1 if element k's boom-A half points LEFT (+y), -1 if RIGHT. k = 0..14."""
    return 1 if k % 2 == 0 else -1


if __name__ == "__main__":
    print("el  x     A-half tip y   crossbar")
    for k in range(N):
        print(f"{k+1:2d} {POS[k]:5.0f}  {side(k)*HALF[k]:+8.1f}      {CROSSBAR[k]:5.0f}")
    print(f"boom {X_REAR:.0f} .. {X_FRONT:.0f} mm ({X_FRONT - X_REAR:.0f} mm), feed at x = {X_FEED:.0f} mm")
