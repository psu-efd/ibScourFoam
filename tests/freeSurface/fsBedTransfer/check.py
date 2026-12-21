#!/usr/bin/env python3
"""fsBedTransfer: water volume while the bed uncovers and buries cells under still water."""
import re
import sys

LOG = "log.ibScourInterFoam"
FLOAT = r"([-+0-9.eE]+)"

with open(LOG) as f:
    log = f.read()
if "End\n" not in log:
    print("FAIL: the run did not finish")
    print(log[-1500:])
    sys.exit(1)

events = re.findall(
    r"Immersed boundary: (\d+) fresh cells took .*?\((\d+) without a fluid neighbour; " + FLOAT
    + r" m3 drawn from the column above, " + FLOAT + r" m3 not found\), (\d+) buried cells moved "
    + FLOAT + r" m3 of water up, lost " + FLOAT + " m3", log)
fresh = sum(int(e[0]) for e in events)
buried = sum(int(e[4]) for e in events)
drawn = sum(float(e[2]) for e in events)
not_found = sum(float(e[3]) for e in events)
moved = sum(float(e[5]) for e in events)
lost = sum(float(e[6]) for e in events)
speed = [float(v) for v in re.findall(r"Courant Number mean: [-+0-9.eE]+ max: " + FLOAT, log)]

balance = [(float(v), float(o), float(r)) for v, o, r in re.findall(
    r"Water balance: volume " + FLOAT + r" m3, net outflow since the start " + FLOAT + r" m3, residual " + FLOAT, log)]
transfer = [float(e) for e in re.findall(r"water transfer balance: fluid cells .*? m3, error " + FLOAT + " m3", log)]
if not balance or not transfer or not speed:
    print("FAIL: no water balance, transfer or Courant number in the log")
    sys.exit(1)

v0 = balance[0][0] + balance[0][1] - balance[0][2]
residual = max(abs(r) for _, _, r in balance)/v0
error = max(abs(e) for e in transfer)/v0
above_bed = "hold water down to the bed elevation" in log
whole_cells = "hold water as whole cells (" in log    # isoAdvector needs it; also with "bedCellVolumes false"
cut_cells = "cut by the bed hold water in their fluid part" in log  # CUT=1: the bed as cut faces
cut = "fluxes of the pressure equation on cut faces" in log
alpha_max = max(float(v) for v in re.findall(r"Max\(alpha\.water\) = " + FLOAT, log))
counted = ("above the bed elevation" if above_bed else "in the fluid part of the cut cells" if cut_cells
           else "in whole cells")
print(f"water volume counted {counted}: initial {v0:.8e} m3, last {balance[-1][0]:.8e} m3")
print(f"largest residual of the water balance over {len(balance)} steps {residual:.2e} of the volume; "
      f"largest error of a transfer {error:.2e}")
print(f"re-classification steps {len(events)}: {fresh} fresh cells ({drawn:.3e} m3 drawn from the columns, "
      f"{not_found:.3e} m3 not found), {buried} buried cells ({moved:.3e} m3 moved up, {lost:.3e} m3 lost)")
print(f"largest Courant number of the run {max(speed):.3f}; largest volume fraction {alpha_max:.8f}")
# the released v2.0.0 changes the volume by the water of every cell that changes between solid and fluid
# (6.7e-3 of the volume in this case)
# with cut faces the flux projected after cells change must be divergence-free in the cut cells: the mask of
# v2.0.1, which multiplies by the open fraction again, lets the volume fraction rise to 1.007 in this case
# (1.003 with the cut cells counted as whole cells, "bedCellVolumes false")
# a run with cut faces must count the fluid part of the cut cells, unless whole cells were asked for
asked_whole = '("bedCellVolumes false")' in log or '("isoAdvector")' in log
counted_as_asked = (cut_cells or (whole_cells and asked_whole)) if cut else (above_bed or whole_cells)
ok = (counted_as_asked and (not cut or alpha_max < 1 + 1e-6) and residual < 1e-9 and error < 1e-12 and not_found < 1e-12 and lost < 1e-12 and fresh > 10 and buried > 4
      and drawn > 0 and moved > 0)
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
