#!/usr/bin/env python3
"""fsLakeShore: spurious velocity history and the water in the fluid cells."""
import re
import sys

import numpy as np

# m/s; found 3e-11 with MULES and 3e-9 with isoAdvector (growing: 9e-8 at 4 s)
U_MAX = 1e-6
VOLUME_TOL = 1e-8

with open("log.ibScourInterFoam") as f:
    log = f.read()
if "End\n" not in log:
    print("FAIL: the run did not finish")
    print(log[-2000:])
    sys.exit(1)
u = [float(m) for m in re.findall(r"waterSpeed: max \|U\| in water = ([-\d.eE+]+)", log)]
tEnd = re.findall(r"^Time = ([\d.eE+-]+)$", log, re.MULTILINE)[-1]


def field(time, name):
    with open(f"{time}/{name}") as f:
        s = f.read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n?(\d+)\s*\n?\(", s)
    body = s[m.end():]
    return np.array(body[:body.index("\n)")].split(), float)


# water in the fluid cells (uniform cells): the solid cells carry a volume
# fraction as well, which is not water
fluid = field(tEnd, "ibDistance") > 0
w0 = field("0", "alpha.water")[fluid].sum()
w1 = field(tEnd, "alpha.water")[fluid].sum()
drift = abs(w1 - w0)/w0
print(f"max |U| in water: first {u[0]:.3e}, max {max(u):.3e}, last {u[-1]:.3e} m/s")
print(f"water in the fluid cells: first {w0:.6f}, last {w1:.6f} cell volumes, change {drift:.1e}")
ok = max(u) < U_MAX and drift < VOLUME_TOL
print("PASS" if ok else "FAIL")
