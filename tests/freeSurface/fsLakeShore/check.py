#!/usr/bin/env python3
"""fsLakeShore: spurious velocity history and the water in the fluid cells."""
import re
import sys

import numpy as np

U_MAX = 5e-3      # m/s; found 2.9e-3 (v2.0.1 fluxes on cut faces: 1.0e-2 and rising)
VOLUME_TOL = 1e-6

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
