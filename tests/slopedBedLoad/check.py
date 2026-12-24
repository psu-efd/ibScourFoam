#!/usr/bin/env python3
"""Checks of the slopedBedLoad test (see Allrun).

The bed is the plane z_b = 0.4 (x - 0.2) + 0.3 (y - 0.2); the prescribed
horizontal part of the bed shear stress turns through 360 degrees along y and
grows along x (constant/immersedBoundaryDict). The bed-load flux written by
the solver is compared, face by face, with the expected plan-view flux.

Mode ``full`` (bedShearStress full, the default). The expected value is built
from vectors in three dimensions and not from the closed relations of the
solver: the stress vector tangent to the bed plane, the unit vector down the
slope in that plane, the Engelund-Fredsoe bed load along the stress, and the
rate at which this bed load crosses the lifted images of two plan-view edges
of unit length (a triple product with the edge and the bed normal).

Mode ``horizontal`` (releases up to v2.0.3): Shields number from the
horizontal part of the stress, angle to the slope in plan view, bed load along
the horizontal direction of the stress.

Mode ``limited`` (bedShearStress full with frictionCoefficient 0.4, below the
slope 0.5 of the bed): the model limits the bed gradient in these relations
to the friction coefficient, so the expected value is that of the same
construction on a plane of slope 0.4 in the direction of the bed gradient.

Usage: check.py CASE full|horizontal|limited
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
import bed_field  # noqa: E402
import foam_file  # noqa: E402

GRAD = np.array([0.4, 0.3])        # horizontal gradient of z_b
D50, S, G = 0.00026, 2.65, 9.81    # grain size [m], specific gravity, gravity [m/s2]
THETA_C0, MU_S = 0.05, 0.625       # flat-bed critical Shields number, friction coefficient
MU_LIMITED = 0.4                   # friction coefficient of the run 'limited'
TOL = 1e-8                         # of the largest expected flux
# start-up line of the solver that names the treatment in force
LOG_LINE = {
    "full": "Shields number from the full bed shear stress",
    "limited": "Shields number from the full bed shear stress",
    "horizontal": "Shields number from the horizontal part of the bed shear stress",
}
# On a bed at the limit slope the critical Shields number of a stress pointing down the slope is
# zero up to round-off, and its square root in the bed-load relation turns a round-off of 1e-17
# into 3e-9: the flux of the run 'limited' is checked to 1e-6 (the limit changes it by 0.1)
TOL_LIMITED = 1e-6


def tau_prescribed(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Horizontal part of the kinematic bed shear stress [m2/s2], (n, 2)."""
    mag = 1e-4 + 2e-3*x
    phi = 2.0*np.pi*y/0.4
    return np.column_stack((mag*np.cos(phi), mag*np.sin(phi)))


def critical_shields(cos_psi: np.ndarray, mu: float) -> np.ndarray:
    """Critical Shields number on the slope (Roulund et al. 2005, Eq. 25)."""
    beta = min(np.arctan(np.linalg.norm(GRAD)), np.arctan(mu))
    root = np.sqrt(np.clip(1.0 - (1.0 - cos_psi**2)*np.tan(beta)**2/mu**2, 0.0, None))
    return np.clip(THETA_C0*(np.cos(beta)*root - cos_psi*np.sin(beta)/mu), 0.0, None)


def engelund_fredsoe(theta: np.ndarray, theta_c: np.ndarray) -> np.ndarray:
    """Bed-load rate [m2/s]."""
    q_star = np.where(theta > theta_c,
                      18.74*(theta - theta_c)*(np.sqrt(theta) - 0.7*np.sqrt(theta_c)), 0.0)
    return q_star*np.sqrt((S - 1.0)*G*D50)*D50


def expected_full(tau_h: np.ndarray, mu: float) -> np.ndarray:
    """Plan-view bed-load flux (n, 2) from the geometry of the bed plane.

    The plane is that of the bed, or the plane of slope mu in the same direction where the bed is
    steeper than the friction coefficient mu.
    """
    grad = GRAD*min(1.0, mu/np.linalg.norm(GRAD))
    gx, gy = grad
    g2 = gx*gx + gy*gy
    normal = np.array([-gx, -gy, 1.0])/np.sqrt(1.0 + g2)
    down = np.array([-gx, -gy, -g2])/np.sqrt(g2*(1.0 + g2))
    assert abs(np.dot(normal, down)) < 1e-14 and abs(np.linalg.norm(down) - 1.0) < 1e-14
    # stress tangent to the bed: the vertical component follows from tau . normal = 0
    tau = np.column_stack((tau_h, tau_h @ grad))
    assert np.max(np.abs(tau @ normal)) < 1e-18
    mag = np.linalg.norm(tau, axis=1)
    t_hat = tau/mag[:, None]
    theta = mag/((S - 1.0)*G*D50)
    q = engelund_fredsoe(theta, critical_shields(t_hat @ down, mu))
    q_vec = q[:, None]*t_hat
    # plan-view edges of unit length with normals +x and +y, lifted to the bed plane; the bed
    # load crosses the lifted edge E at the rate q_vec . (E x normal)
    edge_x = np.array([0.0, 1.0, gy])      # edge along +y, plan normal +x
    edge_y = np.array([-1.0, 0.0, -gx])    # edge along -x, plan normal +y
    return np.column_stack((q_vec @ np.cross(edge_x, normal), q_vec @ np.cross(edge_y, normal)))


def expected_horizontal(tau_h: np.ndarray, mu: float) -> np.ndarray:
    """Plan-view relations of the releases up to v2.0.3."""
    mag = np.linalg.norm(tau_h, axis=1)
    t_hat = tau_h/mag[:, None]
    theta = mag/((S - 1.0)*G*D50)
    cos_phi = -(t_hat @ GRAD)/np.linalg.norm(GRAD)
    q = engelund_fredsoe(theta, critical_shields(cos_phi, mu))
    return q[:, None]*t_hat


def read_bed_vtp_tau_z(case: str):
    """Face centres (x, y) and the vertical component of tauBed of the last bed.vtp, or None."""
    import base64
    import glob
    import re
    files = sorted(glob.glob(os.path.join(case, "postProcessing", "bed", "*", "bed.vtp")),
                   key=lambda f: float(os.path.basename(os.path.dirname(f))))
    if not files:
        return None
    with open(files[-1]) as handle:
        text = handle.read()
    kinds = {"Float32": "<f4", "Float64": "<f8", "Int32": "<i4", "Int64": "<i8", "UInt8": "u1"}

    def array(name: str) -> np.ndarray:
        """Inline base64 array (one stream: byte count as UInt64, then the values)."""
        m = re.search(r"<DataArray type='(\w+)' Name='%s'[^>]*format='binary'>\s*([A-Za-z0-9+/=]+)" % name, text)
        if m is None:
            raise RuntimeError(f"array {name} not found in {files[-1]}")
        raw = base64.b64decode(m.group(2))
        size = int(np.frombuffer(raw[:8], dtype="<u8")[0])
        return np.frombuffer(raw[8:8 + size], dtype=kinds[m.group(1)])

    pts = array("Points").reshape(-1, 3).astype(float)
    conn, offs = array("connectivity").astype(int), array("offsets").astype(int)
    tau = array("tauBed").reshape(-1, 3).astype(float)
    start = np.concatenate(([0], offs[:-1]))
    xc = np.array([pts[conn[i:j], 0].mean() for i, j in zip(start, offs)])
    yc = np.array([pts[conn[i:j], 1].mean() for i, j in zip(start, offs)])
    return xc, yc, tau[:, 2]


def main(case: str, mode: str) -> int:
    geo = bed_field.floor_faces(case)
    n = len(geo["area"])
    order = bed_field.area_to_patch(case)
    times = bed_field.bed_times(case, "qBed")
    if not times:
        print("no qBed written: FAIL")
        return 1
    folder = os.path.dirname(times[-1][1])
    with open(os.path.join(case, "log.ibScourPimpleFoam"), errors="replace") as f:
        log = f.read()
    # the solver ran to its end with the treatment this run is meant to test
    ran = LOG_LINE[mode] in log and "\nEnd\n" in log
    q = np.zeros((n, 3))
    tau = np.zeros((n, 3))
    q[order] = foam_file.read_internal_field(os.path.join(folder, "qBed"), n)
    tau[order] = foam_file.read_internal_field(os.path.join(folder, "tauBed"), n)

    x, y = geo["xc"][:, 0], geo["xc"][:, 1]
    # the area gradient of the faces on the boundary is one-sided: interior faces only
    inner = (x > 0.011) & (x < 0.389) & (y > 0.011) & (y < 0.389)
    tau_h = tau_prescribed(x, y)
    tau_err = float(np.max(np.abs(tau[:, :2] - tau_h))/np.max(np.abs(tau_h)))

    mu = MU_LIMITED if mode == "limited" else MU_S
    tol = TOL_LIMITED if mode == "limited" else TOL
    full = expected_full(tau_h, mu)
    flat = expected_horizontal(tau_h, mu)
    ref = flat if mode == "horizontal" else full
    # the vertical component written by the solver is the one the bed load used
    grad_used = GRAD*min(1.0, mu/np.linalg.norm(GRAD)) if mode != "horizontal" else np.zeros(2)
    bed = read_bed_vtp_tau_z(case)
    scale = float(np.max(np.linalg.norm(ref[inner], axis=1)))
    err = float(np.max(np.abs(q[inner, :2] - ref[inner]))/scale)
    moving = int(np.sum(np.linalg.norm(ref[inner], axis=1) > 0))
    still = int(np.sum(inner)) - moving
    # the two treatments must differ, or the test would not see the entry
    apart = float(np.max(np.linalg.norm(full[inner] - flat[inner], axis=1))/scale)
    both = (np.linalg.norm(full[inner], axis=1) > 0) & (np.linalg.norm(flat[inner], axis=1) > 0)
    ratio = np.linalg.norm(full[inner][both], axis=1)/np.linalg.norm(flat[inner][both], axis=1)

    tau_z_err = 0.0
    if bed is not None:
        xb, yb, tau_z = bed
        sel = (xb > 0.011) & (xb < 0.389) & (yb > 0.011) & (yb < 0.389)
        tau_z_err = float(np.max(np.abs(tau_z[sel] - tau_prescribed(xb[sel], yb[sel]) @ grad_used))
                          / np.max(np.abs(tau_h)))
    ok = (ran and err < tol and tau_err < 1e-10 and float(np.max(np.abs(q[:, 2]))) == 0.0
          and moving > 500 and still > 50 and apart > 0.1 and bed is not None and tau_z_err < 1e-6)
    print(f"{mode}: {int(np.sum(inner))} interior faces ({moving} with bed load, {still} below the "
          f"threshold), prescribed stress read back to {tau_err:.1e}, bed-load flux against the "
          f"expected value: max difference {err:.1e} of the largest flux (limit {tol:.0e}); "
          f"full / horizontal treatment: flux ratio {ratio.min():.2f} to {ratio.max():.2f}, "
          f"largest difference {apart:.2f} of the largest flux; vertical stress component of the "
          f"bed output against the expected one: {tau_z_err:.1e} of the largest stress")
    if not ran:
        print(f"{mode}: the log lacks the line '{LOG_LINE[mode]}' or the final End")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
