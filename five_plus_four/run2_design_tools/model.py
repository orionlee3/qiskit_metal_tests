import numpy as np, io, contextlib
exec(open(r"C:\Users\Crow104\Desktop\Orion\qiskit_metal_tests\five_plus_four\run2_design_tools\lib.py").read())
NAMES = ["Q0", "TC0", "Q1", "TC1", "Q2", "TC2"]
CJ = {"Q": 2 * 0.200 * 0.2 * 51, "TC": 2 * 0.395 * 0.2 * 51}
RUNS = {"Q0_TC0_Q1": (0, 1, 2), "Q1_TC1_Q2": (2, 3, 4)}
def cap_params(C):
    C = C.copy()
    for k, n in enumerate(NAMES):
        C[k, k] += CJ["Q" if n.startswith("Q") else "TC"]
    Ci = np.linalg.inv(C)
    out = {}
    for run, (a, b, c) in RUNS.items():
        ec = 19.37 * np.array([Ci[a, a], Ci[b, b], Ci[c, c]])
        G = 8 * 19.37 * np.array([Ci[a, b], Ci[b, c], Ci[a, c]])
        out[run] = (ec, G)
    return out
C_ref = np.load(r"C:\Users\Crow104\Desktop\Orion\qiskit_metal_tests\five_plus_four\run2_design_tools\C_ref.npy")
ref = cap_params(C_ref)
CAL = {run: (fits[run]["ec"] / ref[run][0], fits[run]["G"] / ref[run][1]) for run in RUNS}
def predict(C, gq_extra=None):
    """Calibrated E_C, G for each run from a capacitance matrix; fitted E_J."""
    p = cap_params(C); res = {}
    for run in RUNS:
        ec = p[run][0] * CAL[run][0]; G = p[run][1] * CAL[run][1]
        res[run] = (fits[run]["ej"], ec, G)
    return res
def analyse(run, ej, ec, G, phis=np.round(np.arange(0, 0.30, 0.0025), 5)):
    rows = []
    for phi in phis:
        f, a, zz, ov, _ = observables(ej, ec, G, (0.0, phi, 0.0))
        rows.append((phi, f[0], f[1], f[2], zz[2]*1e6 if ov > 0.6 else np.nan, a[0]*1e3, a[2]*1e3))
    r = np.array(rows); zz = r[:, 4]; ok = np.isfinite(zz)
    zeros = [r[i,2] + zz[i]/(zz[i]-zz[i+1])*(r[i+1,2]-r[i,2]) for i in range(len(zz)-1) if ok[i] and ok[i+1] and zz[i]*zz[i+1] < 0]
    g = exchange_g(ej, ec, G) * 1e3
    return dict(f=r[0, 1:4], alpha=r[0, 5:7], zz_idle=r[0, 4], zeros=zeros, g=g, sweep=r)
