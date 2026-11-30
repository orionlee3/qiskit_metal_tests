import json, os, sys, io, contextlib
import numpy as np
os.chdir(r"C:\Users\Crow104\Desktop\Orion\qiskit_metal_tests\five_plus_four")
import matplotlib; matplotlib.use("Agg")
nb = json.load(open("scqubits_analysis.ipynb", encoding="utf-8"))
g = {}
with contextlib.redirect_stdout(io.StringIO()):
    for i in (2, 4, 6, 8):
        src = "".join(l for l in nb["cells"][i]["source"] if not l.startswith("%"))
        exec(src, g)
fits, runs, f01_alpha, bare, observables, exchange_g = (g[k] for k in
    ("fits", "runs", "f01_alpha", "bare", "observables", "exchange_g"))
from scipy.optimize import brentq

def study(run, shift_mhz, phis=np.round(np.arange(0, 0.36, 0.0025), 5), g_scale=1.0):
    fit = fits[run]; ej, ec, G = fit["ej"].copy(), fit["ec"].copy(), fit["G"].copy()
    g_old = exchange_g(ej, ec, G)
    ec2 = ec.copy()
    for i in (0, 2):
        f0 = f01_alpha(ej[i], ec[i])[0]
        ec2[i] = brentq(lambda x: f01_alpha(ej[i], x)[0] - (f0 + shift_mhz / 1e3), 0.02, 1.0)
    g_new = exchange_g(ej, ec2, G)
    G2 = G * g_old / g_new * g_scale  # hold exchange g (optionally scaled)
    rows = []
    for phi in phis:
        f, a, zz, ov, _ = observables(ej, ec2, G2, (0.0, phi, 0.0))
        rows.append((phi, f[0], f[1], f[2], zz[2] * 1e6 if ov > 0.6 else np.nan, a[0]*1e3, a[2]*1e3))
    rows = np.array(rows)
    zz = rows[:, 4]
    zero = None
    for k in range(len(zz) - 1):
        if np.isfinite(zz[k]) and np.isfinite(zz[k+1]) and zz[k] * zz[k+1] < 0:
            t = zz[k] / (zz[k] - zz[k+1]); zero = (rows[k,0] + t*(rows[k+1,0]-rows[k,0]), rows[k,2] + t*(rows[k+1,2]-rows[k,2]))
            break
    return rows, zero


def study2(run, sa, sb, phis=np.round(np.arange(0, 0.34, 0.0025), 5)):
    fit = fits[run]; ej, ec, G = fit["ej"].copy(), fit["ec"].copy(), fit["G"].copy()
    g_old = exchange_g(ej, ec, G); ec2 = ec.copy()
    for i, s in ((0, sa), (2, sb)):
        f0 = f01_alpha(ej[i], ec[i])[0]
        ec2[i] = brentq(lambda x: f01_alpha(ej[i], x)[0] - (f0 + s / 1e3), 0.02, 1.0)
    G2 = G * g_old / exchange_g(ej, ec2, G)
    rows = []
    for phi in phis:
        f, a, zz, ov, _ = observables(ej, ec2, G2, (0.0, phi, 0.0))
        rows.append((phi, f[0], f[1], f[2], zz[2]*1e6 if ov > 0.6 else np.nan, a[0]*1e3, a[2]*1e3))
    return np.array(rows)
def report(run, sa, sb):
    r = study2(run, sa, sb); zz = r[:,4]; ok = np.isfinite(zz)
    k = np.nanargmin(np.abs(zz)); zeros = []
    for i in range(len(zz)-1):
        if ok[i] and ok[i+1] and zz[i]*zz[i+1] < 0:
            t = zz[i]/(zz[i]-zz[i+1]); zeros.append(r[i,2]+t*(r[i+1,2]-r[i,2]))
    r0 = r[0]
    zs = ", ".join(f"{z:.3f}" for z in zeros) or "none"
    print(f" Qa {r0[1]:.3f} Qb {r0[3]:.3f} dQQ {abs(r0[1]-r0[3])*1e3:4.0f}  a {r0[5]:4.0f}/{r0[6]:4.0f}  ZZ idle {r0[4]:8.2f} kHz  min|ZZ| {zz[k]:7.2f} @ fC {r[k,2]:.3f}  ZZ=0 @ fC: {zs}")
