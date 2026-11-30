import sys, json, time
sys.path.insert(0, r"C:\Users\Crow104\Desktop\Orion\qiskit_metal_tests\five_plus_four\run2_design_tools")
exec(open(r"C:\Users\Crow104\Desktop\Orion\qiskit_metal_tests\five_plus_four\run2_design_tools\model.py").read())
from geom import build, cap_matrix, SCR
LOG = open(SCR + r"\solve_log.txt", "a")
def log(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.write(s + "\n"); LOG.flush()

F_T = {"Q0": 4.45, "Q1": 4.36, "Q2": 4.27, "TC0": 6.58, "TC1": 6.52}
g_ref = {run: exchange_g(fits[run]["ej"], fits[run]["ec"], fits[run]["G"]) * 1e3 for run in RUNS}
G_T = {"Q0_TC0_Q1": np.r_[g_ref["Q0_TC0_Q1"][:2].mean(), g_ref["Q0_TC0_Q1"][2]],
       "Q1_TC1_Q2": np.r_[0.95 * g_ref["Q1_TC1_Q2"][:2].mean(), g_ref["Q1_TC1_Q2"][2]]}
log("g targets (mean g_qc, direct):", {k: np.round(v, 3).tolist() for k, v in G_T.items()})

def evaluate(x):
    ns = build(pitch_mm=x["pitch"], ins_tc0=x["ins0"], ins_tc1=x["ins1"],
               qarm=(x["a0"], x["a1"], x["a2"]), cbar=(x["b0"], x["b1"]))
    C, dt = cap_matrix(ns)
    pr = predict(C); out = {"C": C.tolist()}
    for run, (ej, ec, G) in pr.items():
        res = {}
        f, a, zz, ov, _ = observables(ej, ec, G, (0, 0, 0))
        res["f"] = f.tolist(); res["g"] = (exchange_g(ej, ec, G) * 1e3).tolist(); res["ec"] = ec.tolist(); res["G"] = G.tolist()
        out[run] = res
    return out, ns

def freqs(o):
    q0, tc0, q1a = o["Q0_TC0_Q1"]["f"]; q1b, tc1, q2 = o["Q1_TC1_Q2"]["f"]
    return {"Q0": q0, "Q1": (q1a + q1b) / 2, "Q2": q2, "TC0": tc0, "TC1": tc1}

# C vs pad slope (cap model units, fF per um), from the 120 um tables
qt = {5: 63.9, 7.5: 73.0, 10: 80.7, 15: 91.1, 20: 100.5, 30: 121.6, 45: 153.3, 60: 192.4}
ct = {3: 86.1, 5: 96.6, 7.5: 104.7, 10: 111.4, 15: 124.3, 20: 134.8, 30: 151.0, 45: 171.1}
def slope(tab, w):
    k = sorted(tab); w = min(max(w, k[0]), k[-1] - 1e-9)
    i = max(j for j in range(len(k) - 1) if k[j] <= w)
    return (tab[k[i+1]] - tab[k[i]]) / (k[i+1] - k[i])
PAD = {"Q0": "a0", "Q1": "a1", "Q2": "a2", "TC0": "b0", "TC1": "b1"}

def pad_step(x, o):
    """Newton step on each pad: dressed f -> needed E_C -> needed C."""
    f = freqs(o)
    ej_of = {"Q0": fits["Q0_TC0_Q1"]["ej"][0], "TC0": fits["Q0_TC0_Q1"]["ej"][1], "Q1": fits["Q1_TC1_Q2"]["ej"][0],
             "TC1": fits["Q1_TC1_Q2"]["ej"][1], "Q2": fits["Q1_TC1_Q2"]["ej"][2]}
    ec_of = {"Q0": o["Q0_TC0_Q1"]["ec"][0], "TC0": o["Q0_TC0_Q1"]["ec"][1], "Q1": o["Q1_TC1_Q2"]["ec"][0],
             "TC1": o["Q1_TC1_Q2"]["ec"][1], "Q2": o["Q1_TC1_Q2"]["ec"][2]}
    for n, key in PAD.items():
        ej, ec = ej_of[n], ec_of[n]
        fb = f01_alpha(ej, ec)[0]; shift = f[n] - fb
        ec_new = brentq(lambda e: f01_alpha(ej, e)[0] - (F_T[n] - shift), 0.02, 1.0)
        C_now = 19.37 / ec * 0.93  # back to cap-model fF (approx)
        dC = 19.37 / ec_new * 0.93 - C_now
        s = slope(qt if n.startswith("Q") else ct, x[key])
        x[key] = float(np.clip(x[key] + 0.6 * dC / s, 2.0, 62.0))  # damped: neighbours' pads move it too
    return x

x = {"pitch": 0.75, "ins0": 112.0, "ins1": 120.0, "a0": 40.0, "a1": 46.0, "a2": 52.0, "b0": 15.95, "b1": 14.96}
if len(sys.argv) > 1: x.update(json.loads(sys.argv[1]))
hist = []
for it in range(int(sys.argv[2]) if len(sys.argv) > 2 else 12):
    t = time.time()
    o, ns = evaluate(x)
    f = freqs(o)
    g0 = o["Q0_TC0_Q1"]["g"]; g1 = o["Q1_TC1_Q2"]["g"]
    gq0, gq1 = np.mean(g0[:2]), np.mean(g1[:2]); gd = (g0[2] + g1[2]) / 2
    gd_t = (G_T["Q0_TC0_Q1"][1] + G_T["Q1_TC1_Q2"][1]) / 2
    log(f"\n[it {it}] {time.time()-t:.0f}s x={json.dumps({k: round(v, 3) for k, v in x.items()})}")
    log("  f " + " ".join(f"{n} {f[n]:.4f} ({(f[n]-F_T[n])*1e3:+.0f})" for n in F_T))
    log(f"  g TC0 pair {np.round(g0, 2).tolist()} (mean {gq0:.2f} vs {G_T['Q0_TC0_Q1'][0]:.2f}); "
        f"TC1 pair {np.round(g1, 2).tolist()} (mean {gq1:.2f} vs {G_T['Q1_TC1_Q2'][0]:.2f}); direct mean {gd:.3f} vs {gd_t:.3f}")
    hist.append(dict(x=dict(x), o=o))
    json.dump(hist, open(SCR + r"\solve_hist.json", "w"))
    ferr = max(abs(f[n] - F_T[n]) for n in F_T) * 1e3
    gerr = max(abs(gq0 / G_T["Q0_TC0_Q1"][0] - 1), abs(gq1 / G_T["Q1_TC1_Q2"][0] - 1), abs(gd / gd_t - 1))
    log(f"  max f err {ferr:.1f} MHz, max g err {gerr*100:.1f} %")
    gerr = max(abs(gq0 / G_T['Q0_TC0_Q1'][0] - 1), abs(gq1 / G_T['Q1_TC1_Q2'][0] - 1))
    if ferr < 5 and gerr < 0.01:
        log("CONVERGED"); break
    # g_qc: ~1 % of g per um of insertion
    # Secant per coupler on ln(g) vs insertion, from the last two points;
    # fallback slope 0.25 %/um (what the wide-arm geometry showed)
    for key, run, gq in (("ins0", "Q0_TC0_Q1", gq0), ("ins1", "Q1_TC1_Q2", gq1)):
        k = 0.0025
        if len(hist) >= 2:
            xa, xb = hist[-2]["x"][key], hist[-1]["x"][key]
            ga = np.mean(hist[-2]["o"][run]["g"][:2]); gb = np.mean(hist[-1]["o"][run]["g"][:2])
            if abs(xb - xa) > 0.5:
                k_m = (np.log(gb) - np.log(ga)) / (xb - xa)
                if 0.0008 < k_m < 0.02:
                    k = k_m
        step = np.log(G_T[run][0] / gq) / k
        x[key] = float(x[key] + np.clip(step, -15, 15))
    x = pad_step(x, o)

# ZZ check on the last evaluated geometry, in the calibrated scqubits model
o = hist[-1]["o"]
for run in RUNS:
    ej = fits[run]["ej"]; ec = np.array(o[run]["ec"]); G = np.array(o[run]["G"])
    r = analyse(run, ej, ec, G)
    log(f"ZZ {run}: f {np.round(r['f'], 4).tolist()} alpha {np.round(r['alpha'], 0).tolist()} "
        f"g {np.round(r['g'], 2).tolist()} ZZ idle {r['zz_idle']:.2f} kHz, ZZ=0 at coupler {np.round(r['zeros'], 3).tolist()} GHz")
    np.savetxt(SCR + f"\sweep_{run}.csv", r["sweep"], delimiter=",",
               header="flux,fQa,fC,fQb,ZZ_kHz,alphaQa,alphaQb")
json.dump(dict(x=hist[-1]["x"]), open(SCR + r"\solved_x.json", "w"))
