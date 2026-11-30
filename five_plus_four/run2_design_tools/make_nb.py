"""Write qubit_coupler_second_run.ipynb from qubits_couplers.ipynb. Usage: make_nb.py solved.json"""
import json, sys

D = r"C:\Users\Crow104\Desktop\Orion\qiskit_metal_tests\five_plus_four"
S = json.load(open(sys.argv[1]))
nb = json.load(open(D + r"\qubits_couplers.ipynb", encoding="utf-8"))
for c in nb["cells"]:
    if c["cell_type"] == "code":
        c["outputs"] = []
        c["execution_count"] = None


def src(i):
    return "".join(nb["cells"][i]["source"])


def put(i, s):
    nb["cells"][i]["source"] = s.splitlines(keepends=True)


def sub(s, old, new):
    assert old in s, old[:80]
    return s.replace(old, new, 1)


def cut(s, start, end_incl):
    """Split around the block from the line starting `start` through the line containing `end_incl`."""
    a = s.index(start)
    b = s.index(end_incl, a)
    b = s.find("\n", b)
    b = len(s) if b < 0 else b + 1
    return s[:a], s[b:]


qarm, cbar = S["qarm"], S["cbar"]
C = json.load(open(sys.argv[1].replace("solved.json", "cal_075.json")))
pitch_note = S["pitch_note"]

# ---- cell 0: header -------------------------------------------------
put(0, f"""**Created 2026-11-28** from `qubits_couplers.ipynb` (its 2026-11-26 HFSS run, `hfss_results/qubits_couplers`) for a second HFSS run, aiming for **a true, flux-tunable ZZ = 0**.

What changed, and why:

* **Frequency plan (straddling).** Qubits 5.00 / 4.75 / 4.50 -> **4.45 / 4.36 / 4.27** GHz (a V with 90 MHz steps). When neighbours are closer together than their anharmonicity (~125-140 MHz), the static ZZ changes sign as the coupler is tuned, so some coupler flux makes it exactly zero. At the old 230-250 MHz spacing ZZ only had a minimum, and it sat above the couplers' maximum frequency. The couplers stay where the 2026-11-26 run put them: **6.58 / 6.52 / 6.52 / 6.58** GHz.
* **Junctions unchanged** from the 2026-11-26 run: qubit finger 0.200 um, coupler finger 0.395 um (`qubit_finger_um`, `coupler_finger_um`). The qubits are lowered through capacitance alone: wider metal arms, so lower E_C. Their anharmonicity drops to ~125-140 MHz.
* **Wider qubit arms, same chain:** qubit metal arms **{qarm[0]:.1f} / {qarm[1]:.1f} / {qarm[2]:.1f} um** (Q0 / Q1 / Q2; were 23.1 / 29.0 / 35.9 um) inside the same etched pockets, qubit pitch {S['pitch']:.2f} mm. The wider arms reach further into the coupler slots and toward each other, so the qubit-qubit and qubit-coupler capacitances grow. Coupler insertion is shortened to hold the qubit-coupler g: TC0/TC3 112 -> **{S['ins0']:.1f} um**, TC1/TC2 120 -> **{S['ins1']:.1f} um**. Targets: qubit-coupler g ~73 MHz on TC0 (as now) and ~75 MHz on TC1 (5 % below now, which puts Q1-Q2's ZZ = 0 inside the coupler's range). {pitch_note}
* **Pads set directly** (`qubit_arm_widths_um`, `coupler_bar_widths_um`) by a geometry solve: capacitance.py on this layout, calibrated against the scqubits fit of the 2026-11-26 HFSS run (`cap_ec_factor`, `cap_g_factor`, `cap_g_direct_factor`). The C_sigma tables are gone. The capacitance check (cell 16) now prints each element's frequency and every coupling g through the same calibration.
* **Expected** (this geometry through the calibrated capacitance model and the scqubits model of the 2026-11-26 fit): ZZ = 0 with the coupler at **~6.31 GHz (Q0-Q1)** and **~6.42 GHz (Q1-Q2)**, 280 / 105 MHz below the couplers' idle points; idle ZZ ~+4.6 / +1.2 kHz (positive: straddling). Solved on capacitance.py's 0.75 um grid (the 1.5 um grid could not resolve sub-pixel arm changes and read Q0 ~45 MHz off). The zero is sensitive to g (10 % weaker g moves it ~500 MHz down), so expect one more iteration after HFSS.
* **Outputs, all tagged `run2`** (`hfss_run_tag`): AEDT project `run2_qubits_couplers_hfss.aedt` with designs `run2_Q0_TC0_Q1_hfss`, ...; results in `hfss_results/run2_YYYY-MM-DD` (the CSV names keep the plain run labels, Q0_TC0_Q1_*.csv, which scqubits_analysis reads); pyEPR's convergence file moved there per run; junction layout `run2_junctions.gds`. The HFSS runs are **off** (`run_hfss_coupler_epr`, `run_hfss_qubit_epr`); switch them on to simulate (~1.5-2 h). Then run `scqubits_analysis.ipynb`, which reads the newest results folder.

For the design's history before this notebook, see `qubits_couplers.ipynb`.
""")

# ---- cell 2: version print -----------------------------------------
put(2, sub(src(2), 'print("Notebook version: qubits_couplers.ipynb, last updated 2026-11-25")',
           'print("Notebook version: qubit_coupler_second_run.ipynb, created 2026-11-28")'))

# ---- cell 4: parameters --------------------------------------------
p = src(4)
if abs(S["pitch"] - 0.75) > 1e-6:
    p = sub(p, "qubit_pitch_mm = 0.75\n",
            f"# 2026-11-28: 0.75 -> {S['pitch']:.3f} mm (geometry solve). The coupler web\n"
            "# must still fit between the pockets (checked in the coupler cell).\n"
            f"qubit_pitch_mm = {S['pitch']:.3f}\n")
a, b = cut(p, "# How far the bars reach past each qubit pocket tip.", "coupler_insertion_overrides_um = {")
p = a + f"""# How far the bars reach past each qubit pocket tip. It sets most of the
# qubit-coupler coupling (~1 % of g per um). 2026-11-28: set by the geometry
# solve for g ~73 MHz on TC0/TC3 (as in the 2026-11-26 run) and ~75 MHz on
# TC1/TC2 (5 % below it), with the wider qubit arms. In the
# model the Q1-Q2 ZZ zero moves ~100 MHz in coupler frequency per % of g, so
# this is the knob for the next iteration. Keep it mirror symmetric
# (TC0 = TC3, TC1 = TC2) for hfss_use_mirror_symmetry.
coupler_insertion_um = {S['ins1']:.1f}  # TC1/TC2, and any coupler not overridden below
coupler_insertion_overrides_um = {{"TC0": {S['ins0']:.1f}, "TC3": {S['ins0']:.1f}}}
""" + b
a, b = cut(p, "# Maximum (zero-flux) frequencies; flux tunes each element down from here.", "coupler_freqs_ghz = [")
p = a + """# Maximum (zero-flux) frequencies; flux tunes each element down from here.
# 2026-11-28, straddling plan: neighbouring qubits 90 MHz apart, inside their
# ~125-140 MHz anharmonicity (|detuning| < |alpha|). There the static ZZ
# changes sign as the coupler is tuned, so some coupler flux nulls it. The
# scqubits model of the 2026-11-26 HFSS fit, with this geometry's calibrated
# capacitances, puts ZZ = 0 with the coupler at ~6.31 GHz (Q0-Q1) and
# ~6.42 GHz (Q1-Q2), 280 / 105 MHz below idle. Keep the
# spacing clear of 0 (|01>-|10>) and of |alpha| (|11>-|20>): in the model 60
# and 120 MHz still give a zero; 130 MHz lands on |11>-|20> (ZZ ~ +9-40 kHz).
# A V again: Q2 lowest, Q1 = Q3, Q0 = Q4 (the equal pairs share no coupler).
qubit_freqs_ghz = [4.45, 4.36, 4.27, 4.36, 4.45]  # Q0..Q4
# Couplers where the 2026-11-26 run put them (its targets were 6.45 / 6.50;
# with this junction it landed at 6.58 / 6.52 GHz). TC0/TC3 sit 60 MHz above
# TC1/TC2 so the two couplers next to Q1 (and Q3) do not hybridise.
# Readout is at 7.2-8.0 GHz.
coupler_freqs_ghz = [6.58, 6.52, 6.52, 6.58]  # TC0..TC3
""" + b
a, b = cut(p, "# Frequencies the coupler pads and junction are sized for (junction cell only).",
           "coupler_target_anharmonicity_mhz = 140")
p = a + f"""# Junctions: the same as in the 2026-11-26 HFSS run, not resized. All
# qubits share one finger width, all couplers another; each element's
# frequency is set by its pad. 0.200 um is the DFM width (SE.DJ.W.1.DFM).
qubit_finger_um = 0.200
coupler_finger_um = 0.395
# Pad sizes: each qubit's metal arm width inside its etched pocket (Q0..Q4)
# and each coupler's bar width (TC0..TC3). From the 2026-11-28 geometry solve
# (capacitance.py on this layout, calibrated as below) for the frequencies
# and couplings above. Check with run_capacitance_check after any geometry
# change.
qubit_arm_widths_um = [{qarm[0]:.2f}, {qarm[1]:.2f}, {qarm[2]:.2f}, {qarm[1]:.2f}, {qarm[0]:.2f}]  # Q0..Q4
coupler_bar_widths_um = [{cbar[0]:.2f}, {cbar[1]:.2f}, {cbar[1]:.2f}, {cbar[0]:.2f}]  # TC0..TC3
""" + b
a, b = cut(p, "# Tunnel-barrier capacitance per unit junction area.", "anharmonicity_hfss_factor = 0.96")
p = a + f"""# Tunnel-barrier capacitance per unit junction area. It adds to C_sigma.
# Interpolated to Jc 0.5 uA/um^2 from the SQP3.1 DRM's 48 fF/um^2 at Jc 0.2
# and 57 fF/um^2 at Jc 1.0.
jj_specific_capacitance_ff_per_um2 = 51
# Capacitance-check calibration, capacitance.py -> HFSS + EPR. From the
# 2026-11-26 run's layout (pitch 0.75 mm, insertion 112 / 120 um, same
# junctions): the scqubits fit of each Q-TC-Q run against the inverse
# capacitance matrix that capacitance.py gives for that layout (all elements
# present). Each factor is fit / capacitance.py: E_C, the qubit-coupler
# charge coupling, and the coupling between the two qubits either side of a
# coupler. The direct factor is ~0.5 partly because HFSS ran each pair without
# its other neighbours; it carries over as long as the layout stays similar.
# Measured on HFSS with eps_r 11.45, like this layout.
# The factors belong to the grid they were measured on: capacitance_pixel_um.
# At 1.5 um the grid cannot resolve arm-width changes under a pixel (~40 MHz
# on a qubit) and the per-element factors scatter by 2 %; at 0.75 um they
# agree to 1 %. Per element; the north half uses its mirror twin's.
capacitance_pixel_um = 0.75  # the check then takes ~25 min (~2 min at 1.5 um)
cap_ec_factor = {{"Q0": {C['ec']['Q0']}, "TC0": {C['ec']['TC0']}, "Q1": {C['ec']['Q1']}, "TC1": {C['ec']['TC1']}, "Q2": {C['ec']['Q2']}}}
# The same fit's E_J against the junction cell's: the effective E_J of each
# EPR mode is ~3 % above the junction's own (the E_C factor above was
# measured against it, so the two go together).
cap_ej_factor = {{"Q0": 1.0335, "TC0": 1.0359, "Q1": 1.0311, "TC1": 1.0366, "Q2": 1.0286}}
cap_g_factor = {C['g']:.3f}  # qubit-coupler
cap_g_direct_factor = {C['gd']:.3f}  # qubit-qubit, either side of a coupler
# The 2026-11-26 run's couplings (scqubits fit), for comparison in the check
reference_g_mhz = {{"Q0-TC0": 71.7, "TC0-Q1": 74.7, "Q1-TC1": 77.5, "TC1-Q2": 80.7,
                   "Q0-Q1": 3.06, "Q1-Q2": 3.23}}
# Targets of the geometry solve: mean qubit-coupler g per coupler, direct g per pair
target_g_mhz = {{"TC0": 73.2, "TC1": 75.1, "Q0-Q1": 3.06, "Q1-Q2": 3.23}}
# EPR gives an anharmonicity ~4 % below the plain transmon one at that
# C_sigma (the junction holds ~98 % of each mode's inductive energy).
anharmonicity_hfss_factor = 0.96
""" + b
p = sub(p, "run_hfss_coupler_epr = True",
        "run_hfss_coupler_epr = False  # 2026-11-28: off until you start the run (~1.5-2 h for both)")
p = sub(p, "run_hfss_qubit_epr = True", "run_hfss_qubit_epr = False")
p = sub(p, 'junction_layout_gds = "qubits_couplers_junctions.gds"',
        'junction_layout_gds = "run2_junctions.gds"')
p = sub(p, 'hfss_project_file = "qubits_couplers_hfss.aedt"  # new each run; _2, _3... if taken',
        '# Label of this HFSS run: prefixes the AEDT project, every design in it\n'
        '# (run2_Q0_TC0_Q1_hfss, ...) and the results folder, so nothing is confused\n'
        '# with the first run (qubits_couplers_hfss*.aedt, hfss_results/qubits_couplers).\n'
        'hfss_run_tag = "run2"\n'
        'hfss_project_file = f"{hfss_run_tag}_qubits_couplers_hfss.aedt"  # new each run; _2, _3... if taken')
a, b = cut(p, "# Mode tables, chi matrices, convergence and summaries, as CSV, in one folder", "hfss_results_dir = ")
p = a + """# Mode tables, chi matrices, convergence and summaries, as CSV, in one folder
# per day (date only). Runs on the same day share it. scqubits_analysis.ipynb
# reads whichever results folder holds the newest run. The first run's
# results: hfss_results/qubits_couplers (2026-11-26).
hfss_results_dir = f"hfss_results/{hfss_run_tag}_{datetime.date.today().isoformat()}"
""" + b
for gone in ("coupler_sizing_freqs_ghz", "qubit_target_anharmonicity_mhz", "qubit_csigma_vs_arm_width_ff",
             "qubit_csigma_hfss_factor =", "hfss_calibration_eps_r ="):
    if gone == "hfss_calibration_eps_r =":
        continue  # kept: the Chip section still defines hfss_eps_scale (unused now)
    assert gone not in p, gone
put(4, p)

# ---- cell 6: fixed junctions -----------------------------------------
j = src(6)
head = j[: j.index("def snap_to_grid(")]
head = sub(head, """# One junction size for all qubits and one for all couplers; each element's
# frequency then comes from its pad capacitance.
#   1. E_J: the element in the middle of the frequency list gets its type's
#      target anharmonicity.
#   2. Each element's E_C (so C_sigma) puts it at its own frequency.
#   3. Each pad is sized from the C_sigma tables in the parameters.
# C_sigma and the anharmonicity are what HFSS + EPR will see: the tables are
# scaled by the HFSS factors in the parameters, and the plain transmon
# anharmonicity is aimed above the target by anharmonicity_hfss_factor.
""", """# One junction size for all qubits and one for all couplers, fixed in the
# parameters (the 2026-11-26 run's). Each element's frequency comes from its
# pad. This cell gives each SQUID's E_J, L_J and C_j, and the C_sigma (as
# HFSS + EPR will see it) that puts the element on its target. The pads are
# set in the parameters; the capacitance check (cell 16) confirms what they
# give.
""")
j = head + '''def junction(finger_um, freq_ghz, pad_um):
    """One element's SQUID at its fixed finger width, and the C_sigma that
    puts it at freq_ghz."""
    assert abs(finger_um / jj_grid_um - round(finger_um / jj_grid_um)) < 1e-6, (
        f"finger {finger_um} um is off the {jj_grid_um} um grid (SE.DEV.1)")
    assert 0.200 <= finger_um <= 10.0, f"finger {finger_um} um is outside 0.200-10.0 um"
    area_um2 = finger_um * jj_overlap_um  # each of the two junctions
    ic_ua = 2 * area_um2 * jj_jc_ua_per_um2  # whole SQUID
    ej_ghz = ic_ua * EJ_GHZ_PER_UA
    cj_ff = 2 * area_um2 * jj_specific_capacitance_ff_per_um2
    ec_ghz = ec_for(ej_ghz, freq_ghz)
    assert ej_ghz / ec_ghz >= min_ej_over_ec
    return dict(
        freq_ghz=freq_ghz,
        ec_mhz=ec_ghz * 1e3,
        alpha_mhz=transmon_levels(ej_ghz, ec_ghz)[1] * 1e3 * anharmonicity_hfss_factor,
        ej_ghz=ej_ghz,
        ej_over_ec=ej_ghz / ec_ghz,
        # f01 spread between n_g = 0 and 1/2 (charge-noise sensitivity)
        dispersion_khz=abs(transmon_levels(ej_ghz, ec_ghz, ng=0.0)[0]
                           - transmon_levels(ej_ghz, ec_ghz, ng=0.5)[0]) * 1e6,
        csigma_ff=EC_GHZ_FF / ec_ghz,
        pad_csigma_ff=EC_GHZ_FF / ec_ghz - cj_ff,
        cj_ff=cj_ff,
        ic_na=ic_ua * 1e3,
        lj_nh=PHI0_2PI_NH_UA / ic_ua,
        area_um2=area_um2,
        finger_um=finger_um,
        pad_um=pad_um,
    )


for name, lst in (("qubit_freqs_ghz", qubit_freqs_ghz), ("coupler_freqs_ghz", coupler_freqs_ghz),
                  ("qubit_arm_widths_um", qubit_arm_widths_um),
                  ("coupler_bar_widths_um", coupler_bar_widths_um)):
    assert list(lst) == list(lst)[::-1], f"keep {name} mirror symmetric (hfss_use_mirror_symmetry)"
squids = {f"Q{i}": junction(qubit_finger_um, f, qubit_arm_widths_um[i])
          for i, f in enumerate(qubit_freqs_ghz)}
squids.update({f"TC{i}": junction(coupler_finger_um, f, coupler_bar_widths_um[i])
               for i, f in enumerate(coupler_freqs_ghz)})

print(f"Jc {jj_jc_ua_per_um2} uA/um^2, overlap {jj_overlap_um} um, Dolan gap "
      f"{jj_dolan_gap_um} um, C_j {jj_specific_capacitance_ff_per_um2} fF/um^2")
print(f"Fixed junctions: qubit finger {qubit_finger_um:.3f} um, coupler finger {coupler_finger_um:.3f} um")
print("        finger  area/JJ  Ic/JJ   L_J    C_j   C_sigma  pad     f_max  alpha  E_J/E_C  charge")
print("        (um)    (um^2)   (nA)   (nH)   (fF)   needed   (um)    (GHz)  (MHz)          disp. (kHz)")
for name, s in squids.items():
    print(f"  {name:<5} {s['finger_um']:5.3f}  {s['area_um2']:7.4f} {s['ic_na'] / 2:6.2f}"
          f" {s['lj_nh']:6.2f} {s['cj_ff']:6.2f}  {s['csigma_ff']:7.2f} {s['pad_um']:6.2f}"
          f"   {s['freq_ghz']:5.3f} {s['alpha_mhz']:6.0f}  {s['ej_over_ec']:6.0f}   {s['dispersion_khz']:.2g}")
print("L_J: the whole SQUID at zero flux. C_j: both junctions. C_sigma needed and alpha:")
print("as HFSS + EPR should see them at the target. Pad: qubit arm width, coupler")
print("bar width (set in the parameters). Charge dispersion: f01 spread over the offset charge.")
print("Neighbouring qubits (a ZZ zero needs |detuning| < |alpha|, straddling):")
for i in range(n_qubits - 1):
    d_mhz = abs(qubit_freqs_ghz[i + 1] - qubit_freqs_ghz[i]) * 1e3
    upper = i if qubit_freqs_ghz[i] > qubit_freqs_ghz[i + 1] else i + 1
    a_mhz = abs(squids[f"Q{upper}"]["alpha_mhz"])
    print(f"  Q{i}-Q{i + 1}: detuning {d_mhz:.0f} MHz, upper qubit |alpha| {a_mhz:.0f} MHz: "
          f"{'straddling' if d_mhz < a_mhz else 'NOT straddling'}; |11>-|20> {a_mhz - d_mhz:.0f} MHz "
          f"away, |01>-|10> {d_mhz:.0f} MHz away")
'''
put(6, j)

# ---- cell 16: capacitance check -------------------------------------
put(16, '''# Capacitance check (set run_capacitance_check = True in the parameters).
# Solves the capacitance matrix of Q0, TC0, Q1, TC1, Q2, TC2 on the built
# layout with capacitance.py (everything else, the claws included, at 0 V),
# adds each junction's C_j, and inverts it. Through the calibration in the
# parameters (cap_ec_factor, cap_ej_factor, cap_g_factor, cap_g_direct_factor,
# from the 2026-11-26 run) that gives each element's E_C and effective E_J, so
# its maximum frequency and anharmonicity, and every coupling g. C_sigma
# "target" is what would put it on target at that effective E_J. Frequencies
# are bare: no dressing by the neighbours, which moves each qubit by a few
# MHz. The north half is the mirror image.
if run_capacitance_check:
    names = ["Q0", "TC0", "Q1", "TC1", "Q2", "TC2"]
    probes = {n: (qubit_column_x_mm, qubit_y(int(n[-1])) if n.startswith("Q")
                  else (qubit_y(int(n[-1])) + qubit_y(int(n[-1]) + 1)) / 2) for n in names}
    window = (qubit_column_x_mm - 0.55, qubit_column_x_mm + 0.45,
              qubit_y(0) - 0.5, qubit_y(2) + qubit_pitch_mm * 0.9)
    rows = capacitance_rows(design, window, probes, pixel_um=capacitance_pixel_um, eps_r=substrate_eps_r)
    cmat = np.array([[rows[a][b] for b in names] for a in names])
    cmat = (cmat + cmat.T) / 2 + np.diag([squids[n]["cj_ff"] for n in names])
    cinv = np.linalg.inv(cmat)

    def n01(ej, ec, n_cut=30):
        """<0|n|1> of a transmon, in the charge basis."""
        n = np.arange(-n_cut, n_cut + 1)
        h = np.diag(4 * ec * n ** 2.0) - ej / 2 * (np.eye(n.size, k=1) + np.eye(n.size, k=-1))
        _, v = np.linalg.eigh(h)
        return abs(v[:, 0] @ (n * v[:, 1]))

    twin = {"TC2": "TC1"}  # mirror image, for the calibration factors
    kind = lambda n: twin.get(n, n)
    ec_cap = {n: EC_GHZ_FF * cinv[k, k] * cap_ec_factor[kind(n)] for k, n in enumerate(names)}
    ej_eff = {n: squids[n]["ej_ghz"] * cap_ej_factor[kind(n)] for n in names}
    # C_sigma that would put each element on target, at the same effective E_J
    c_needed = {n: EC_GHZ_FF / ec_for(ej_eff[n], squids[n]["freq_ghz"]) for n in names}
    print("Element   C_sigma (fF)       f_max (GHz)      alpha (MHz)")
    print("          now    target      now    target    now")
    for n in names:
        s = squids[n]
        f, alpha = transmon_levels(ej_eff[n], ec_cap[n])
        print(f"  {n:<4}  {EC_GHZ_FF / ec_cap[n]:7.1f} {c_needed[n]:7.1f}     {f:6.3f}  {s['freq_ghz']:6.3f}"
              f"    {alpha * 1e3 * anharmonicity_hfss_factor:5.0f}")

    def g_mhz(a, b, factor):
        i, k = names.index(a), names.index(b)
        G = 8 * EC_GHZ_FF * cinv[i, k] * factor  # GHz, on n_a n_b
        return G * n01(ej_eff[a], ec_cap[a]) * n01(ej_eff[b], ec_cap[b]) * 1e3

    g = {"Q0-TC0": g_mhz("Q0", "TC0", cap_g_factor), "TC0-Q1": g_mhz("TC0", "Q1", cap_g_factor),
         "Q1-TC1": g_mhz("Q1", "TC1", cap_g_factor), "TC1-Q2": g_mhz("TC1", "Q2", cap_g_factor),
         "Q0-Q1": g_mhz("Q0", "Q1", cap_g_direct_factor), "Q1-Q2": g_mhz("Q1", "Q2", cap_g_direct_factor)}
    print("\\nCouplings g (MHz), calibrated; first run = the 2026-11-26 HFSS fit:")
    for pair, v in g.items():
        print(f"  {pair:<7} {v:6.2f}   (first run {reference_g_mhz[pair]:.2f})")
    print(f"  mean qubit-coupler g: TC0 {(g['Q0-TC0'] + g['TC0-Q1']) / 2:.2f} (target {target_g_mhz['TC0']}), "
          f"TC1 {(g['Q1-TC1'] + g['TC1-Q2']) / 2:.2f} (target {target_g_mhz['TC1']})")
    print(f"  coupling capacitances: Q0-TC0 {-rows['Q0']['TC0']:.2f}, TC0-Q1 {-rows['TC0']['Q1']:.2f}, "
          f"Q1-TC1 {-rows['Q1']['TC1']:.2f}, TC1-Q2 {-rows['TC1']['Q2']:.2f}, "
          f"Q0-Q1 {-rows['Q0']['Q1']:.3f}, Q1-Q2 {-rows['Q1']['Q2']:.3f} fF")
''')

h = src(18)
h = sub(h, "    eig.sim.run(name=sim_name, components=elements + heads + lines, open_terminations=[],",
        "    # AEDT design name carries the run tag (run2_Q0_TC0_Q1_hfss); the CSVs keep\n"
        "    # the plain label, which scqubits_analysis.ipynb parses for the element names.\n"
        "    eig.sim.run(name=f\"{hfss_run_tag}_{sim_name}\", components=elements + heads + lines, open_terminations=[],")
h = sub(h, "    eig.sim.plot_convergences()\n",
        "    eig.sim.plot_convergences()\n"
        "    # pyEPR writes its convergence table to the working folder under one fixed\n"
        "    # name (overwritten by every run); keep this run's copy with its results.\n"
        "    if os.path.exists(\"hfss_eig_f_convergence.csv\"):\n"
        "        os.makedirs(hfss_results_dir, exist_ok=True)\n"
        "        os.replace(\"hfss_eig_f_convergence.csv\",\n"
        "                   os.path.join(hfss_results_dir, f\"{sim_name}_eig_f_convergence.csv\"))\n")
put(18, h)

out = D + r"\qubit_coupler_second_run.ipynb"
json.dump(nb, open(out, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
with open(out, "a", encoding="utf-8") as fh:
    fh.write("\n")
print("wrote", out)
