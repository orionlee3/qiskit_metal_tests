"""Build the qubits_couplers layout for given knobs and solve its capacitance matrix."""
import json, os, io, contextlib, time
import numpy as np
NBDIR = r"C:\Users\Crow104\Desktop\Orion\qiskit_metal_tests\five_plus_four"
SCR = os.path.dirname(os.path.abspath(__file__))
os.chdir(NBDIR)
import sys; sys.path.insert(0, NBDIR)
import matplotlib; matplotlib.use("Agg")
_nb = json.load(open("qubits_couplers.ipynb", encoding="utf-8"))
CELL = lambda i: "".join(l for l in _nb["cells"][i]["source"] if not l.startswith("%"))
NAMES = ["Q0", "TC0", "Q1", "TC1", "Q2", "TC2"]

def build(pitch_mm=0.75, ins_tc0=112, ins_tc1=120, qarm=(23.126, 29.029, 35.946),
          cbar=(15.954, 14.962), qfinger=0.200, cfinger=0.395, extra=None, quiet=True):
    ns = {}
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        exec(CELL(2), ns); exec(CELL(4), ns)
        ns.update(qubit_pitch_mm=pitch_mm, coupler_insertion_um=ins_tc1,
                  coupler_insertion_overrides_um={"TC0": ins_tc0, "TC3": ins_tc0},
                  junction_layout_gds=os.path.join(SCR, "tmp_junctions.gds"))
        if extra: ns.update(extra)
        exec(CELL(6), ns)
        ns["qubit_arm_widths_um"] = [qarm[0], qarm[1], qarm[2], qarm[1], qarm[0]]
        ns["coupler_bar_widths_um"] = [cbar[0], cbar[1], cbar[1], cbar[0]]
        for n, s in ns["squids"].items():
            s["finger_um"] = qfinger if n.startswith("Q") else cfinger
        for i in (8, 9, 11, 12, 14):
            exec(CELL(i), ns)
    if not quiet: print(out.getvalue())
    return ns

def cap_matrix(ns, pixel_um=1.5):
    from capacitance import capacitance_rows
    x0, p = ns["qubit_column_x_mm"], ns["qubit_pitch_mm"]
    qy = ns["qubit_y"]
    probes = {"Q0": (x0, qy(0)), "Q1": (x0, qy(1)), "Q2": (x0, qy(2)),
              "TC0": (x0, (qy(0)+qy(1))/2), "TC1": (x0, (qy(1)+qy(2))/2), "TC2": (x0, (qy(2)+qy(3))/2)}
    window = (x0 - 0.55, x0 + 0.45, qy(0) - 0.5, qy(2) + p * 0.9)
    t = time.time()
    rows = capacitance_rows(ns["design"], window, probes, pixel_um=pixel_um, eps_r=ns["substrate_eps_r"])
    C = np.array([[rows[a][b] for b in NAMES] for a in NAMES])
    C = (C + C.T) / 2
    return C, time.time() - t
