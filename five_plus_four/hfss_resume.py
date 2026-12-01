"""Resume a crashed HFSS run of qubits_couplers.ipynb inside the SAME kernel.

Run it in the notebook's live kernel, after the crash, with

    %run -i hfss_resume.py

then re-run the HFSS cells from the qubit-coupler-qubit cell down (cells 19-23:
Q-TC-Q, TC-Q-TC, array, elements-by-run, save). It needs the names cell 18
defined (run_epr, get_run, hfss, hfss_results, ...) and does not rebuild the
design or start a new AEDT project.

What it changes: `run_epr` is wrapped so that, for each run,
  1. a run already in hfss_results is reused (as before, via get_run);
  2. a run whose <run>_modes.csv is already in hfss_results_dir is loaded from
     the CSVs instead of simulated;
  3. a run whose design <run>_hfss already exists in the attached AEDT project
     is NOT re-rendered: the notebook attaches to it, solves its existing setup
     only if it has no solution yet (so a solve you restarted in AEDT is used
     as is, with the setup it has there), then does the usual EPR, convergence
     and CSV output;
  4. anything else runs as normal (render + solve), in the same AEDT project.

If you restart a solve in the AEDT GUI, let it finish before re-running the
cells; otherwise the notebook will start its own Analyze on that design.
"""
import os

import pandas as pd
from qiskit_metal.analyses.simulation.eigenmode import EigenmodeSim

# The crashed run's results folder. hfss_results_dir is computed from today's
# date in the parameters cell, so pin it in case that cell is re-run.
hfss_results_dir = "hfss_results/qubits_couplers_2026-11-30"
RESUME_PROJECT = "qubits_couplers_hfss_8"

if "_run_epr_fresh" not in globals():
    _run_epr_fresh = run_epr  # the notebook's own run_epr, kept once


def _detuned(sim_name, elements):
    """Same detuning rule as run_epr (hfss_degenerate_mhz), for CSV loads."""
    targets = {n: squids[n]["freq_ghz"] for n in elements}
    out = {}
    for k, name in enumerate(elements):
        if any(abs(targets[name] - targets[e]) * 1e3 < hfss_degenerate_mhz for e in elements[:k]):
            out[name] = squids[name]["lj_nh"] * (1 + hfss_degenerate_lj_detune)
    return out


def _load_csv_result(sim_name, qubit_ids, coupler_ids):
    path = lambda kind: os.path.join(hfss_results_dir, f"{sim_name}_{kind}.csv")
    if not os.path.exists(path("modes")) or not os.path.exists(path("chi")):
        return None
    r = dict(
        modes=pd.read_csv(path("modes"), index_col=0),
        chi=pd.read_csv(path("chi"), index_col=0),
        sim_name=sim_name,
        detuned=_detuned(sim_name, [f"Q{i}" for i in qubit_ids] + [f"TC{i}" for i in coupler_ids]),
    )
    if os.path.exists(path("chi_first_order")):
        r["chi_first_order"] = pd.read_csv(path("chi_first_order"), index_col=0)
    if os.path.exists(path("convergence")):
        r["convergence"] = pd.read_csv(path("convergence"), header=[0, 1], index_col=0)
    print(f"\n{sim_name}: loaded from {hfss_results_dir} (already done, not re-simulated)")
    print(r["modes"].round(4).to_string())
    return r


def _attach_existing_run_sim(sim_name):
    """A stand-in for EigenmodeSim.run_sim: attach to the existing design and
    solve it only if it has no solution."""
    design_name = f"{sim_name}_hfss"

    def run_sim(self, *args, **kwargs):
        r = self.renderer
        r.activate_ansys_design(design_name, "eigenmode")
        r.activate_ansys_setup("Setup")
        setup = r.pinfo.setup
        solved = len(setup.get_solutions().list_variations() or ()) > 0
        if solved:
            print(f"{design_name}: using the solution already in AEDT (not re-solved)")
        else:
            print(f"{design_name}: no solution in AEDT; solving its existing setup "
                  "(settings as saved in AEDT)")
            setup.analyze()
        self.sim_setup_name = "Setup"
        self.compute_convergences()
        return design_name, "Setup"

    return run_sim


def run_epr(sim_name, qubit_ids, coupler_ids):
    r = _load_csv_result(sim_name, qubit_ids, coupler_ids)
    if r is not None:
        return r
    if f"{sim_name}_hfss" not in hfss.pinfo.project.get_design_names():
        return _run_epr_fresh(sim_name, qubit_ids, coupler_ids)
    original_run_sim = EigenmodeSim.run_sim
    original_plot = EigenmodeSim.plot_convergences

    def plot(self, *a, **k):
        try:
            return original_plot(self, *a, **k)
        except Exception as e:  # e.g. "no numeric data to plot"
            print(f"  (convergence plot skipped: {e})")

    EigenmodeSim.run_sim = _attach_existing_run_sim(sim_name)
    EigenmodeSim.plot_convergences = plot
    try:
        return _run_epr_fresh(sim_name, qubit_ids, coupler_ids)
    finally:
        EigenmodeSim.run_sim = original_run_sim
        EigenmodeSim.plot_convergences = original_plot


# Check we are attached to the crashed run's project, and say what is there.
_project = hfss.pinfo.project.name
assert _project == RESUME_PROJECT, (
    f"Attached to AEDT project {_project!r}, expected {RESUME_PROJECT!r}. "
    "Open it in AEDT and re-attach (hfss.options.project_name = "
    f"{RESUME_PROJECT!r}; hfss.start(force=True)) before resuming."
)
print(f"Resuming in AEDT project {_project}; results to {hfss_results_dir}")
print(f"  Designs in AEDT: {', '.join(hfss.pinfo.project.get_design_names())}")
print(f"  Already in this kernel: {', '.join(hfss_results) or 'none'}")
print("Now re-run the HFSS cells from the qubit-coupler-qubit cell down.")
