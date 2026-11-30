# Handoff: five_plus_four run 2 (ZZ-cancelling geometry)

Status as of 2026-11-29. Folder: `Orion/qiskit_metal_tests/five_plus_four`.
Python environment: `C:\Users\Crow104\anaconda3\envs\qiskit_metal_env\python.exe`
(quantum-metal 0.9.0, scqubits, pyEPR; the Metal GUI is broken there, which doesn't matter).

## 1. What we want

The chip is a chain of 5 transmon qubits with a tunable coupler between each pair:
Q0–TC0–Q1–TC1–Q2–TC2–Q3–TC3–Q4. Every element is flux tunable through a symmetric
SQUID. The design is mirror symmetric about Q2.

**Goal: static ZZ between neighbouring qubits can be set to exactly zero at some
coupler flux in the coupler's tunable range.** At minimum, |ZZ| must stay under about
20 kHz despite fab spread. The qubit–qubit coupling must also stay strong (comparable
to run 1), so two-qubit gates stay fast when the coupler is tuned away from the
ZZ-off point.

### Physics that drives the design

- **Coupling.** The effective qubit–qubit coupling is
  g_eff = g_direct + (g1·g2/2)·(1/Δ1 + 1/Δ2 − 1/Σ1 − 1/Σ2) (Yan et al. 2018).
  - g_direct is the capacitive qubit–qubit coupling across the coupler, about 3 MHz.
  - The second term is mediated by the coupler; it is negative with the coupler above the qubits.
  - The coupler idles at its maximum frequency, the flux sweet spot.
- **ZZ needs a true zero, not just a minimum.**
  - Non-straddling regime, |Δqq| > |α| (run 1 had Δ = 230–250 MHz and α ≈ −150 MHz): ZZ never changes sign as the coupler tunes. It only has a minimum. Run 1 idled at −6 to −7 kHz and had no zero.
  - Straddling regime, |Δqq| < |α|: the |11⟩–|20⟩/|02⟩ contribution flips sign, so ZZ crosses zero at some coupler frequency.
  - **Run 2 therefore puts neighbouring qubits 90 MHz apart, inside α ≈ −125 to −135 MHz.**
- **Collisions to avoid.**
  - Δqq ≈ 0 gives |01⟩–|10⟩ swaps.
  - Δqq ≈ |α| gives |11⟩–|20⟩. In the model, a detuning of 130 MHz lands on it (ZZ about +9 to +40 kHz).
  - 60 and 120 MHz still give zeros.
  - TC0 and TC1 are staggered 60 MHz apart so the two couplers on either side of Q1 (and Q3) don't hybridise.
- **Sensitivity.**
  - The position of the ZZ zero moves about 100 MHz in coupler frequency per 1 % change in g_qc. g is the knob that matters; a 2–4 % error in g matters.
  - Coupler insertion sets most of g_qc: about 0.25 % of g per µm in practice (earlier notes say about 1 %/µm, which is wrong).

## 2. Run 2 design (`qubit_coupler_second_run.ipynb`)

**Junctions are frozen.** They are identical to the 2026-11-26 run and must not change.
- Qubit finger 0.200 µm, E_J ≈ 19.87 GHz. Coupler finger 0.395 µm, E_J ≈ 39.24 GHz.
- Jc 0.5 µA/µm², overlap 0.20 µm, MIT LL SQP3.1 Dolan SQUIDs.
- Frequencies are set by the pads only.

| | Run 1 (2026-11-26, HFSS) | Run 2 (design) |
|---|---|---|
| Qubits Q0/Q1/Q2 (Q3 = Q1, Q4 = Q0) | ~5.05/4.80/4.55 target | **4.45 / 4.36 / 4.27 GHz** |
| Couplers TC0/TC1 (TC3 = TC0, TC2 = TC1) | 6.584 / 6.526 GHz | 6.58 / 6.52 GHz |
| Qubit arm width (metal, inside the 89.1 µm pocket) | 23.1 / 29.0 / 35.9 µm | **37.90 / 41.30 / 44.40 µm** |
| Coupler bar width TC0/TC1 | 15.95 / 14.96 µm | **24.85 / 28.30 µm** |
| Coupler insertion TC0/TC1 | 112 / 120 µm | **86.1 / 83.7 µm** |
| Pitch | 0.75 mm | 0.75 mm (unchanged) |
| g_qc mean, TC0/TC1 | 73.2 / 79.1 MHz | 73.2 / 74.9 MHz (TC1 ~5 % lower, deliberately) |
| g_direct Q0–Q1 / Q1–Q2 | 3.06 / 3.23 MHz | 3.13 / 3.19 MHz |
| ZZ at idle | −6.2 / −6.9 kHz, no zero | +4.6 / +1.2 kHz |
| ZZ = 0 at coupler frequency | none | **TC0 6.31 & 6.07 GHz; TC1 6.42 & 6.21 GHz** (`check2.py`) |

- **Why the pitch didn't change.** At first the plan was to shrink the chain. Wider qubit arms raise both g_qc and g_direct on their own, so the pitch stayed at 0.75 mm and the coupler insertion was shortened instead, to bring g_qc back down.
- **Why TC1's g is about 5 % below run 1.** The model needs it lower to place the Q1–Q2 zero inside the tuning range.
- **Weakest point.** The upper Q1–Q2 zero is only about 105 MHz below TC1's maximum frequency. If HFSS shows TC1's g a few percent high, that zero moves above the coupler's maximum. The fix is a few µm less TC1/TC2 insertion. Q0–Q1 has about 270 MHz of margin.
- **DRC rule for arm widths.** The cross gap (89.1 − arm)/2 must land on the 50 nm grid, or the island-contact DRC fails. 44.35 µm failed; 44.40 µm passes.
- **Executed outputs.** All nine SQUIDs pass DRC (49/49 each), and `run2_junctions.gds` was written.

## 3. How the capacitance check works

There are two layers: the in-notebook check, and the offline solve that chose the
geometry.

### 3a. Notebook cell 16 (`run_capacitance_check = True`)

1. **Capacitance matrix.** `capacitance.py: capacitance_rows(design, window, probes, pixel_um, eps_r)`.
   - It rasterises the metal of the built Qiskit Metal design in a window on a square pixel grid. Every separate piece of metal is one conductor; junctions are left out, so each island is its own conductor.
   - It solves for the surface charge with the conductor under one probe at 1 V and all others at 0 V. The method is conjugate gradients with FFT-convolution matvecs, using the Coulomb kernel with ε_eff = (ε_r + 1)/2 for zero-thickness metal on silicon (ε_r = 11.45).
   - The result is the Maxwell capacitance-matrix rows in fF.
   - The probes are the centres of Q0, TC0, Q1, TC1, Q2, TC2. Everything else (claws, lines, ground, cut-off metal) is held at 0 V.
   - Window: x from column − 0.55 to + 0.45 mm; y from Q0 − 0.5 mm to Q2 + 0.9 × pitch.
2. **Inversion.** Symmetrise the 6×6 matrix, add each SQUID's junction capacitance C_j (51 fF/µm² × area) to the diagonal, and invert to get C⁻¹.
3. **Raw parameters.**
   - E_C = 19.37 · C⁻¹_ii GHz (C in fF).
   - Charge coupling G_ij = 8 · 19.37 · C⁻¹_ij GHz, on n_i·n_j.
   - Exchange g = G_ij · ⟨0|n|1⟩_i · ⟨0|n|1⟩_j. The matrix elements come from the transmon charge-basis Hamiltonian (n_cut = 30).
4. **Calibration to HFSS + pyEPR + scqubits.** Each factor is the run 1 scqubits fit divided by `capacitance.py` on the run 1 layout:
   - `cap_ec_factor`, per element: ~0.937–0.946.
   - `cap_ej_factor`, per element: ~1.029–1.037. The effective E_J of each EPR mode is about 3 % above the junction's design E_J; it pairs with the E_C factor.
   - `cap_g_factor`: 0.879 (qubit–coupler).
   - `cap_g_direct_factor`: 0.506 (qubit–qubit). It is about 0.5 partly because HFSS simulates each pair without its other neighbours.
   - TC2 uses TC1's factors (mirror).
5. **Output.** f_max and α for each element (α × 0.96 to match EPR), the C_Σ "now vs needed", and every g, compared against run 1 and the targets.
   - The frequencies are bare, not dressed by the neighbours; dressing moves each by a few MHz.
   - It doesn't compute ZZ; that is the offline model (3c).

**Grid matters.** The calibration factors are only valid on the grid they were measured on.
- At 1.5 µm (about 2 min), the grid can't resolve arm-width changes smaller than a pixel. That reads about ±40 MHz on a qubit, and the per-element factors scatter by 2 %.
- At 0.75 µm (`capacitance_pixel_um = 0.75`, about 25 min), they agree to 1 %.
- **Use 0.75 µm for any decision.** If you change the grid, recalibrate on the run 1 layout at that grid.

Executed result on the run 2 layout (0.75 µm):

| | Result |
|---|---|
| Frequency | Q0 4.451, TC0 6.591, Q1 4.363, TC1 6.521, Q2 4.269, TC2 6.519 GHz |
| α | −132 / −126 / −121 MHz (qubits), −141 / −138 MHz (couplers) |
| g | Q0-TC0 72.85, TC0-Q1 73.57, Q1-TC1 74.42, TC1-Q2 75.40 MHz; direct 3.13 / 3.19 MHz |

### 3b. How the calibration factors were made

1. Rebuild the run 1 layout with `run2_design_tools/geom.py`: `build(pitch_mm=0.75, ins_tc0=112, ins_tc1=120, qarm=(23.126, 29.029, 35.946), cbar=(15.954, 14.962))`.
   - `geom.py` `exec`s the cells of **`qubits_couplers.ipynb`** (cells 2, 4, 6, 8, 9, 11, 12, 14) with these overrides. If that notebook's cells are reordered, `geom.py` breaks.
2. Solve the reference matrix: `cap_matrix(ns, pixel_um=0.75)` → `C_ref_0.75.npy`.
3. Load the run 1 scqubits fits by executing cells 2/4/6/8 of `scqubits_analysis.ipynb` (`lib.py`). Its folder selection picks the newest `hfss_results/*` folder, so make sure that is `qubits_couplers` when recalibrating, or pin it.
4. Each factor is the fit divided by the raw `capacitance.py` value, per run (`model.py: CAL`). The per-element values are in `cal_075.json`.

### 3c. Offline geometry solve and ZZ model (`run2_design_tools/`)

- **`model.py`.**
  - `predict(C)` turns a capacitance matrix into the calibrated (E_J, E_C, G) of each three-element run, using the fitted E_J.
  - `analyse(...)` sweeps the coupler flux 0 → 0.3 Φ0 with the scqubits model `observables(...)` from `scqubits_analysis.ipynb`. It returns f, α, idle ZZ, the ZZ zero crossings (in coupler frequency) and g. Points where state labelling is ambiguous (overlap < 0.6) are dropped.
- **`solve.py`.** An iterative geometry solve, about 105 s per iteration at 1.5 µm.
  - It takes a damped (0.6) Newton step on each pad width, from frequency error → E_C → C via C-vs-width tables.
  - It takes a secant step on the coupler insertion against ln(g).
  - It stops at frequencies within 5 MHz and g within 1 %. History is in `solve_log.txt`.
  - The final answer was then refined by hand at 0.75 µm (`fine*.py`, `check2.py`) → `solved.json`.
- **`check2.py`.** Recomputes the ZZ sweep for the final 0.75 µm matrix (`C_new2_0.75.npy`) and writes `sweep_final_*.csv` (flux, fQa, fC, fQb, ZZ_kHz, αa, αb). Run it with the `qiskit_metal_env` Python.
- **`make_nb.py`.** The script that originally generated `qubit_coupler_second_run.ipynb`. **Don't regenerate the notebook with it**: the notebook has been edited since. Edit the notebook directly.

## 4. HFSS status

**Setup.**
- HFSS eigenmode + pyEPR, three elements per simulation, using the mirror symmetry.
- Four runs: Q0_TC0_Q1, Q1_TC1_Q2, TC0_Q1_TC1, TC1_Q2_TC2.
- Enable with `run_hfss_coupler_epr = True` and `run_hfss_qubit_epr = True`.
- Outputs are tagged by `hfss_run_tag`: the project `{tag}_qubits_couplers_hfss.aedt`, the designs `{tag}_Q0_TC0_Q1_hfss`, and the results folder `hfss_results/{tag}_{date}/`.
- The result CSVs keep plain names such as `Q0_TC0_Q1_*.csv`, because `scqubits_analysis.ipynb` parses `run.split("_")`.

**First attempt `run2_pass1` (2026-11-28) crashed.**
- The convergence target was 0.02 % on 3 passes in a row, with 60 passes allowed.
- The real modes (4.517 / 4.652 / 6.750 GHz, junctions as linear inductors) crept up about 1 MHz per pass, about 0.022 %, so the target was never met.
- At pass 29 (2.8M tets) HFSS returned spurious modes at 2.3–2.8 GHz, just above the 2.135 GHz search floor.
- At pass 31 (4.2M tets) the matrix solve failed after 8 h 43 min ("Engine Detected Error").
- Nothing from it is usable. Run 1 only just passed the same target because its qubits sat higher, near 4.9 GHz.

**Fix, in the notebook file on disk:**

| Setting | Before | Now |
|---|---|---|
| `hfss_max_delta_f` | 0.02 | 0.03 |
| `hfss_min_converged` | 3 | 2 |
| `hfss_max_passes` | 60 | 30 |
| Search floor (`min_freq_ghz`) | 0.5 × lowest frequency | 0.75 × lowest frequency |
| `hfss_run_tag` | `run2` | `run2_pass2` |

On the run 2 history, the new target stops HFSS at about pass 22, near where run 1 stopped, so the mesh density stays comparable with the run 1 calibration. A copy of the notebook from before this fix is in the session scratchpad (temporary).

**⚠ Check at handoff.** On 2026-11-29 at 21:50 a new HFSS run started with the **old tag `run2_pass1`** (`run2_pass1_qubits_couplers_hfss_2.aedt`, `hfss_results/run2_pass1_2026-11-29`). The notebook open in VS Code probably still has the old settings in memory and hasn't reloaded the fixed file from disk. Before trusting that run:
- Check the parameters cell in the editor: 0.03 / 2 / 30, the 0.75× floor, and tag `run2_pass2`.
- If the run is on the old settings, stop it, reload the notebook from disk (or re-apply the table above), restart the kernel, and run again.

**Clean-up (not done).** `run2_pass1_qubits_couplers_hfss.aedt*` and its `.aedtresults` folder (about 7 GB) are junk.

## 5. Next steps

1. Let the HFSS run finish with the fixed settings: about 1–1.5 h per simulation, 4 simulations.
2. Run `scqubits_analysis.ipynb`. It picks up the newest `hfss_results/*` folder.
3. Check:
   - fitted frequencies against 4.45 / 4.36 / 4.27 and 6.58 / 6.52 GHz;
   - g_qc against 73.2 / 75.1 MHz;
   - g_direct of about 3.1 MHz;
   - that each pair's ZZ sweep has a sign change below the coupler's maximum, with the Q1–Q2 zero having the least margin.
4. If a zero is missing or too close to idle:
   - Reduce the insertion of that coupler (TC1/TC2 for Q1–Q2). About 0.25 % of g per µm, and the zero moves about 100 MHz per 1 % of g.
   - Re-solve the pads to restore the frequencies, with the 0.75 µm check.
   - Update `cap_*` factors with the run 2 fit if it disagrees with the run 1 calibration by more than about 1 %.
5. Keep the junctions fixed, the chain mirror symmetric (TC0 = TC3, TC1 = TC2, Q0 = Q4, Q1 = Q3), and arm widths on the 50 nm gap grid.

## 6. File map

| File | What it is |
|---|---|
| `qubit_coupler_second_run.ipynb` | Run 2 layout, junctions, capacitance check (cell 16), HFSS (cell 18 onward); all parameters in cell 4 |
| `qubits_couplers.ipynb` | Run 1 notebook. Its saved parameters (insertion 107/100 µm) do **not** match the 2026-11-26 run (112/120 µm) |
| `hfss_results/qubits_couplers/` | Run 1 HFSS results, the calibration reference; older scqubits outputs are in `scqubits_bak_2026-11-25/` |
| `scqubits_analysis.ipynb` | Fits E_J/E_C/G to each HFSS run, then sweeps the coupler flux for ZZ; reads the newest results folder |
| `capacitance.py` | FFT + conjugate-gradient capacitance solver |
| `run2_design_tools/` | Copies of the offline solve and model scripts, with paths fixed to this folder |
| `run2_junctions.gds` | Run 2 junction layout (QM1 5/0, QSE1 20/0, QSE1_device 60/0) |
