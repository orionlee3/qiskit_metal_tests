# Proposed changes to qubits_couplers.ipynb

Written 2026-11-24. Not yet applied: the notebook was running HFSS when these were proposed.

## 1. Update the HFSS C_sigma calibration factors (Design parameters cell)

From `hfss_results_11_23/qubits_couplers/scqubits/retune.csv` (scqubits_analysis.ipynb), every element came out above its target (qubits +89 to +111 MHz, couplers +145 to +168 MHz). The per-element factors that would put each one on target average to:

```python
qubit_csigma_hfss_factor = 1.073 * hfss_eps_scale    # was 1.12
coupler_csigma_hfss_factor = 1.082 * hfss_eps_scale  # was 1.14
```

| Element | HFSS f (GHz) | Target | Off by (MHz) | C_sigma change needed | Factor it implies |
|---|---|---|---|---|---|
| Q0 / Q4 | 5.139 | 5.05 | +89 | +4.2 fF (+3.7 %) | 1.0789 |
| Q1 / Q3 | 4.902 | 4.80 | +102 | +5.6 fF (+4.4 %) | 1.0709 |
| Q2 | 4.661 | 4.55 | +111 | +7.1 fF (+5.1 %) | 1.0643 |
| TC0 / TC3 | 6.745 | 6.60 | +145 | +6.0 fF (+4.5 %) | 1.0875 |
| TC1 / TC2 | 6.518 | 6.35 | +168 | +7.8 fF (+5.5 %) | 1.0773 |

Notes:

- **Convergence:** the runs stopped at 19-22 passes with frequencies still rising 2-4 MHz per pass (estimated 4-18 MHz still to go). Allowing for that gives roughly **1.069 (qubits)** and **1.078 (couplers)**. Rerun scqubits_analysis.ipynb with `retune_with_extrapolation = True` for its estimate, or tighten the HFSS convergence.
- **One factor doesn't fit all:** larger pads need a smaller factor (Q2 1.064, Q0 1.079), so individual qubits will remain about ±5-10 MHz off.
- **Not all capacitance:** the fitted C_sigma values are close to design. The fitted effective E_J is 3.0-3.6 % above design in every run (`element_fits.csv`), and the new factors make up for that through C. Check against the next HFSS run.
- **Couplings:** about 5 % more C_sigma lowers g by about 2-3 %. Re-simulate once after the change.
- In scqubits_analysis.ipynb, `qubit_csigma_hfss_factor` / `coupler_csigma_hfss_factor` must match the run being analysed: leave them at 1.12 / 1.14 for the 11_23 results, and set them to 1.073 / 1.082 for runs made after this change (a comment in its Settings cell says so).

**Status: applied 2026-11-24** (backups `*.bak_2026-11-24.ipynb`).

## 2. Keep the claw head clear of the junction sheet (cell 14, SQUID layout / rule check)

**Symptom:** HFSS warning `Boundary 'Lj_Lj_Q1_rect_jj' and Boundary 'PerfE' overlap`.

**Cause:** `ClawHead` takes its island-side edge from `squid_origin_um`, which snaps the island edge to the 50 nm base-metal grid. The junction sheet `rect_jj` starts at the true arm tip. Where the snap rounds into the gap, the head's PerfE overlaps the Lj sheet:

| Element | Gap (true → snapped, um) | Overlap |
|---|---|---|
| Q0 / Q4 | 33.925 → 33.95 (rounds into the arm) | none |
| Q1 / Q3 | 31.115 → 31.10 | 15 nm |
| Q2 | 27.82 → 27.80 | 20 nm |
| Couplers | 15.00 (on grid) | none |

**Effect:** negligible: about 0.05 % of the sheet length, about 1 MHz at most. Current results are fine; this just removes the warning.

**Change:** in cell 14, inside the `for _, row in design.qgeometry.tables["junction"].iterrows():` loop:

```python
    x0, y0, x1, y1 = affinity.translate(geo["island_head"], *origin).bounds
    x1 = min(x1, row.geometry.coords[0][0] * 1e3)  # stop at the unsnapped arm tip, clear of rect_jj
    ClawHead(design, f"{name}_claw", options=dict(rect_um=f"{x0} {y0} {x1} {y1}"))
```

The GDS base metal comes from `m1_add`, not from `ClawHead`, so the written layout is unchanged. Only the HFSS and capacitance-check geometry lose the sliver.

**Status: applied 2026-11-24** (backup `qubits_couplers.bak_2026-11-24b.ipynb`).


## 3. Frequency plan and coupler retune for idle ZZ (revised 2026-11-24)

Supersedes the earlier "lower everything by C, then widen one shared coupler finger" plan.

**Status: applied 2026-11-24, as option C by the C_sigma route** (not the fixed-pad version described below). qubit_freqs_ghz = [5.00, 4.75, 4.50, 4.75, 5.00]; coupler_freqs_ghz = [6.45, 6.50, 6.50, 6.45], pads resized by the new calibration factor, one shared coupler finger; coupler_insertion_overrides_um = {"TC0": 112, "TC3": 112} (first guess); hfss_degenerate_mhz 50 -> 40 so TC0_Q1_TC1 tests the real 50 MHz stagger. With coupler pads enlarged by the C route, g is about 10 % weaker than with fixed pads, so the model's ZZ minima sit at about 6.43 GHz (Q1-Q2) and 6.67 GHz (Q0-Q1, current insertion); TC0/TC3 need about 5 % weaker g to reach about 6.4-6.5 GHz. The fixed-pad tables below put the minima higher (7.19 / 6.66 GHz). Caveat: the coupler C_sigma table was measured at 120 um insertion, so TC0/TC3 at 112 um will come out above 6.45 GHz. Backups: qubits_couplers.bak_2026-11-24c.ipynb (before the plan), .bak_2026-11-24d.ipynb (before the threshold change).

### Constraints

- Readout resonators: 7.2-8.0 GHz. Coupling to the qubits pulls them down by only a few MHz at these detunings; the claw's loading capacitance is the larger shift, and the resonator simulation already includes it.
- Qubits: 4.5-5.0 GHz.
- Couplers: at or below 6.5 GHz, a **soft** limit (keeps them at least 700 MHz below readout).
- Keep the coupler pads (bar widths) as they are, so the qubit-coupler coupling g stays the same. Retune the couplers through their junctions, with a separate finger size for TC0/TC3 and for TC1/TC2.

### Qubits: C_sigma route, 5.00 / 4.75 / 4.50 / 4.75 / 5.00 GHz

This is the same 250 MHz V moved down 50 MHz so Q0/Q4 sit inside the band. The qubit finger is already at the DFM width (0.205 um against 0.200), so the qubits can only move through their pads. That is the calibration-factor change (section 1) together with `qubit_freqs_ghz = [5.00, 4.75, 4.50, 4.75, 5.00]`. The qubit pads grow about 4-6 %, which lowers g by about 2-3 % (included in the model below).

### Couplers: pads fixed, finger per group

Model: fitted three-element models from `scqubits/element_fits.csv`. The qubits are retuned by E_C to the frequencies above, the coupler E_C is left unchanged, and the charge couplings are scaled as E_C,i * E_C,j. The coupler E_J is then swept, with E_J proportional to finger width and finger 0.395 um equal to the HFSS run. Script: `zz_junction.py` in the Claude scratchpad.

With the coupler pads kept, g stays strong (TC0: 66/69 MHz, TC1: 73/75 MHz), so the ZZ minima sit **higher** than in the earlier C-route estimate:

| | ZZ minimum at | ZZ there |
|---|---|---|
| Q0-Q1 (TC0/TC3) | **7.19 GHz** | -0.25 kHz |
| Q1-Q2 (TC1/TC2) | **6.66 GHz** | -0.53 kHz |

Coupler maximum frequency and ZZ there (idle at the flux sweet spot), by finger:

| Finger (um) | TC0/TC3 f_max | ZZ Q0-Q1 | TC1/TC2 f_max | ZZ Q1-Q2 |
|---|---|---|---|---|
| 0.370 | 6.53 | -5.4 kHz | 6.31 | -2.6 kHz |
| 0.380 | 6.62 | -3.7 | 6.40 | -1.6 |
| 0.390 | 6.71 | -2.5 | 6.48 | -1.0 |
| 0.395 (now) | 6.75 | -2.0 | 6.52 | -0.78 |
| 0.405 | 6.84 | -1.3 | 6.61 | -0.57 |

**TC1/TC2:** keep the finger at **0.395 um**: f_max about 6.52 GHz, ZZ about -0.8 kHz. Use 0.390 (6.48 GHz, -1.0 kHz) to stay strictly under 6.5. The minimum is broad, so either is fine.

**TC0/TC3: junction alone can't reach good ZZ below 6.5 GHz.** A junction only moves the coupler along this curve; where the minimum sits is set by the ratio of direct to qubit-coupler coupling (Q0-Q1 has the smaller direct g, 2.5 against 3.2 MHz). The options:

| Option | TC0/TC3 | Idle ZZ Q0-Q1 | Cost |
|---|---|---|---|
| A. Junction only, at the soft limit | finger 0.370, f_max 6.53 | -5.4 kHz | poor ZZ |
| B. Junction only, past the soft limit | finger 0.405, f_max 6.84 | -1.3 kHz | 340 MHz over the limit, 360 MHz from 7.2 GHz readout. Put the Q0/Q1/Q3/Q4 resonators at the top of the band |
| C. Weaker TC0/TC3 coupling | shorter `coupler_insertion_um` on TC0/TC3 only (g about 13 % weaker, about 58/60 MHz); finger set for f_max about 6.5 | about -0.5 to -0.7 kHz (est.) | slower CZ on the edge pairs (g_eff about g^2); needs an HFSS iteration to find the insertion |

**Recommended: C**, with TC1/TC2 unchanged (option C for TC0/TC3 only). The TC1/TC2 pads, and so the coupling around Q2, stay as they are. Only the two edge couplers lose about 13 % of g, and every coupler stays near 6.5 GHz. If an extra geometry iteration isn't wanted, B is the fallback: no geometry change, -1.3 kHz.

Idle separation: with C, TC0 idles near 6.5 and TC1 near 6.5. Both couple to Q1 (and Q3), so check in the re-run that they don't hybridise (largest junction participation above 0.8 in TC0_Q1_TC1). If they do, set TC0/TC3 about 100-150 MHz lower (ZZ minimum about 6.4 needs g about 15-16 % weaker) or TC1/TC2 at 0.405 (6.61 GHz).

### How to implement in qubits_couplers.ipynb

1. `qubit_freqs_ghz = [5.00, 4.75, 4.50, 4.75, 5.00]`.
2. Couplers: stop sizing the pads from `coupler_freqs_ghz`. **Pin the bar widths** at the 11_23 values (TC0/TC3 11.02 um, TC1/TC2 14.89 um). Otherwise the new calibration factor (section 1) would resize them. Then set the finger per group instead of one shared `junction_set("TC", ...)`:
   ```python
   coupler_bar_width_um = {"TC0": 11.02, "TC1": 14.89, "TC2": 14.89, "TC3": 11.02}   # fixed pads
   coupler_finger_um    = {"TC0": 0.370, "TC1": 0.395, "TC2": 0.395, "TC3": 0.370}   # TC0/TC3: set after the insertion change
   ```
   E_J, L_J, C_j (`Lj_TC*`, `Cj_TC*` in HFSS) come from each finger. The printed table should show the predicted f_max from the HFSS-calibrated C_sigma at that bar width.
3. Option C: make `coupler_insertion_um` per coupler (e.g. a dict), shorten TC0/TC3, re-run Q0_TC0_Q1 and TC0_Q1_TC1 in HFSS, rerun scqubits_analysis.ipynb, then set the TC0/TC3 finger from the new fit. Shortening the bars also lowers the coupler's C_sigma (raises its frequency), so the finger will come down.
4. Update the parameters-cell comment on coupler frequencies: it says the ZZ minimum is near 6.5 / 6.2 GHz from a 5-mode model. The HFSS-fitted model puts it at 7.19 / 6.66 GHz with the current geometry.

### Caveats

- These are model numbers from unconverged HFSS runs, fitted from three-element models that leave out the second coupler next to Q1/Q2/Q3. The direct coupling, which sets where the minimum falls, is the least certain fitted number. Re-simulate before freezing any finger.
- The 5 nm finger grid is about 1.3 % E_J, roughly 40-45 MHz per step on the couplers.
- Fab: global Jc spread (about ±15 %) shifts every junction together. Couplers can only tune down, so if the junctions come out small, a coupler designed right at its ZZ minimum ends up below it. With idle at f_max the design has no headroom; consider a finger one or two grid steps above these values and idle slightly biased down.

## 4. Weaker qubit-coupler coupling on all couplers (2026-11-25)

**Why:** the 2026-11-24 HFSS run (`hfss_results/qubits_couplers`, fitted in scqubits_analysis.ipynb) puts the idle ZZ minimum at **7.04 GHz (Q0-Q1)** and **7.20 GHz (Q1-Q2)**. That is above the couplers' tuning range, which tops out at about 6.5 GHz, and a coupler can only tune down. The qubit-coupler coupling is too strong (g 72-81 MHz) compared with the direct qubit-qubit coupling (3.1-3.3 MHz). At the couplers' actual maxima (TC0 6.58, TC1 6.52 GHz) the idle ZZ is about **-6.4 / -6.6 kHz**. Moving the minimum down needs a weaker g.

**Change:** shorter insertion on every coupler, for about 11-12 % less g. That is a rough estimate of about 1 % of g per um, so expect one more iteration.

| | Before | Now |
|---|---|---|
| TC1 / TC2 (`coupler_insertion_um`) | 120 um | **107 um** |
| TC0 / TC3 (`coupler_insertion_overrides_um`) | 112 um | **100 um** |

The insertions are still a palindrome, so `hfss_use_mirror_symmetry` holds (cell 18 asserts it). `coupler_freqs_ghz` is unchanged at [6.45, 6.50, 6.50, 6.45].

**Results folder:** `hfss_results_dir` is now `hfss_results/qubits_couplers_YYYY-MM-DD` (date only, from `datetime.date.today()`). Every CSV the notebook writes goes there: junctions, modes, chi, convergence, and the summaries. The notebook has no skip-if-exists or resume logic, so a rerun on the same day writes into the same folder and overwrites the files of the runs it repeats. Files from runs it does not repeat stay in the folder. The old `hfss_results/qubits_couplers` (2026-11-24 run) is untouched. scqubits_analysis.ipynb now defaults to the most recent dated folder (sorted by name). An older run is selected by setting `results_dir`, and its `scqubits/` output goes inside whichever folder it reads.

**Open: coupler frequency compensation.** The coupler bar width is sized from `coupler_csigma_vs_bar_width_ff`, which was measured with every coupler at 120 um. Insertion does not enter that sizing, so shorter bars land high. In the 2026-11-24 run, TC0 at 112 um came out at 6.58 GHz (+128 MHz) and TC1 at 120 um at 6.52 GHz (+20 MHz). That is about 13-14 MHz per um shorter, or about 0.6 fF of C_sigma per um as HFSS sees it. Extrapolating linearly with `coupler_freqs_ghz` unchanged:

| | Insertion | Target | Estimated f_max | Off by |
|---|---|---|---|---|
| TC0 / TC3 | 100 um | 6.45 | ~6.75 GHz | ~+300 MHz |
| TC1 / TC2 | 107 um | 6.50 | ~6.70 GHz | ~+200 MHz |

These numbers are uncertain by about ±50 MHz, since they extrapolate one 8 um data point. The couplers' order would also flip, with TC0 about 50 MHz above TC1. Uncompensated, they would sit near the 6.7 GHz the weaker g is meant to bring the ZZ minimum down to, but about 200-250 MHz over the 6.5 GHz soft limit. The options, still to be decided:

- Lower `coupler_freqs_ghz` by the expected offset, so the pads grow to make up for it. About 13 fF more on TC0/TC3 needs bars roughly 6 um wider, which also strengthens g a little.
- Re-measure the coupler C_sigma table at 107 / 100 um with capacitance.py. A table per insertion is needed, since TC0/TC3 and TC1/TC2 now differ.
- Run cell 16 (`run_capacitance_check`, which probes TC0 and TC1 on the built layout) before HFSS, and correct from its f_max.
