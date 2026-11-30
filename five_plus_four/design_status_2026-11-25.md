# Design status: 2026-11-25

## Goal (settled)

**Minimise crosstalk.** Put the ZZ minimum at the coupler idle point. The coupler idles at its maximum frequency, which is the flux sweet spot, so flux noise is suppressed there.

Gate speed is secondary for now.

Constraints:

| Element | Range |
|---|---|
| Qubits | 4.5–5.0 GHz |
| Couplers | ≤ 6.5 GHz (soft limit) |
| Readout | 7.2–8.0 GHz |

## Last HFSS run (`hfss_results/qubits_couplers`, insertions 120 / 112 µm)

| | Q0–Q1 (via TC0) | Q1–Q2 (via TC1) |
|---|---|---|
| Qubit frequencies | 4.997 / 4.768 GHz | 4.768 / 4.533 GHz |
| Coupler maximum frequency | 6.58 GHz | 6.52 GHz |
| Qubit–coupler g | 71.9 / 75.0 MHz | 77.8 / 80.9 MHz |
| Direct qubit–qubit g | 3.08 MHz | 3.26 MHz |
| Effective g at idle | −0.58 MHz | −0.68 MHz |
| **Idle ZZ** | **−6.4 kHz** | **−6.6 kHz** |
| ZZ minimum is at | 7.04 GHz | 7.20 GHz |
| Parametric g, coupler swung to 5.5 GHz | ~1.4 MHz (iSWAP ~180 ns) | ~1.0 MHz (~250 ns) |

- **Qubits:** the calibration factors (1.073 for qubits, 1.082 for couplers) put them on target.
- **Problem:** the ZZ minimum sits above the coupler maximum frequency. Flux only lowers a coupler's frequency, so ZZ can't be cancelled.
- **Cause:** the qubit–coupler g is about 10 % too strong compared with the direct coupling. Widening the qubit pads raised g rather than lowering it.

## Fix in progress

1. **Shorter insertion on all couplers.**
   - TC1/TC2: 120 → **107 µm**. TC0/TC3: 112 → **100 µm**.
   - This gives about 10 % weaker g, so the ZZ minimum moves to about 6.45 GHz and idle ZZ drops below 1 kHz.
   - Status: **done** in `qubits_couplers.ipynb`, cell 4.
2. **Dated results folder.**
   - `hfss_results/qubits_couplers_YYYY-MM-DD`. `scqubits_analysis.ipynb` reads the newest one.
   - Status: **done**.
3. **Coupler frequency compensation.**
   - The pad sizing uses a capacitance table measured at 120 µm and ignores insertion.
   - Uncompensated, the capacitance check puts the couplers at 6.736 GHz (TC0/TC3) and 6.664 GHz (TC1/TC2).
   - Done as a new parameter, `coupler_sizing_freqs_ghz = [6.18, 6.33, 6.33, 6.18]`, used only to size the coupler pads and junction (cell 6). `coupler_freqs_ghz` stays at 6.45 / 6.50 GHz as the target everywhere else (HFSS tables, `junctions.csv`, the retune in `scqubits_analysis`).
   - The shared coupler finger moves with these targets: 0.395 → 0.370 µm. The originally proposed 6.15 / 6.30 overshot, to 6.422 / 6.457 GHz.
   - Status: **done**. Backup: `qubits_couplers.bak_2026-11-25c.ipynb`.
4. **Capacitance check before HFSS.**
   - Cell 16 on the edited notebook: TC0 at 6.456 GHz, TC1 at 6.497 GHz, coupler anharmonicity −151 / −153 MHz. Qubits unchanged (Q0 5.008 GHz, Q2 4.505 GHz).
   - Status: **done**.
5. **Full HFSS run, then `scqubits_analysis`.**
   - Check the idle ZZ and where the minimum sits.
   - Expect one more insertion iteration: the wider bars give back a little g, and the 1 %/µm figure is rough.
   - Status: **pending**.

Optional: tighten convergence (`hfss_max_delta_f` 0.02 → 0.01). The TC0 runs still estimated a remaining shift of 11–30 MHz.

## ZZ vs speed study (decided: option A)

From an scqubits sweep of the 2026-11-24 fit, with the ZZ minimum placed at the coupler idle point (6.45 / 6.50 GHz). iSWAP times assume the coupler swung down to 5.5 GHz; they come from the g_eff formula, so they are about 10–20 % optimistic.

| Option | ZZ at idle (Q0–Q1 / Q1–Q2) | iSWAP |
|---|---|---|
| A: weaker g_qc (×0.91–0.92), the current fix | −1.1 / −0.7 kHz | 226 / 290 ns |
| B: keep g_qc, direct coupling ×1.19 | −1.6 / −1.0 kHz | 189 / 245 ns |
| C: g_qc ×1.4, direct coupling ×2.3 | −6.1 / −3.8 kHz | 95 / 124 ns |

- **ZZ has no zero crossing**, only a minimum: the qubits are 230 MHz apart, and Q0's \|20⟩ is 55 MHz from \|11⟩. The ZZ left at that minimum grows with coupling strength.
- **Decided: A**, with a budget of about 1 kHz that accounts for fab spread.
- **B can't be done with existing knobs.** Pitch, arm length, web width and ground strip all move direct coupling and g_qc together, raising the ratio that sets the ZZ minimum by at most 1.04× (B needs 1.19×). The direct capacitance is only 0.18–0.22 fF, and about a third of the "direct" term runs through the coupler island. B would need a new direct-coupling structure.
- **Check after HFSS:** the sweep says g_qc ×0.91–0.92, while the ~1 %/µm figure gives about ×0.88 for the 13 / 12 µm cuts. The minimum is broad: missing the idle point by ±50 MHz changes ZZ by about 20 %.

## Parked: faster gates

Faster gates were discussed and put aside for now.

- **Target:** a 100 ns iSWAP, which means a parametric g of 2.5 MHz (exchange oscillation at 5 MHz).
- **Expected after the fix:** the scqubits sweep gives a parametric g of about 1.1 MHz (Q0–Q1) and 0.86 MHz (Q1–Q2), so iSWAPs of about 226 / 290 ns (formula, so 10–20 % optimistic).
- **What 2.5 MHz would take:** direct qubit–qubit coupling of about 7–8 MHz (around 2.5× now), qubit–coupler g of about 100 MHz, and coupler swings down to about 5.4 GHz. At the bottom of that swing g/Δ is about 0.2.
- **Not compatible with the current fix:** it needs a larger direct coupling and a stronger g, not a shorter insertion.
- **Revisit** only once crosstalk is solved.

## Loose ends

| Item | Note |
|---|---|
| `firstpass.ipynb` | Still uses a 120 µm insertion |
| `design_fallback` in `scqubits_analysis` | Holds the old frequency plan; only used if `junctions.csv` is missing |
| `proposed_changes.md` | Sections 1–4 cover the details of each change |
| Backups | `*.bak_2026-11-25b.ipynb` for both notebooks |
