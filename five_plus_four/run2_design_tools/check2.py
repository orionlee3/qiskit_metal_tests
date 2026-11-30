import numpy as np
SCR = r"C:\Users\Crow104\Desktop\Orion\qiskit_metal_tests\five_plus_four\run2_design_tools"
exec(open(SCR + r"\model.py").read().replace(r'run2_design_tools\C_ref.npy', r'run2_design_tools\C_ref_0.75.npy'))
C = np.load(SCR + r"\C_new2_0.75.npy")
for run, (ej, ec, G) in predict(C).items():
    r = analyse(run, ej, ec, G)
    print(f"{run}: f {np.round(r['f'], 4).tolist()} alpha {np.round(r['alpha'], 0).tolist()} g {np.round(r['g'], 2).tolist()} "
          f"ZZ idle {r['zz_idle']:.2f} kHz, ZZ=0 at {np.round(r['zeros'], 3).tolist()}")
    np.savetxt(SCR + rf"\sweep_final_{run}.csv", r["sweep"], delimiter=",", header="flux,fQa,fC,fQb,ZZ_kHz,alphaQa,alphaQb")
