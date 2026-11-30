exec(open(r"C:\Users\Crow104\Desktop\Orion\qiskit_metal_tests\five_plus_four\run2_design_tools\model.py").read())
for run in RUNS:
    print(run, "EC cal", np.round(CAL[run][0], 4), "G cal", np.round(CAL[run][1], 4))
