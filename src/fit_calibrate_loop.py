"""Fit the surrogate with R fixed at the blend reflux ratio, and calibrate that ratio, until both agree.

The surrogate composition (surrogate_fit_rayleigh.py, fixed mode) depends on R, and the
calibrated R (calibrate_reflux.py) depends on the composition. This script alternates the two
steps, starting from the R in results/distillation/reflux_calibration_<A|B>.json, until R
changes by less than 0.005 between iterations (at most 8 iterations). The last step is a
surrogate fit at the final R, so the saved composition and R belong together.

Run from the project folder (a few minutes each):
    python src/fit_calibrate_loop.py A
    python src/fit_calibrate_loop.py B
Outputs: the usual files of both scripts, plus results/surrogate_fit/fit_calibrate_loop_<A|B>.json
"""
import json, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import surrogate_fit_rayleigh as sfr
import calibrate_reflux as cr
from surrogate_fit import OUT

TOL, MAX_IT = 0.005, 8


def main(which):
    history = [sfr.blend_R(which)]
    converged = False
    for it in range(1, MAX_IT + 1):
        sfr.main(which, "fixed")
        cr.main(which)
        history.append(sfr.blend_R(which))
        print(f"{which} iteration {it}: R {history[-2]:.4f} -> {history[-1]:.4f}")
        if abs(history[-1] - history[-2]) < TOL:
            converged = True
            break
    sfr.main(which, "fixed")
    json.dump({"surrogate": which, "R_history": [round(r, 4) for r in history], "converged": converged,
               "tolerance": TOL}, open(os.path.join(OUT, f"fit_calibrate_loop_{which}.json"), "w"), indent=2)
    print(f"{which}: final R = {history[-1]:.4f}, converged = {converged}")


if __name__ == "__main__":
    main(sys.argv[1].upper() if len(sys.argv) > 1 else "A")
