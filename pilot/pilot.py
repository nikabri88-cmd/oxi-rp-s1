import sys, time, json, numpy as np
sys.path.insert(0, '.')
from ros_rp import Pair, dipolar_tensor_mT, averaged_yields
O17 = np.array([-7.636, 0.718, 0.824])   # mT, 17O in O2.- (Chiesa et al. 2002, on MgO); large axis = pi* orbital axis
def O17_tensor(ax): return np.diag(np.roll(O17, {'x':0,'y':1,'z':2}[ax]))
A_N5 = np.diag([-0.093, -0.093, 1.756])   # Denton et al. 2024 toy N5
rB_grid = [1e5, 1e6, 1e7, 1e8, 1e9]
part = sys.argv[1]; out = {}; t0 = time.time()
pct = lambda a, b: 100 * (a / b - 1)
if part == "R1":
    flav = [(0.5, -0.8029)]                       # Simon main model: H5 only
    for rB in rB_grid:
        p = Pair(flav, [])
        y0 = averaged_yields(p, 0.0, 3e6, 5e5, 1e5, rB, isotropic=True)
        y50 = averaged_yields(p, 0.05, 3e6, 5e5, 1e5, rB, isotropic=True)
        row = {"PhiT50": y50[1], "dB_T": pct(y50[1], y0[1]), "dB_S": pct(y50[0], y0[0])}
        yi = averaged_yields(Pair(flav, [(2.5, -2.031)]), 0.05, 3e6, 5e5, 1e5, rB, isotropic=True)
        yf = averaged_yields(Pair(flav, [(2.5, O17_tensor('z'))]), 0.05, 3e6, 5e5, 1e5, rB, grid=(6, 8))
        row.update({"d17iso_T": pct(yi[1], y50[1]), "d17_T": pct(yf[1], y50[1]), "d17_S": pct(yf[0], y50[0])})
        out[f"{rB:.0e}"] = row; print("R1", f"{rB:.0e}", {k: round(v, 3) for k, v in row.items()}, f"{time.time()-t0:.0f}s", flush=True)
else:
    D = dipolar_tensor_mT(0.456, (1, 0, 0))       # ideal: pair axis perpendicular to N5 axis
    for g in ((6, 8), (12, 16)):                  # grid check on 16O
        p = Pair([(1, A_N5)], [], D=D)
        y = averaged_yields(p, 0.05, 3.74e6, 1e3, 0, 1e6, grid=g); print("grid", g, y, flush=True)
    for rB in rB_grid:
        p = Pair([(1, A_N5)], [], D=D)
        y0 = averaged_yields(p, 0.0, 3.74e6, 1e3, 0, rB)
        y50 = averaged_yields(p, 0.05, 3.74e6, 1e3, 0, rB, grid=(6, 8))
        row = {"PhiT50": y50[1], "dB_T": pct(y50[1], y0[1]), "dB_S": pct(y50[0], y0[0])}
        for ax in 'xyz':
            y = averaged_yields(Pair([(1, A_N5)], [(2.5, O17_tensor(ax))], D=D), 0.05, 3.74e6, 1e3, 0, rB, grid=(6, 8))
            row[f"d17_T_{ax}"] = pct(y[1], y50[1]); row[f"d17_S_{ax}"] = pct(y[0], y50[0])
        out[f"{rB:.0e}"] = row; print("R2", f"{rB:.0e}", {k: round(v, 3) for k, v in row.items()}, f"{time.time()-t0:.0f}s", flush=True)
json.dump(out, open(f'../pilot_{part}.json', 'w'), indent=1)
