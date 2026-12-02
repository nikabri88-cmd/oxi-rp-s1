"""ROS-RP-S1 confirmatory run (protocol v0.2). Usage: python3 run_confirm.py OUTDIR [NPROC]
Writes one JSON per job into OUTDIR (resumable: finished jobs are skipped)."""
import json, os, sys, time
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ros_rp import Pair, dipolar_tensor_mT, averaged_yields

O17 = np.array([-7.636, 0.718, 0.824])      # mT; 17O in O2.- on MgO (Chiesa et al. 2002)
O17_ISO = float(O17.mean())                 # -2.031 mT
A_N5 = np.diag([-0.093, -0.093, 1.756])     # mT; Denton et al. 2024 toy model (49.2 / -2.6 MHz)
R_PAIR = 0.456                               # nm; Denton et al. 2024
B50, GRID = 0.05, (6, 8)
# v0.2: confirmatory cells, none computed in either pilot
RB = [2e5, 5e5, 2e6, 5e6, 2e7, 5e7, 2e8]
R1_KIN = {"K6": (1.5e6, 5e5), "K7": (3e6, 1e5), "K8": (1e7, 1e6)}     # kS/kT = 3, 30, 10
R1_FLAV = {"F1": [(0.5, -0.8029)]}                                       # Simon H5
R2_KIN = {"K4": (3.74e6, 1e3), "K5": (3e9, 1e6)}
R2_GEOM = {"G80": 80.0, "G87": 87.0, "G90": 90.0}
RA = 1e5


def o17(ax):
    return np.diag(np.roll(O17, {"x": 0, "y": 1, "z": 2}[ax]))


def jobs():
    out = []
    for f in R1_FLAV:
        for k in R1_KIN:
            for rb in RB:
                out.append(("R1", f, k, rb))
    for g in R2_GEOM:
        for k in R2_KIN:
            for rb in RB:
                out.append(("R2", g, k, rb))
    return out


def run(job):
    reg, var, kin, rb = job
    t0 = time.time()
    res = {"job": list(job)}
    if reg == "R1":
        kS, kT = R1_KIN[kin]
        fl = R1_FLAV[var]
        p = Pair(fl, [])
        y0 = averaged_yields(p, 0.0, kS, kT, RA, rb, isotropic=True)
        y50 = averaged_yields(p, B50, kS, kT, RA, rb, isotropic=True)
        yi = averaged_yields(Pair(fl, [(2.5, O17_ISO)]), B50, kS, kT, RA, rb, isotropic=True)
        res["y0"], res["y50"], res["y17iso"] = list(y0), list(y50), list(yi)
        res["y17"] = {ax: list(averaged_yields(Pair(fl, [(2.5, o17(ax))]), B50, kS, kT, RA, rb, grid=GRID)) for ax in "z"}
    else:
        kS, kT = R2_KIN[kin]
        a = np.radians(R2_GEOM[var])
        D = dipolar_tensor_mT(R_PAIR, (np.sin(a), 0, np.cos(a)))
        p = Pair([(1, A_N5)], [], D=D)
        res["y0"] = list(averaged_yields(p, 0.0, kS, kT, 0.0, rb))
        res["y50"] = list(averaged_yields(p, B50, kS, kT, 0.0, rb, grid=GRID))
        res["y17"] = {ax: list(averaged_yields(Pair([(1, A_N5)], [(2.5, o17(ax))], D=D), B50, kS, kT, 0.0, rb, grid=GRID)) for ax in "xyz"}
    res["seconds"] = time.time() - t0
    return res


def name(job):
    return "_".join([job[0], job[1], job[2], f"{job[3]:.0e}"]) + ".json"


def work(job):
    r = run(job)
    tmp = os.path.join(OUT, name(job) + ".tmp")
    json.dump(r, open(tmp, "w"))
    os.replace(tmp, os.path.join(OUT, name(job)))
    return name(job), r["seconds"]


if __name__ == "__main__":
    OUT = sys.argv[1]
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    os.makedirs(OUT, exist_ok=True)
    todo = [j for j in jobs() if not os.path.exists(os.path.join(OUT, name(j)))]
    todo.sort(key=lambda j: j[0] == "R1")          # long R2 jobs first
    print(f"{len(jobs())} jobs, {len(todo)} to do", flush=True)
    with Pool(nproc, initializer=lambda o: globals().__setitem__("OUT", o), initargs=(OUT,)) as pool:
        for i, (n, s) in enumerate(pool.imap_unordered(work, todo), 1):
            print(f"[{i}/{len(todo)}] {n} {s:.0f}s", flush=True)
