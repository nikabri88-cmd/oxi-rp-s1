"""ROS-RP-S1 frozen analysis, protocol v0.2. Usage: python3 -I analyze.py OUTDIR RESULTS.json"""
import glob, json, os, sys
import numpy as np

out_dir, res_path = sys.argv[1], sys.argv[2]
KIN = {"K6": (1.5e6, 5e5), "K7": (3e6, 1e5), "K8": (1e7, 1e6), "K4": (3.74e6, 1e3), "K5": (3e9, 1e6)}
rows = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(out_dir, "*.json")))]
pct = lambda a, b: 100.0 * (a / b - 1.0)
table = []
for r in rows:
    reg, var, kin, rb = r["job"]
    y0, y50 = r["y0"], r["y50"]
    for ax, y in r["y17"].items():
        table.append(dict(reg=reg, var=var, kin=kin, rB=rb, ax=ax, ratio_kS_kT=KIN[kin][0] / KIN[kin][1],
                          PhiT0=y0[1], PhiT50=y50[1], dB_T=pct(y50[1], y0[1]), dB_S=pct(y50[0], y0[0]),
                          d17_T=pct(y[1], y50[1]), d17_S=pct(y[0], y50[0]),
                          d17iso_T=pct(r["y17iso"][1], y50[1]) if "y17iso" in r else None))
R1 = [t for t in table if t["reg"] == "R1"]
R2 = [t for t in table if t["reg"] == "R2"]
res = {"protocol": "v0.2", "n_jobs": len(rows), "n_rows": len(table)}

def safe_median(x):
    return float(np.median(x)) if x else float("nan")

# H1: isotope effect at least half of the field effect, in every cell
bad = [t for t in table if abs(t["d17_T"]) < 0.5 * abs(t["dB_T"])]
nz = [abs(t["d17_T"]) / abs(t["dB_T"]) for t in table if abs(t["dB_T"]) > 0]
res["H1"] = {"met": len(table) > 0 and len(bad) == 0, "min_ratio": min(nz) if nz else None, "violations": bad}
# H2: R1 with kS/kT >= 10: isotope effect at least as large as the field effect
sel = [t for t in R1 if t["ratio_kS_kT"] >= 10]
bad = [t for t in sel if abs(t["d17_T"]) < abs(t["dB_T"])]
res["H2"] = {"met": len(sel) > 0 and len(bad) == 0, "n_cells": len(sel), "violations": bad}
# H3: sign of the field effect: R1 negative, R2 with K5 positive (cells with |dB_T| >= 0.5 %)
s1 = [t for t in R1 if abs(t["dB_T"]) >= 0.5]
s2 = [t for t in R2 if t["kin"] == "K5" and abs(t["dB_T"]) >= 0.5]
bad = [t for t in s1 if t["dB_T"] >= 0] + [t for t in s2 if t["dB_T"] <= 0]
res["H3"] = {"met": len(s1) > 0 and len(s2) > 0 and len(bad) == 0, "n_R1": len(s1), "n_R2_K5": len(s2), "violations": bad}
# H4: peroxide distinguishes the regimes
ratio = lambda T: [abs(t["d17_S"]) / abs(t["d17_T"]) for t in T if abs(t["d17_T"]) >= 1.0]
m1, m2 = safe_median(ratio(R1)), safe_median(ratio(R2))
res["H4"] = {"met": bool(m1 >= 3 * m2), "median_ratio_R1": m1, "median_ratio_R2": m2}
# H5: wherever |dB_T| >= 2 %, |d17_T| >= 2 %
sel = [t for t in table if abs(t["dB_T"]) >= 2.0]
bad = [t for t in sel if abs(t["d17_T"]) < 2.0]
res["H5"] = {"met": len(sel) > 0 and len(bad) == 0, "n_cells": len(sel), "violations": bad}

# exploratory: isotropic vs full 17O tensor (R1); enrichment, with the share of superoxide carrying
# at least one 17O = 1-(1-f)^2 and the doubly labelled species treated like the singly labelled one
res["E_iso_vs_full"] = [{k: t[k] for k in ("kin", "rB", "d17_T", "d17iso_T")} for t in R1]
res["E_enrichment"] = {f"{f:.2f}": {"share_with_17O": 1 - (1 - f) ** 2} for f in (0.1, 0.2, 0.5, 0.9)}
res["table"] = table
json.dump(res, open(res_path, "w"), indent=1)
for h in ("H1", "H2", "H3", "H4", "H5"):
    print(h, "met" if res[h]["met"] else "NOT met", {k: v for k, v in res[h].items() if k not in ("met", "violations")})
