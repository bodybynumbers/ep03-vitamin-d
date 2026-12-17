"""Ep 3, chart F: our own pooled analysis of the large vitamin D trials (>= 2,000 people, placebo-controlled).

Generic inverse-variance pooling on the log scale from each trial's published ratio and 95% CI
(HR, RR or rate ratio, as reported in the abstract). Fixed effect and DerSimonian-Laird random effects, I^2.
Main analysis: vitamin D alone. Sensitivity: add WHI CaD (vitamin D 400 IU + calcium 1,000 mg).
Benchmarks: Zhang 2019 BMJ (all-cause death RR 0.98, 0.95-1.02); Bolland 2018 (total fracture RR 1.00, 0.93-1.07).

Usage: python -I meta_trials.py OUT_DIR
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

OUT = Path(sys.argv[1])
OUT.mkdir(parents=True, exist_ok=True)

T = {
    "death": [
        dict(trial="VITAL (US)", n=25871, dose="2,000 IU/day", est=0.99, lo=0.87, hi=1.12, events=978, doi="10.1056/NEJMoa1809944"),
        dict(trial="D-Health (Australia)", n=21315, dose="60,000 IU/month", est=1.04, lo=0.93, hi=1.18, events=1100, doi="10.1016/S2213-8587(21)00345-4"),
        dict(trial="Trivedi (UK)", n=2686, dose="100,000 IU/4 months", est=0.88, lo=0.74, hi=1.06, events=471, doi="10.1136/bmj.326.7387.469"),
        dict(trial="WHI CaD (US) + calcium", n=36282, dose="400 IU/day + calcium", est=0.91, lo=0.83, hi=1.01, events=1551, doi="10.1093/gerona/glp006", sensitivity=True),
    ],
    "fracture": [
        dict(trial="VITAL (US)", n=25871, dose="2,000 IU/day", est=0.98, lo=0.89, hi=1.08, events=1551, doi="10.1056/NEJMoa2202106"),
        dict(trial="D-Health (Australia)", n=20326, dose="60,000 IU/month", est=0.94, lo=0.84, hi=1.06, events=1171, doi="10.1016/S2213-8587(23)00063-3"),
        dict(trial="Trivedi (UK)", n=2686, dose="100,000 IU/4 months", est=0.78, lo=0.61, hi=0.99, events=268, doi="10.1136/bmj.326.7387.469"),
        dict(trial="Sanders (Australia)", n=2256, dose="500,000 IU once a year", est=1.26, lo=1.00, hi=1.59, events=306, doi="10.1001/jama.2010.594"),
        dict(trial="WHI CaD (US) + calcium", n=36282, dose="400 IU/day + calcium", est=0.96, lo=0.91, hi=1.02, events=None, doi="10.1056/NEJMoa055218", sensitivity=True),
    ],
}
BENCH = {"death": ("Zhang 2019 BMJ, 52 trials", 0.98, 0.95, 1.02), "fracture": ("Bolland 2018, 36 trials", 1.00, 0.93, 1.07)}


def pool(rows):
    y = np.log([r["est"] for r in rows])
    se = (np.log([r["hi"] for r in rows]) - np.log([r["lo"] for r in rows])) / (2 * 1.96)
    w = 1 / se ** 2
    fe = (w * y).sum() / w.sum()
    se_fe = np.sqrt(1 / w.sum())
    q = (w * (y - fe) ** 2).sum()
    k = len(rows)
    tau2 = max(0.0, (q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
    wr = 1 / (se ** 2 + tau2)
    re = (wr * y).sum() / wr.sum()
    se_re = np.sqrt(1 / wr.sum())
    i2 = max(0.0, (q - (k - 1)) / q) * 100 if q > 0 else 0.0
    f = lambda m, s: {"est": round(float(np.exp(m)), 3), "lo": round(float(np.exp(m - 1.96 * s)), 3),
                      "hi": round(float(np.exp(m + 1.96 * s)), 3), "p": float(f"{2 * (1 - stats.norm.cdf(abs(m / s))):.2g}")}
    return {"k": k, "people": int(sum(r["n"] for r in rows)), "fixed": f(fe, se_fe), "random_DL": f(re, se_re),
            "I2_pct": round(i2, 1), "tau2": round(float(tau2), 4),
            "weights_random_pct": {r["trial"]: round(float(x), 1) for r, x in zip(rows, 100 * wr / wr.sum())}}


R = {}
for outcome, rows in T.items():
    main = [r for r in rows if not r.get("sensitivity")]
    R[outcome] = {"trials": rows, "main": pool(main), "with_calcium_trial": pool(rows),
                  "benchmark": dict(zip(["source", "est", "lo", "hi"], BENCH[outcome]))}
(OUT / "meta_results.json").write_text(json.dumps(R, indent=1))
for o in R:
    m, s, b = R[o]["main"], R[o]["with_calcium_trial"], R[o]["benchmark"]
    print(f"{o}: main k={m['k']} people={m['people']:,} RE {m['random_DL']} I2={m['I2_pct']} | +WHI {s['random_DL']} | bench {b}")
