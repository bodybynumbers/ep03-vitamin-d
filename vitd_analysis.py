"""Episode 3 (vitamin D): NHANES 2001-2023 analysis.

Measure: serum total 25(OH)D, LC-MS/MS or LC-MS/MS-equivalent (LBDVIDMS 2001-06, LBXVIDMS 2007+), nmol/L.
Shown in ng/mL (nmol/L / 2.496). Lines: 30 / 50 / 75 / 125 nmol/L = 12 / 20 / 30 / 50 ng/mL.
Weights: WTMEC2YR; 2021-23 the phlebotomy weight WTPH2YR (VID_L). Design: SDMVSTRA / SDMVPSU.
Adults = 20+, pregnant women excluded. Trends standardised to the 2000 US population (3 age groups)
and to a fixed season mix (RIDEXMON), so a cycle with more winter exams does not look worse.

Usage: python -I vitd_analysis.py OUT_DIR RAW_DIR [RAW_DIR ...]
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from nhanes_lib import STD_ADULT, age_group, diff, estimate, fmt, read, wquantile  # noqa: E402

OUT = Path(sys.argv[1])
DIRS = sys.argv[2:]
OUT.mkdir(parents=True, exist_ok=True)
NG = 2.496

CYCLES = {2001: ("2001-2002", "B"), 2003: ("2003-2004", "C"), 2005: ("2005-2006", "D"), 2007: ("2007-2008", "E"),
          2009: ("2009-2010", "F"), 2011: ("2011-2012", "G"), 2013: ("2013-2014", "H"), 2015: ("2015-2016", "I"),
          2017: ("2017-2018", "J"), 2021: ("2021-2023", "L")}


def load(year):
    label, s = CYCLES[year]
    d = read(f"DEMO_{s}", DIRS)
    v = read(f"VID_{s}", DIRS)
    b = read(f"BMX_{s}", DIRS)
    out = pd.DataFrame({"SEQN": d.SEQN, "year": year, "cycle": label, "age": d.RIDAGEYR, "sex": d.RIAGENDR,
                        "preg": d.get("RIDEXPRG"), "season": d.get("RIDEXMON"),
                        "eth1": d.RIDRETH1, "eth3": d.get("RIDRETH3"),
                        "w_mec": d.WTMEC2YR, "strata": d.SDMVSTRA, "psu": d.SDMVPSU})
    vcol = "LBXVIDMS" if "LBXVIDMS" in v else "LBDVIDMS"
    vv = pd.DataFrame({"SEQN": v.SEQN, "vitd": v[vcol]})
    if "WTPH2YR" in v:
        vv["w_ph"] = v["WTPH2YR"]
    out = out.merge(vv, on="SEQN", how="left").merge(b[["SEQN", "BMXBMI"]].rename(columns={"BMXBMI": "bmi"}), on="SEQN", how="left")
    out["w"] = out["w_ph"] if "w_ph" in out else out["w_mec"]
    try:
        q = read(f"DSQTOT_{s}", DIRS)
        sup = pd.DataFrame({"SEQN": q.SEQN, "dsd010": q.DSD010, "supp_vd_mcg": q.get("DSQTVD")})
        out = out.merge(sup, on="SEQN", how="left")
        # No supplements (DSD010 = 2), or supplements without vitamin D (DSQTVD missing) -> 0 mcg/day
        out.loc[out.dsd010 == 2, "supp_vd_mcg"] = 0.0
        out.loc[(out.dsd010 == 1) & out.supp_vd_mcg.isna(), "supp_vd_mcg"] = 0.0
    except FileNotFoundError:
        out["dsd010"] = np.nan
        out["supp_vd_mcg"] = np.nan
    return out


ALL = pd.concat([load(y) for y in CYCLES], ignore_index=True)
ALL["ng"] = ALL.vitd / NG
ALL["agegrp"] = age_group(ALL.age)
ALL["adult"] = (ALL.age >= 20) & (ALL.preg != 1)
ALL["has_d"] = ALL.vitd.notna() & ALL.w.notna() & (ALL.w > 0)
for k, cut in {"lt12": 30, "lt20": 50, "lt30": 75}.items():
    ALL[k] = np.where(ALL.vitd.notna(), (ALL.vitd < cut).astype(float), np.nan)
ALL["b30_49"] = np.where(ALL.vitd.notna(), ((ALL.vitd >= 30) & (ALL.vitd < 50)).astype(float), np.nan)
ALL["gt50"] = np.where(ALL.vitd.notna(), (ALL.vitd > 125).astype(float), np.nan)
ALL["any_dsupp"] = np.where(ALL.supp_vd_mcg.notna(), (ALL.supp_vd_mcg > 0).astype(float), np.nan)
ALL["supp_ge1000"] = np.where(ALL.supp_vd_mcg.notna(), (ALL.supp_vd_mcg >= 25).astype(float), np.nan)
ALL["supp_ge4000"] = np.where(ALL.supp_vd_mcg.notna(), (ALL.supp_vd_mcg >= 100).astype(float), np.nan)

R = {"meta": {}, "benchmarks": {}, "A": {}, "B": {}, "C": {}, "D": {}, "supp_trend": {}}
R["meta"]["tests_by_cycle"] = {CYCLES[y][0]: int(ALL[(ALL.year == y) & ALL.has_d].shape[0]) for y in CYCLES}
R["meta"]["tests_total"] = int(ALL.has_d.sum())
R["meta"]["adult_tests_total"] = int((ALL.has_d & ALL.adult).sum())


def cyc(y):
    return ALL[ALL.year == y]


# ------------------------------------------------------------------ benchmarks
# Herrick 2019: 2011-2014, age >= 1, crude. 4-year weight = 2-year weight / 2.
h = ALL[ALL.year.isin([2011, 2013])].copy()
h["w4"] = h.w / 2
dom = h.age >= 1
R["benchmarks"]["herrick_2011_14"] = {
    "lt30nmol": fmt(estimate(h, h.lt12, h.w4, dom)), "published_lt30": 5.0,
    "30_49nmol": fmt(estimate(h, h.b30_49, h.w4, dom)), "published_30_49": 18.3}

# Couch 2026: age >= 1, season-adjusted. We standardise to the pooled 2007-2023 season mix.
p = ALL[(ALL.year >= 2007) & ALL.has_d & (ALL.age >= 1) & ALL.season.isin([1, 2])]
SEASON_ALL = (p.groupby("season").w.sum() / p.w.sum()).to_dict()
R["meta"]["season_std_all_ages"] = {("Nov-Apr" if k == 1 else "May-Oct"): round(v, 3) for k, v in SEASON_ALL.items()}
for y in [2007, 2021]:
    c = cyc(y)
    dom = (c.age >= 1) & c.season.isin([1, 2])
    R["benchmarks"][f"couch_{CYCLES[y][0]}"] = {
        "30_49nmol_season_adj": fmt(estimate(c, c.b30_49, c.w, dom, "season", SEASON_ALL)),
        "gt125nmol_season_adj": fmt(estimate(c, c.gt50, c.w, dom, "season", SEASON_ALL)),
        "30_49nmol_crude": fmt(estimate(c, c.b30_49, c.w, dom)),
        "gt125nmol_crude": fmt(estimate(c, c.gt50, c.w, dom))}
R["benchmarks"]["couch_published"] = {"2007-2008": {"30_49": 18.8, "gt125": 2.2}, "2021-2023": {"30_49": 15.6, "gt125": 7.6}}

# ------------------------------------------------------------------ adult standardisation: age x season
a = ALL[ALL.adult & ALL.has_d & ALL.season.isin([1, 2])]
SEASON_AD = (a.groupby("season").w.sum() / a.w.sum()).to_dict()
ALL["age_season"] = ALL.agegrp.astype(str) + "|" + ALL.season.astype(str)
STD_AS = {f"{g}|{float(s)}": STD_ADULT[g] * SEASON_AD[s] for g in STD_ADULT for s in [1.0, 2.0]}

# ------------------------------------------------------------------ A: same blood, three verdicts (2021-23 adults, crude)
c = cyc(2021)
dom = c.adult
for k in ["lt12", "lt20", "lt30", "gt50"]:
    R["A"][k] = fmt(estimate(c, c[k], c.w, dom))
    R["A"][k + "_2017_18"] = fmt(estimate(cyc(2017), cyc(2017)[k], cyc(2017).w, cyc(2017).adult))
m = dom & c.ng.notna() & (c.w > 0)
R["A"]["median_ng"] = round(wquantile(c.ng[m], c.w[m], 0.5), 1)
bins = np.arange(0, 82, 2)
hist, _ = np.histogram(c.ng[m].clip(upper=80.999), bins=list(bins) + [200], weights=c.w[m])
R["A"]["hist_ng_2wide"] = {"edges": [float(x) for x in bins], "share_pct": [round(x, 2) for x in 100 * hist / hist.sum()]}

# ------------------------------------------------------------------ B: trends, adults, age + season standardised
for k in ["lt12", "lt20", "lt30", "gt50"]:
    ser, raw = {}, {}
    for y in CYCLES:
        cc = cyc(y)
        dom = cc.adult & cc.season.isin([1, 2])
        raw[y] = estimate(cc, cc[k], cc.w, dom, "age_season", STD_AS)
        ser[CYCLES[y][0]] = fmt(raw[y])
    R["B"][k] = {"series": ser, "change_2001_to_2021": diff(raw[2001], raw[2021]), "change_2007_to_2021": diff(raw[2007], raw[2021])}
mean_ser = {}
for y in CYCLES:
    cc = cyc(y)
    dom = cc.adult & cc.season.isin([1, 2])
    mean_ser[CYCLES[y][0]] = fmt(estimate(cc, cc.ng, cc.w, dom, "age_season", STD_AS), pct=False)
R["B"]["mean_ng"] = mean_ser

# ------------------------------------------------------------------ C: who is low? 2021-23 adults, % < 20 ng/mL
c = cyc(2021).copy()
c["bmi_grp"] = pd.cut(c.bmi, [0, 25, 30, 200], right=False, labels=["<25", "25-29.9", "30+"]).astype(object)
eth = {1: "Hispanic", 2: "Hispanic", 3: "NH White", 4: "NH Black", 6: "NH Asian", 7: "Other/multi"}
c["eth"] = c.eth3.map(eth)
c["sex_l"] = c.sex.map({1: "Men", 2: "Women"})
c["season_l"] = c.season.map({1: "Nov-Apr", 2: "May-Oct"})
c["supp_l"] = c.any_dsupp.map({0.0: "No vitamin D supplement", 1.0: "Takes vitamin D"})
STD_A = {g: STD_ADULT[g] for g in STD_ADULT}
for grpcol in ["agegrp", "sex_l", "season_l", "bmi_grp", "supp_l", "eth"]:
    R["C"][grpcol] = {}
    for lev in sorted(c[grpcol].dropna().unique()):
        dom = c.adult & (c[grpcol] == lev)
        row = {"lt20_crude": fmt(estimate(c, c.lt20, c.w, dom)), "lt12_crude": fmt(estimate(c, c.lt12, c.w, dom))}
        if grpcol != "agegrp":
            row["lt20_age_adj"] = fmt(estimate(c, c.lt20, c.w, dom, "agegrp", STD_A))
        R["C"][grpcol][lev] = row
R["C"]["all_adults_lt20"] = fmt(estimate(c, c.lt20, c.w, c.adult))

# ------------------------------------------------------------------ D: supplement dose vs blood level, 2021-23 adults
bands = [("none", 0, 0), ("up to 1,000 IU", 1e-9, 25), ("1,001-3,999 IU", 25 + 1e-9, 100 - 1e-9), ("4,000 IU+", 100, 1e9)]
for name, lo, hi in bands:
    dom = c.adult & c.supp_vd_mcg.between(lo, hi)
    mm = dom & c.ng.notna() & (c.w > 0)
    R["D"][name] = {"n": int(mm.sum()), "median_ng": round(wquantile(c.ng[mm], c.w[mm], 0.5), 1) if mm.sum() > 30 else None,
                    "p25_ng": round(wquantile(c.ng[mm], c.w[mm], 0.25), 1) if mm.sum() > 30 else None,
                    "p75_ng": round(wquantile(c.ng[mm], c.w[mm], 0.75), 1) if mm.sum() > 30 else None,
                    "lt20": fmt(estimate(c, c.lt20, c.w, dom)), "gt50": fmt(estimate(c, c.gt50, c.w, dom)),
                    "share_of_adults": fmt(estimate(c, c.supp_vd_mcg.between(lo, hi).astype(float).where(c.supp_vd_mcg.notna()), c.w, c.adult))}
# Who are the "too high" adults? Share of the >50 ng/mL group taking >=1,000 IU
hi_grp = c.adult & (c.gt50 == 1)
R["D"]["gt50_group_share_taking_ge1000IU"] = fmt(estimate(c, c.supp_ge1000, c.w, hi_grp))

# ------------------------------------------------------------------ supplement trend, adults 2007-2023, age-standardised
for k in ["any_dsupp", "supp_ge1000", "supp_ge4000"]:
    raw, ser = {}, {}
    for y in [2007, 2009, 2011, 2013, 2015, 2017, 2021]:
        cc = cyc(y)
        dom = cc.adult & cc.supp_vd_mcg.notna()
        raw[y] = estimate(cc, cc[k], cc.w_mec, dom, "agegrp", STD_A)
        ser[CYCLES[y][0]] = fmt(raw[y])
    R["supp_trend"][k] = {"series": ser, "change_2007_to_2021": diff(raw[2007], raw[2021])}

(OUT / "results.json").write_text(json.dumps(R, indent=1, default=str))
print(json.dumps(R["meta"], indent=1))
print(json.dumps(R["benchmarks"], indent=1))
