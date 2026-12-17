"""Extra checks: (1) Rooney 2017 benchmark (adults 20+, crude, 2013-14: >=1,000 IU 18.2%, >=4,000 IU 3.2%);
(2) Sun 2025 claim: severe deficiency (<25 nmol/L) in NH Black children 1-17, 2001-02 vs 2021-23 (5% -> 13.8%).
Usage: python -I checks_extra.py OUT_DIR RAW_DIR [RAW_DIR ...]"""
import json, sys, runpy
from pathlib import Path
sys.argv = [sys.argv[0]] + sys.argv[1:]
g = runpy.run_path(str(Path(__file__).parent / "vitd_analysis.py"))
ALL, estimate, fmt = g["ALL"], g["estimate"], g["fmt"]
out = {}
c = ALL[ALL.year == 2013]
dom = (c.age >= 20) & c.supp_vd_mcg.notna()
out["rooney_2013_14_crude"] = {"ge1000IU": fmt(estimate(c, c.supp_ge1000, c.w_mec, dom)), "published_ge1000": 18.2,
                               "ge4000IU": fmt(estimate(c, c.supp_ge4000, c.w_mec, dom)), "published_ge4000": 3.2}
ALL["lt25nmol"] = (ALL.vitd < 25).astype(float).where(ALL.vitd.notna())
for y in [2001, 2003, 2005, 2007, 2009, 2011, 2013, 2015, 2017, 2021]:
    cc = ALL[ALL.year == y]
    dom = cc.age.between(1, 17) & (cc.eth1 == 4)
    out.setdefault("black_children_lt25nmol", {})[str(y)] = fmt(estimate(cc, cc.lt25nmol, cc.w, dom))
Path(sys.argv[1], "checks_extra.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out["rooney_2013_14_crude"]))
for k, v in out["black_children_lt25nmol"].items(): print(k, v)
