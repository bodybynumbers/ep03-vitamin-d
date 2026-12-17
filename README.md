# 79,000 CDC Vitamin D Blood Tests (2001–2023): Reproducible Analysis

**Channel:** [Body by Numbers](https://youtube.com/@BodyByNumbersLab)
**Episode:** *Vitamin D Normal Range: Why Labs Disagree on What's Low*

The Python code and derived results behind the film. No raw CDC files are stored here.

## Key findings

Serum 25(OH)D, 78,992 tests in 10 NHANES cycles, 48,915 of them adults. "Adults" means 20 and older, pregnant women excluded.

| Finding | Result |
|---|---|
| US adults below 12 / 20 / 30 ng/mL, 2021–23 | 5% / 20% / 51% |
| Median adult level, 2021–23 | 29.8 ng/mL |
| Adults above 50 ng/mL, age- and season-adjusted | 2.3% (2007–08) to 8.5% (2021–23) |
| Pooled trials, deaths | ratio 0.99 (95% CI 0.91–1.07), 3 trials, 49,872 people |
| Pooled trials, fractures | ratio 0.97 (95% CI 0.86–1.11), 4 trials, 51,139 people |

## Checked against published numbers

| Benchmark | Published | Ours |
|---|---|---|
| Herrick 2019, 2011–14, below 12 ng/mL | 5.0% | 5.0% (4.0–6.1) |
| Herrick 2019, 2011–14, 12–19 ng/mL | 18.3% | 18.3% (16.1–20.5) |
| Couch 2026, 2021–23, 12–19 ng/mL | 15.6% | 15.6% (14.2–17.0) |
| Couch 2026, 2021–23, above 50 ng/mL | 7.6% | 7.6% (6.8–8.5) |
| Zhang 2019, deaths | 0.98 (0.95–1.02) | 0.99 (0.91–1.07) |
| Bolland 2018, fractures | 1.00 (0.93–1.07) | 0.97 (0.86–1.11) |
| Rooney 2017, adults taking 1,000 IU or more, 2013–14 | 18.2% | 15.8% (13.6–17.9) |

The Rooney difference is a definition: we use the 30-day *average* daily dose, which is lower for people who do not take a supplement every day.

## Limits

- Each person was tested once. Supplement doses are self-reported.
- The 2001–06 tests used an older method that CDC re-calibrated. There is a step at 2007, so trends start there.
- Survey response was lower in 2021–23.
- These data show blood levels, not whether a level caused any illness.

## How to reproduce

1. Download the public `.xpt` files listed in `filelist.txt` from [CDC NHANES](https://wwwn.cdc.gov/nchs/nhanes/) into `raw_xpt/`.
2. Python 3.10+ with `pandas`, `numpy` and `scipy`.
3. Run:
   ```bash
   python3 -I vitd_analysis.py out raw_xpt
   python3 -I checks_extra.py out raw_xpt
   python3 -I meta_trials.py out
   ```

`out/cms_82306.json` holds the Medicare Part B counts for the vitamin D test (code 82306, 2013–2024) from the CMS Physician & Other Practitioners data.

## License and disclaimer

Code: MIT. NHANES and CMS data are US government public data. Educational population data only, not individual medical advice.
