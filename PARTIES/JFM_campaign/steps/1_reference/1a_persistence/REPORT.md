# Sub-step 1a: persistence of the melt enhancement (R1) — report

**Date:** 2026-12-08. **Status:** draft, awaiting the user's review.

## 1. Goal and questions

After the grain lands (t* ≈ 11), does the excess ice loss saturate, decay or
keep growing? Does the 0c core/ring footprint persist? On what timescale
does the water column restratify? (PLAN §4.0, R1.)

## 2. Runs

| Case | Job | Grid | SU used | Health |
|---|---|---|---|---|
| `R1gate_n24` (restart gate) | 22598690 | 192×528×192 | 29 | — (C2 FAIL, see §4) |
| `R1_n24` (from t = 0 to t* = 30) | 22601212 | 192×528×192 | 7357 | PASS |
| `R1_n24_ctrl` (strip to t* = 30) | 22598698 | 4×528×4 | 0.3 | PASS |

**Total 7386 SU** (`1a.su_used`; estimate 8.4k, cap 10k). The analysis ran on
the login node (the R1 ice map took 29 s on one core); 0 SU.

## 3. Method

- D2 (excess ice loss, `Pair('R1_n24', t_end=30)`), D3 (footprint, t0 = 0, 0c
  definitions of core = innermost annulus and ring = maximum of the azimuthal
  mean), D6 (mean S, T anomalies), D7 (dissipation) from `jfm_lib`, unchanged.
- **Deviation 1, raw data (user, 2026-12-08).** The runs were analysed from
  their raw scratch folders, not from reduced products: the reductions are
  held because `jfm_reduce.py --verify` needs the Granite SHA256 first.
  - `jfm_lib.io.Run` gained an opt-in raw fallback (`JFM_ALLOW_RAW=1`; a
    reduced product is still preferred). The 0c regression is unchanged
    (C1 61/61 bit-identical, 0 raw files opened by default).
  - Ice maps: `tools/jfm_icemap_raw.py`, which calls `jfm_reduce`'s own
    `ice()`, `read()` and `grid()`. They are cached on scratch at
    `1a_persistence/work/R1_n24_22601212/ice_thickness.h5`. Cross-check:
    the footprint's box integral equals the D2 excess loss (from the
    profiles) to ≤ 2.2e-6 relative at every map.
  - When `REDUCED_OK` exists, the reduced `ice_thickness.h5` must equal this
    cache bit for bit: same code, same float64 arithmetic. That has not been
    checked yet.
- **Fix found on the way.** `Run.scales` read only the P1b `case.json`
  schema and failed on every campaign run. It now reads the `jfm_case.py`
  schema as well: T_ref = CT_b, ΔT = CT_M − CT_b, S_ref = SA_M = 34.85 g/kg.
  The values are identical to cut24's.
- **How O1 is put into numbers** (fixed before scoring):
  - Rates are linear fits of ΔV_I(t): over 7.8–8.8 for t* = 8.3, and over
    25–30 for the late window.
  - The class is *decaying* if ΔV_I(30) is more than 2.1 % below its
    maximum, else *saturating* if |ratio| < 0.10, else *growing*.
- **How O2 is put into numbers:**
  - The anomaly integral is the L1 norm ∫|Δ⟨S⟩| dy (and the same for T) over
    0.3–20 d. The signed integral is set by the conserved inventory and
    does not decay.
  - The fit window is t* = 11–30, after landing. Two models are fitted: a
    pure exponential, and an exponential decaying to a plateau.

## 4. Declared criteria and scores

| # | Score | Detail |
|---|---|---|
| C1 health | **PASS** | R1 and its control (`results/health_*.json`) |
| C2 restart gate | **FAIL** (recorded 2026-12-07) | The resume is not bit-identical. The user chose to run R1 from t = 0 instead |
| C3 reproduction | **PASS** | `mobile.dat` 1691/1691 rows and `ecco_profiles.csv` 89,760 rows (170 common steps) byte-identical to cut24 up to t* = 8.3. cut24's only extra block is its final write at step 1692, which R1's 10-step cadence does not produce |
| C4 control | **PASS** | `ice_volume` bit-identical to `R0_n24_ctrl` up to t* = 8.3 (89,760 values) |
| C5 landing | **PASS** | At rest from t* = 10.97. Gap 0.0039 d at rest; the minimum gap is 0.0037 d, so the grain never touches the wall. No solver failure; the run reached t* = 30 |
| O1 outcome | **growing** | Late rate / rate at 8.3 = **0.63**; ΔV_I is still increasing at t* = 30 |
| O2 timescale | **not determined within the run** | Pure exponential: τ_S ≈ 55, τ_T ≈ 86, both longer than the 19-unit fit window. With a plateau: τ_S ≈ 13, τ_T ≈ 25, but the plateau holds about 62 % of the anomaly |

## 5. Results

| Quantity | Value | Ledger key |
|---|---|---|
| Excess ice loss ΔV_I/V_g at t* = 10 / 15 / 20 / 30 | 0.0078 / 0.0123 / 0.0163 / 0.0228 | `R1.excess_ice_loss.t{10,15,20,30}` |
| Enhancement at t* = 30 | 1.85 % | `R1.enhancement_pct.t30` |
| Peak enhancement (time) | 1.96 % (t* = 16.6) | `R1.enhancement_pct.peak`, `.peak_t` |
| Late-rate ratio | 0.63 | `R1.late_rate_ratio` |
| Class | growing | `R1.class` |
| Footprint core at t* = 15 / 30 | −41.8 % / −28.3 % | `R1.footprint.core_pct.t{15,30}` |
| Footprint ring at t* = 15 / 30 | +4.7 % / +4.2 % | `R1.footprint.ring_pct.t{15,30}` |
| Zero-crossing radius at t* = 15 / 30 | 1.73 d / 1.78 d | `R1.footprint.zero_radius.t{15,30}` |
| Restratification τ, pure exponential (S / T) | 55 / 86 | `R1.restrat_timescale.{S,T}` |
| Restratification τ, with plateau (S / T) | 13 / 25 | `R1.restrat_timescale_asym.{S,T}` |
| Landing time; gap at rest; minimum gap | 10.97; 0.0039 d; 0.0037 d | `R1.landing.{t,gap_d,gap_min_d}` |
| Accumulated dissipation per V_g, t* = 30 | 1018 | `R1.dissipation.accumulated_t30` |

**Findings.**
1. **The excess loss does not saturate within t* = 30.** The excess rate
   peaks around t* ≈ 7–9, while the grain is still settling. After landing
   it falls slowly (to 63 % of its peak by t* = 25–30) but stays positive.
   The enhancement relative to the control is nearly flat: it peaks at
   1.96 % near t* = 17 and is 1.85 % at t* = 30.
2. **The core fills in; the ring stays.** The suppressed core weakens from
   −53 % (t* = 8.3, the 0c value for cut24) to −42 % (t* = 15) and −28 %
   (t* = 30). The outer ring stays at +4 to +5 % and the zero crossing
   barely moves (1.6 → 1.8 d). The net gain therefore persists mostly
   because the core deficit relaxes, not because the ring grows.
3. **The meltwater anomaly stays near the ice.** The fresh/warm anomaly in
   the top ~4 d and the salty/cold one below decay by only 20–40 % over 19
   time units after landing. The decay is slower than any pure exponential
   resolvable here. The dissipation stops at landing: the accumulated
   dissipation is flat after t* ≈ 10.5.

## 6. Figures

| Figure | Draft caption | figdata | Script |
|---|---|---|---|
| `figures/fig06_excess_ice_R1.pdf` (R-a, Fig. 6 long panel) | (a) Excess ice loss ΔV_I/V_g of the grain run over the area-scaled control (solid), and the grain-centre depth (dashed, right axis). (b) Excess-loss rate in unit windows, normalised by its value at t* = 8.3; dotted line: the 10 % saturation threshold. Vertical dotted line: D16 | `figdata/fig06_excess_ice_R1.npz` | `scripts/fig06_excess_ice_R1.py` |
| `figures/fig10_strat_R1.pdf` (R-d, Fig. 10 part) | Grain − control horizontal-mean (a) salinity and (b) temperature anomalies at t* = 8, 15, 30; (c) their L1 depth integrals, normalised, with log-linear fits after landing (orange); (d) accumulated dissipation per grain volume | `figdata/fig10_strat_R1.npz` | `scripts/fig10_strat_R1.py` |
| `figures/fig02_footprint_R1.pdf` (D3) | Extra ice loss over the control's mean thinning at (a) t* = 15 and (b) t* = 30; dashed circle: the zero crossing of the azimuthal mean. (c) Azimuthal mean against distance from the release point at t* = 8.3, 15, 30; dotted: r50 of a uniform loss | `figdata/fig02_footprint_R1.npz` | `scripts/fig02_footprint_R1.py` |

All PDFs pass `jfmfig.check_pdf`: fonts embedded, no Type 3, < 0.1 MB each.
`scripts/build_ledger.py` writes `ledger.json` and `results/scores.json`;
`ledger.py --check` gives 0 problems.

## 7. Limits and caveats

- **One resolution and one box beyond t* = 8.3.** The 24/32 difference
  (2.1 %) is known only up to D16. The late-time numbers have no
  resolution check.
- **The box limits the ring.** The ring's maximum lies at r ≈ 4 d, the box
  edge (L = 8 d), so the ring is truncated by the periodic box. The core/ring
  split, and therefore the net enhancement, depends on the box (0c finding);
  R6 (1c, H = 30 d) does not test the horizontal box size.
- **O2 is an extrapolation.** Both fitted timescales describe a slow decay
  inside a 19-unit window. A real e-folding time would need a run several
  times longer.
- **Stored grain velocity at rest.** After landing, `mobile.dat` keeps
  v = −0.0085 while the position changes by < 1e-5 d. The contact model
  holds the grain; the stored velocity is not its motion. This is
  harmless for 1a and not audited.
- **Raw-data analysis.** The numbers rest on the raw run. They should
  reproduce exactly from the reduced product once it exists. That check
  is listed below.

## 8. Decision and consequences

- R1 answers the persistence question: within the run, the melt
  enhancement **persists and keeps growing in absolute terms**, at a nearly
  constant ~1.9 % relative to the control. The paper can therefore state an
  enhancement that outlives the settling phase.
- **For 1b/1c:** analyse from raw the same way (`scripts/_setup.py`). Report
  the core and the ring at each map time, not only at the end.
- **To do when the reductions are released:**
  - `REDUCED_OK` for R1 → check that the reduced `ice_thickness.h5` equals
    the raw cache bit for bit;
  - rerun `build_ledger.py` without `JFM_ALLOW_RAW` and confirm that
    `ledger.json` is unchanged.
- **Open for the user:**
  - whether O2 needs a longer run;
  - whether the box-size dependence of the ring needs a wider-box case
    (group C/H).
