# Sub-step 0c: analysis library, JFM style and ledger

**Plan:** `JFM_campaign/PLAN.md` §7 (step 0), §3 (diagnostics D1–D9), §5
(figure map), §6.2 item 6, §6.3 (figures, ledger). **Inputs:** 0b (reduced
products of `R0_n24`, `R0_n32` and their `_ctrl` strips;
`check_publication.py`; the D3 footprint observation), 0a (`jfm_health.py`).
The P1b publication package
(`testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/media/cut_pair_24_32/`)
is the reference. **State:** P8, accepted 2026-12-07; details in State at the end.

## Goal

Build the shared analysis layer that every later sub-step uses:
- `tools/jfm_lib/`: readers (via `registry.find()` and the reduced
  products only) and diagnostics D1–D9;
- the JFM figure style, checked against JFM's current author guidelines;
- the numbers ledger.

Then show that it works on the cut pair: the reference numbers of PLAN §0.1
come out of `jfm_lib` unchanged, the first ledger is written, and three
candidate paper panels are drawn in JFM style. D3 (footprint) and D8
(near-grain exchange) are new and get their first definitions here.

## Runs

No simulation. The four reduced reference runs from 0b are analysed:
`R0_n24` (21795499), `R0_n32` (21795500), `R0_n24_ctrl` (21795501),
`R0_n32_ctrl` (21795502).

## What gets written

**`tools/jfm_lib/`** (shared tools may change in step 0):

| Module | Content | Ported from |
|---|---|---|
| `io.py` | `load(case)`: reduced time series, ice maps, near-ice planes, mid-planes, crop, snapshots, `case.json`/deck scalings; checks `REDUCED_OK` | `check_publication.py`, `plot_publication_curves.build_cache` |
| `pairing.py` | grain run ↔ matched control, area scaling, common time base, truncation at D16 (interpolated), equal-depth resampling | `derive()` |
| `d1_settling.py` | depth, speed, w/w_SN, drag coefficient C_D(Re) | `grain`, `dynamics` |
| `d2_melt.py` | ΔV_I(t)/V_g, enhancement %, excess melt rate | `melting` |
| `d3_footprint.py` | δh_I(x,z,t), radial profile about the release point, r₅₀ (**new**) | 0b `check_maps.py` |
| `d4_dragdown.py` | M_D(t)/V_g, D = 2, 4, 6, 8, 12 d; peak and its depth | `transport` |
| `d5_fluxes.py` | covariance fluxes of S, c, T at 4/8/12 d; wake-window integrals | `fluxes` |
| `d6_strat.py` | mean S, T anomaly profiles (D6b, sorted background PE, deferred to step 1) | `stratification` |
| `d7_dissipation.py` | dissipation integral and cumulative | `dynamics` |
| `d8_exchange.py` | near-grain shell diagnostics at r = 0.75 d (**new**, see the decision below) | — |
| `d9_health.py` | thin wrapper on `tools/jfm_health.py`, so the logic stays in one place | 0a |
| `jfmfig.py` + `jfm.mplstyle` | figure sizes, fonts, line widths, colours, panel labels, `save()` (vector PDF + PNG preview) | `style()`, `panel()` |
| `ledger.py` | `Ledger.add(key, value, unc, unit, definition, source)`, schema check, `merge()` of all `steps/*/ledger.json`, and a `--check` that refuses duplicate keys | 0b `ledger.json` format |
| `tests/test_reference.py` | the C1 regression below, rerunnable by any later sub-step after a library change | — |

**`tools/templates/`:** `analyze_template.py` (figdata → figure → ledger,
the P6 order) and `figure_template.py`.

**`steps/0_infrastructure/0c_analysis_lib/`:** `scripts/` (one per figure), `figdata/*.npz`,
`figures/*.pdf` + `.png`, `ledger.json`, `results/jfm_guidelines.md` (what
JFM requires, with the source URL and the date read), `REPORT.md`.

## Two definitions to settle (my recommendation; I will follow it unless you say otherwise)

1. **D3 baseline.** 0b found that h_I above the grain already sits
   3.8 × 10⁻⁴ d below the mean at t = 0 (set-up footprint), and that the ice
   above the release point then melts at ≈ 53% of the box mean. Proposal:
   δh_I(x,z,t) = [h_I(t) − h_I(0)]_grain − [h_I(t) − h_I(0)]_control-mean,
   i.e. referenced to each run's own t = 0, which removes the set-up offset
   exactly. The t* = 1 baseline is plotted once as a sensitivity check.
   Before any interpretation, the near-ice planes (S, T, c, v at y = 19.75)
   are used to check whether the local suppression is physical (e.g. a
   stagnant fresh/cold patch above the release point) or a set-up
   transient. r₅₀ = radius of the disc about the release point holding 50%
   of the box-integrated excess loss.
2. **D8 is not a Sherwood number as written.** The grain is no-flux for S
   and c (Neumann condition in the CH and scalar solves), so the net flux through any
   closed shell around it is zero up to storage changes; a classical Sh is
   identically zero. Proposal: on the shell r = 0.75 d, in the grain frame,
   compute (a) the shell content of meltwater, ∫_{r<0.75d} c dV / V_g, and
   its rate of change, (b) the gross exchange flux
   F⁺ = ∮ max(F·n, 0) dA with F = (u − U_p)c − κ∇c (and the same for S
   and T), and (c) an exchange Sherwood Sh_ex = F⁺ d /(κ A_shell Δc), Δc
   taken between the shell mean and the far field at the same depth. The
   thermal part is a genuine Nusselt number only if the grain conducts heat;
   I check that in the deck/source and report Nu only if so. The crop is
   every 0.2 (42 frames): enough for a first time series.

## Declared criteria (before any result)

| # | Criterion | Requirement |
|---|---|---|
| C1 | Reference numbers | `jfm_lib` reproduces every scalar of `publication_summary.json` (melting, transport, fluxes, stratification, dynamics, salt) from the reduced products to ≤ 10⁻¹⁰ relative (same arithmetic; only operation order may differ), hence the §0.1 table |
| C2 | Reduced-only | No `jfm_lib` reader opens a raw `Data_*.h5`; checked by a test that runs with the raw paths hidden |
| C3 | D1 | Final speed 14.36 / 14.34 mm/s and w/w_SN ≈ 0.92 reproduced; C_D(Re) at terminal speed within 10% of Schiller–Naumann at the measured Re (consistency, not a new claim) |
| C4 | D3 | Box-integral of δh_I equals the D2 excess loss (C4b of 0b) to ≤ 0.1%; r₅₀ at 24/d and 32/d differs by ≤ 10% (otherwise reported as unresolved, not tuned) |
| C5 | D8 | Shell content + integrated F⁺ balance: d/dt(content) = −net shell flux to ≤ 5% (time-discrete, every 0.2); 24/d vs 32/d difference reported, no pass threshold (first definition) |
| C6 | Style | `results/jfm_guidelines.md` lists JFM's current requirements (width, minimum font, line width, colour, format) with the source; `jfm.mplstyle` meets each; every figure is a vector PDF at final print width, fonts embedded (Type 42 / no Type 3), ≤ 5 MB |
| C7 | Ledger | `ledger.py --check` passes on 0b + 0c; every number in REPORT.md carries a ledger key |

## Analysis and deliverables

**Figures** (candidates; final assembly is step 9):
- `fig04_dragdown_R0`: M_D(t)/V_g for D = 2…12 d at 24/d, inset 24/d vs
  32/d at 4 d (→ Fig. 4);
- `fig06_excess_ice_R0`: ΔV_I(t)/V_g and enhancement %, 24/d and 32/d
  (→ Fig. 6 panel);
- `fig02_footprint_R0`: −δh_I(x,z) at D16 with r₅₀ circle, + radial profile
  (→ Fig. 2 panel);
- QA (PNG only, not paper): D3 baseline sensitivity; near-ice-plane check of
  the suppressed patch; D8 shell time series; C_D vs Re.

**Ledger keys** (prefix `R0.`, suffix `.n24` / `.n32`):
`settling.final_speed`, `settling.w_over_wSN`, `settling.diff_pct`,
`melt.excess_ice_loss`, `melt.enhancement_pct`, `melt.late_rate_enh_pct`,
`dragdown.peak.D{2,4,6,8,12}`, `dragdown.diff_pct.D{…}`,
`flux.worst_diff_pct`, `strat.max_dS`, `strat.max_dT`,
`dissipation.cumulative`, `salt.max_drift`, `footprint.r50`,
`footprint.centre_suppression`, `exchange.shell_content_peak`,
`exchange.Sh_ex`. Each with unit, definition and source script.

## Resources

| SU (estimate / cap) | Scratch peak | Project (reduced) | Granite |
|---|---|---|---|
| ≈ 2 / 20 (the D8 crop pass in one `shared` 16-core job; the rest on the login node) | < 1 GB (`work/`) | 0 (reads only) | — |

Balance on 2026-12-07: 399,826 SU. Project 94.9% full; this step writes
nothing there. Git additions: < 20 MB (figdata + figures).

## State

- 2026-12-07: plan written; approved by the user the same day.
- 2026-12-07: P2–P6 done (no runs). `jfm_lib`, style, ledger, templates written; C1–C7 PASS
  (`results/scores.json`, `results/c1_c2_reference.json`); 0 SU. Deviations listed in REPORT §3.
- 2026-12-07: P7, REPORT.md written. P8: accepted by the user; committed and pushed. There is no
  scratch to delete (scratch was not used).
