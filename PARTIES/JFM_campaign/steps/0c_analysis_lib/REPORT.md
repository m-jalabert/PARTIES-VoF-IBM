# Sub-step 0c: analysis library, JFM style and ledger — report

**Date:** 2026-12-07. **Status:** **accepted by the user on 2026-12-07.**

## 1. Goal

Build the shared analysis layer: `tools/jfm_lib/` (reduced-product readers,
grain–control pairing, diagnostics D1–D9), the JFM figure style, and the
numbers ledger. Show that it reproduces the reference numbers of the cut
pair, give D3 (footprint) and D8 (near-grain exchange) their first
definitions, and draw three candidate paper panels.

## 2. Runs (no simulation)

| Case (alias) | Job | Grid | Health (`d9_health`, from the reduced product) |
|---|---|---|---|
| `R0_n24` (cut24) | 21795499 | 192×528×192 | PASS (H10 skipped: needs raw; 0a scored it PASS) |
| `R0_n32` (cut32) | 21795500 | 256×704×256 | PASS (same) |
| `R0_n24_ctrl` (strip24c) | 21795501 | 4×528×4 | PASS |
| `R0_n32_ctrl` (strip32c) | 21795502 | 4×704×4 | PASS |

**SU used: 0** (everything ran on the login node in minutes; the planned
`shared` job for D8 was not needed once D8 worked on a window around the
shell). Nothing was written to project.

## 3. Method

**Library** (`tools/jfm_lib/`, every module documents its definitions):

| Module | Content |
|---|---|
| `io.Run(case)` | finds the run by `registry.find()` (cases or aliases), reads only the folder holding `REDUCED_OK` |
| `pairing.Pair(case)` | grain − area-scaled control at equal time; ends at **D16** by default (`t_end=` overrides); refuses extrapolation. Ported from `plot_publication_curves.derive()` with the same arithmetic |
| `d1_settling` | depth, speed, w/w_SN, C_D = (4/3) Ga²/Re_p² against Schiller–Naumann |
| `d2_melt` | excess ice loss, enhancement, interval-mean rates, late-rate enhancement |
| `d3_footprint` | δh_I(x,z,t), radial profile, r₅₀, centre suppression (new) |
| `d4_dragdown` | M_D for D = 2, 4, 6, 8, 12 d; peaks; 24/32 comparison |
| `d5_fluxes` | ⟨v′q′⟩ profiles at grain depths, wake-window integrals, P1b 24/32 metrics |
| `d6_strat`, `d7_dissipation`, `salt` | mean S/T anomalies, dissipation, salt drift |
| `d8_exchange` | shell r = 0.75 d: content, net and gross flux, Sh_ex (new) |
| `d9_health` | wrapper on `tools/jfm_health.py` (one copy of the logic) |
| `jfm.mplstyle`, `jfmfig` | JFM style; `J.figure`, `J.label`, `J.res_line`, `J.save` (PDF check) |
| `ledger` | `Ledger.add/write`, `--check`, `--merge` |
| `tests/test_reference.py` | C1 + C2 regression; rerun after any library change |

Templates: `tools/templates/analyze_template.py`, `figure_template.py`.

**Definitions decided in this sub-step** (approved in the plan; details in
the module docstrings):
- **D3.** δh_I = [h_I(t) − h_I(0)]_grain − [h_I(t) − h_I(0)]_control. Each run is
  referenced to its own t = 0. The control's mean thickness comes from its
  profiles (ice_volume / area, every 10 steps), because the strip writes 3-D
  output only every 2.0. r₅₀ is the disc about the release point that holds
  50% of the box-integrated extra loss. A uniform loss gives 3.19 d in the
  8 × 8 d box.
- **D8.** Grain frame, shell r = 0.75 d, 4000 Fibonacci points, trilinear
  interpolation, u, v, w on the left cell faces.
  - Content: meltwater in the annulus 0.5 < r < 0.75 d.
  - Net flux N of F = (u − U_p)c − ∇c/Pe.
  - Gross fluxes F⁺ and F⁻ of the **anomaly** flux (q − q_far).
  - Sh_ex = F⁺ Pe / (A |c_shell − c_far|).

**Deviations from the plan:**
1. **D8 gross flux uses the anomaly.** With the plain flux, F⁺ for S and T
   was dominated by the throughput of the uniform background (Sh_S ~ 10⁴).
   The shell volume flux is ≤ 7 × 10⁻⁵, so N is unchanged.
2. **D8 for S and T: gross fluxes only, no Sh.** Late in the fall the shell
   anomaly of S and T tends to zero, and their Sh is then ill-conditioned.
   Sh_ex is reported for c only.
3. **The planned Fig. 4 inset is a side panel (b).** It was more legible.
4. **Velocity staggering checked, not assumed.** The discrete divergence of a
   snapshot is 10⁻⁶ with u_i at x_i − h/2, against 3 for the other
   convention. This is recorded in `io.py`.
5. **The 0a ledger has no `uncertainty` field.** `ledger.py --check` reads
   it as null and reports a note; the 0a file was not edited.

## 4. Declared criteria and scores

| # | Criterion | Requirement | Result | Verdict |
|---|---|---|---|---|
| C1 | Reference numbers | All publication_summary.json scalars ≤ 10⁻¹⁰ relative | **61/61, worst difference exactly 0** (bit-identical) | **PASS** |
| C2 | Reduced-only | No raw file opened | Audit hook: 14 files opened, all in `reduced/` or the campaign tree; 0 raw. h5py opens are C-level and not seen by the hook; they go only through `Run.h5`, which joins the reduced root | **PASS** |
| C3 | D1 | 14.36/14.34 mm/s, w/w_SN ≈ 0.92; C_D within 10% of SN | 14.369 / 14.351 mm/s and 0.921 / 0.920 at D16. At t* = 8.3: 14.358 / 14.342, as in §0.1. **C_D/C_D,SN = 1.096 / 1.098** | **PASS** (margin 0.2%) |
| C4 | D3 | Box integral = D2 excess to ≤ 0.1%; r₅₀ 24 vs 32 ≤ 10% | 6.6 × 10⁻¹¹ / 1.6 × 10⁻¹¹; r₅₀ 3.981 / 3.967 d (0.36%) | **PASS** |
| C5 | D8 | Shell budget ≤ 5% | max \|ΔM + ∫N dt\| / max \|ΔM\| = **1.03% / 0.63%** (37 intervals of 0.2, grain depth ≥ 1.5 d) | **PASS** |
| C6 | Style | Guidelines recorded; style meets them; vector PDF, fonts embedded, ≤ 5 MB | `results/jfm_guidelines.md` (3 sources, read 2026-12-07). `pdffonts`: STIX CID TrueType, embedded, no Type 3; PDFs 12–46 kB | **PASS** |
| C7 | Ledger | `--check` passes; every number has a key | 93 keys (70 new), 0 problems, 10 notes (0a uncertainty) | **PASS** |

## 5. Results

All numbers are at **D16** (t* = 8.176 / 8.199), the campaign end state. They
differ slightly from §0.1, which is at t* = 8.3 and is reproduced exactly by C1.

| Quantity | 24/d | 32/d | Ledger key (`R0.` + …) |
|---|---|---|---|
| Settling speed | 14.369 mm/s | 14.351 mm/s | `settling.final_speed.n*` |
| w/w_SN; C_D/C_D,SN | 0.921; 1.096 | 0.920; 1.098 | `settling.w_over_wSN`, `settling.C_D_over_SN` |
| Settling 24/32 difference | 0.43% | | `settling.diff_pct` |
| Excess ice loss | 3.144 × 10⁻³ d³ (6.00 × 10⁻³ V_g) | 3.089 × 10⁻³ d³ (5.90 × 10⁻³ V_g) | `melt.excess_ice_loss.n*` |
| Same, 24/32 difference | 1.76% | | `melt.excess_ice_loss.diff_pct` |
| Enhancement over the control | 1.77% | 1.71% | `melt.enhancement_pct.n*` |
| Late melt-rate enhancement | 2.31% | 2.27% | `melt.late_rate_enh_pct.n*` |
| Drag-down peak below 4 d | 0.970 V_g | 0.972 V_g | `dragdown.peak.D4.n*` (diff 0.36%) |
| Drag-down 24/32 difference, D = 2/4/6/8/12 d | 1.45 / 0.36 / 0.76 / 1.51 / 4.72% | | `dragdown.diff_pct.D*` |
| Wake ⟨v′c′⟩ integral at 4/8/12 d | −0.0100 / −0.0079 / −0.0013 U d | −0.0100 / −0.0079 / −0.0013 | `flux.wake_vc.D*.n*` |
| Worst flux 24/32 difference | 8.15% | | `flux.worst_diff_pct` |
| Max mean-S / mean-T change | 0.151 g/kg / 5.84 mK | 0.151 / 5.87 | `strat.max_dS`, `strat.max_dT` |
| **Footprint r₅₀** (uniform: 3.19 d) | **3.98 d** | **3.97 d** | `footprint.r50.n*` |
| Extra loss at the release point / control thinning | **−54%** | **−45%** | `footprint.centre_pct.n*` |
| Radius where the extra loss changes sign | 1.60 d | 1.59 d | `footprint.zero_radius.n*` |
| Outer-ring extra loss / control thinning | +4.1% | +3.9% | `footprint.ring_pct.n*` |
| Thinning rate at the release point / box mean, t* = 1 → D16 | 0.61 | 0.63 | `footprint.centre_rate_ratio.n*` |
| Peak meltwater in the grain shell | 0.580 V_g | 0.582 V_g | `exchange.shell_content_peak.n*` |
| Sh_ex (meltwater), grain depth 12 d → D16 | 18.35 ± 0.17 | 18.29 ± 0.17 | `exchange.Sh_ex_late.n*` |

**Findings worth carrying forward:**
1. **The melt enhancement is a ring, not a patch.**
   - Above the release point, the ice melts **less** than the control (−45 to
     −54% of the control thinning) out to r ≈ 1.6 d.
   - The extra loss comes from an outer ring (+4%) that fills the rest of the
     periodic 8 × 8 d box. So r₅₀ (3.98 d) is larger than the uniform value.
   - The +1.7% net is therefore the small residual of a large negative core and
     a weak positive ring. Its value depends on how much ring the box holds,
     i.e. on the lateral period. **Group C (concentration) and group H
     (standoff) must report the core and the ring separately**, not only the
     net.
   - Everything except the very centre converges (r₅₀ 0.4%, zero crossing
     0.5%, ring 0.2 points). The centre value differs (−54 against −45%). With
     a t* = 1 baseline the two agree (−46 against −44%,
     `figures/qa_d3_baseline.png`): the difference comes from the release
     transient.
2. **The suppressed core is a persistent near-ice anomaly, not a set-up
   transient** (`figures/qa_near_ice.png`).
   - At 0.25 d below the ice above the release point, the strong downwash
     (v ≈ −0.35 U at t* ≈ 0.2) decays by t* ≈ 3.
   - A salinity deficit s′ ≈ −0.015 to −0.016 builds up and persists to D16
     at both resolutions. θ′ turns from −6 × 10⁻³ to +6 × 10⁻³.
   - Fresher water raises the local freezing point, which is consistent with
     slower melting.
   - The deficit is **not** matched by a meltwater-tracer excess (c′ is
     negative until t* ≈ 6). Its source (Yang salt operator near the band? salt
     pulled out of the sublayer by the wake?) is not identified from reduced
     fields alone. Step 1 (R4 melting-off and R5 passive twin) is the place to
     settle it.
3. **The grain carries a cold, fresh shell that leaks steadily.** The shell
   (0.5 < r < 0.75 d) holds up to 0.58 V_g of meltwater just after release.
   It sheds it one way: outward F⁺ ≈ N, inward F⁻ ≈ 0. The leakage Sherwood
   number falls to ≈ 11 near 3 d and rises to ≈ 18.3 at depth (grid-converged
   to 0.4%). Salt exchange mirrors it (inward). Heat flows in throughout: the
   grain conducts (conductivity_s = 1) and left the ice cold, with
   T_shell − T_far ≈ −0.07 still at 13 d. This is grain warming, not a
   surface Nusselt number.
4. **C_D is ≈ 10% above Schiller–Naumann**, at both resolutions. It is
   consistent with w/w_SN = 0.92 and is a box or confinement effect, not
   resolution. Step 1's box-size runs (R6, C16) can show it.

## 6. Figures

Paper candidates: vector PDF + PNG, JFM style, full text width (5.31 in).

- **`figures/fig04_dragdown_R0.pdf`** (→ Fig. 4). Data:
  `figdata/fig04_dragdown_R0.npz`; script: `scripts/fig04_dragdown_R0.py`.
  *Draft caption:* "Meltwater drag-down by a single grain (R0). (a) Excess
  meltwater below planes D = 2, 4, 6, 8 and 12d, in grain volumes, against
  grain depth D_p/d; solid lines 24 cells/d, dashed lines 32 cells/d. (b)
  Normalised difference between the two resolutions for each plane."
- **`figures/fig06_excess_ice_R0.pdf`** (→ Fig. 6 panels a, b). Data:
  `figdata/fig06_excess_ice_R0.npz`; script: `scripts/fig06_excess_ice_R0.py`.
  *Draft caption:* "Melt enhancement by the released grain. (a) Excess ice
  loss of the grain run over the area-scaled control, in units of 10⁻³ V_g;
  (b) the same as a percentage of the control's ice loss. Blue solid 24
  cells/d, vermilion dashed 32 cells/d; both end at D16."
- **`figures/fig02_footprint_R0.pdf`** (→ Fig. 2 panel). Data:
  `figdata/fig02_footprint_R0.npz`; script: `scripts/fig02_footprint_R0.py`.
  *Draft caption:* "Ice-loss footprint at D16. (a) Extra ice thinning of the
  grain run, −δh_I, over the control's mean thinning, 24 cells/d; the cross
  marks the release point and the dashed circle r₅₀. Blue: less melting than
  the control; vermilion: more. (b) Azimuthal mean against distance from the
  release point; vertical lines r₅₀ (24/d solid, 32/d dashed) and, dotted,
  r₅₀ of a uniform loss."

QA (PNG only; data in `figdata/qa_*.npz` and `results/d8_rows_*.json`;
script `scripts/qa_figures.py`): `qa_d3_baseline.png`, `qa_near_ice.png`,
`qa_d8_exchange.png`, `qa_drag.png`.

## 7. Limits and caveats

- **One box, one standoff.** The core–ring structure is shown for R0 only;
  its box dependence is a hypothesis for groups C and H.
- **Near-ice salinity deficit.** It is not explained by the meltwater tracer
  (finding 2). Interpretation waits for step 1.
- **D8 sampling.** The crop is every 0.2 (42 frames). The budget closes to 1%,
  but the first 0.2 after release (shell in the ice band, depth < 1.5 d) is
  excluded from C5 and from Sh_ex.
- **D8 content.** The annulus uses interpolated c, not the exact cut-cell
  fractions. The C5 residual (≤ 1%) bounds the effect.
- **C2 coverage.** The audit hook sees Python-level opens only. HDF5 opens are
  guarded by construction (`Run.h5` joins the reduced root); the test does not
  prove it.
- **C3 margin.** C_D/C_D,SN = 1.096–1.098 against a 10% threshold: it passes,
  but by 0.2%.
- **D6b** (sorted background PE) is deferred to step 1, as planned.

## 8. Decision and consequences

`jfm_lib` is ready. It reproduces the P1b numbers bit for bit from reduced
products, and the ledger holds the first R0 reference numbers at D16.
- **Every later sub-step** analyses through `Pair(case)` and the D-modules,
  copies `tools/templates/`, and reruns `tools/jfm_lib/tests/test_reference.py`
  after any library change.
- **Ledger convention:** campaign numbers at D16 (`R0.*`). The §0.1 values at
  t* = 8.3 remain reproducible with `Pair(case, t_end=8.3)`.
- **Step 1 (R group):** add the core/ring split to the deliverables. Use
  R4/R5 to identify the source of the near-ice salinity deficit, and check
  C_D against box size.
- **Steps 2–3 (H, C):** report `footprint.centre_pct`, `ring_pct`,
  `zero_radius` and r₅₀/r₅₀,uniform next to the net enhancement.
- **0e** uses `jfm.mplstyle` / `jfmfig` and the guidelines file.
