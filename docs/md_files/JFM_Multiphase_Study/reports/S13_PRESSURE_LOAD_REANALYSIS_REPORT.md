# S13 · Re-analysis of the pressure load on fixed pairs

**2 December 2026.** The "wrong pressure load" is not a load error. The disks receive the pressure integrated through the diffuse meniscus, and that integral matches σκ at 70–75° to within 5%. The +11% at 75° is the bulk-to-bulk pressure difference, which overshoots because the meniscus is not at Cahn–Hilliard equilibrium across its width. Inside the band the pressure has a suction lobe on the gas side that compensates the overshoot. Near the stand/fold transition the force error is worth about 1.5° of contact angle or less, so the 70–75° bracket stands. The coarse-grid excess at 40–60° comes from the same lobe, which is not compensated there. It shrinks on D/h = 150 at 40–60°, but not at 70°.

**3 December, new fixed pairs (§6).**
- **Convex bridges, 90–120°:** there is no suction lobe, so the band-integrated jump stays 4–7% above σκ. The force is 2.5–12% above the model at θ_app, which is still about 1° of contact angle.
- **Pe × 4:** the ψ dipole does not follow the CH mobility; the circulation slows instead.
- **Clip and MCL switched off:** the test is inconclusive, because the wetting condition is lost with them.
- **70° on D/h = 150:** the excess at θ_app is +4%, against +2.5% on D/h = 100.

**4 December, last two runs (§6.4, fig. 6).**
- **75° on D/h = 200:** the bulk-jump excess converges (+12.7%, +8.3% and +4.1% on D/h = 100, 150 and 200). The force equals the model at θ_app within 0.1% on D/h = 150 and 200.
- **90° on D/h = 150:** the excess at θ_app halves (+11.7% → +6.2%), which is 0.5° of contact angle.

§1–5 use saved fields only.

Re-analysis script: `analysis/scripts/S13_pressure_reanalysis.py` → `analysis/data/S13_pressure_reanalysis.csv`; figure `S13_figure.py` → `analysis/figures/S13_pressure_reanalysis.png`; liquid budget `S13_mass_budget.py` → `analysis/data/S13_mass_budget.txt`. Cases: the gap 0.05 D fixed pairs of S9, S10 and S11 (20°, 40°, 60° and 75° on both grids, 70° on D/h = 100, and 75° on D/h = 150 with Cn = 0.0075), averaged over the outputs t = 1.1–1.5. New runs (§6): `runs/S13_open_points/` (generator `tools/gen_S13_open_points.py`), analysis `S13_new_runs.py` → `analysis/data/S13_new_runs.csv`, figures `S13_new_figures.py` → `analysis/figures/S13/fig2–fig5`.

![S13 re-analysis](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/figures/S13/S13_pressure_reanalysis.png)

*Left and centre: pressure and Kψ along the midplane through the upper neck (40° and 75°, D/h = 100). Right: pair attraction relative to the bridge model at the imposed angle.*

## 1. The control volume closes on the recorded reaction

The code's momentum right-hand side is −2∇p + f_σ, with f_σ = 2Kψ_f∇C_L on faces that pass the CSF masks (`VOF_DIFFUSE.c:1603–1690`), where K = 6√2/(Cn We). At rest, the x-force on a disk equals Σ(−∂p/∂x + Kψ_f ∂C_L/∂x) h² over any control volume that contains its immersed-boundary support. Taking the volume r < R + 0.1 D around the left disk, cut at the midplane:

| Case | Recorded F_IBM | CV total | of which pressure | of which CSF | ghost-ψ faces |
|---|---:|---:|---:|---:|---:|
| 20°, 100 | 3.285 | 3.414 | 2.871 | +0.544 | −0.077 |
| 20°, 150 | 2.672 | 2.745 | 2.317 | +0.428 | −0.143 |
| 40°, 100 | 2.090 | 2.138 | 2.079 | +0.058 | −0.011 |
| 40°, 150 | 1.729 | 1.754 | 1.796 | −0.042 | −0.043 |
| 60°, 100 | 0.387 | 0.396 | 0.404 | −0.008 | −0.002 |
| 60°, 150 | 0.243 | 0.241 | 0.243 | −0.002 | +0.004 |
| 70°, 100 | −0.574 | −0.583 | −0.587 | +0.004 | 0.000 |
| 75°, 100 | −1.009 | −1.028 | −1.053 | +0.026 | +0.003 |
| 75°, 150 | −0.935 | −0.959 | −0.985 | +0.027 | 0.000 |
| 75°, 150, Cn .0075 | −0.970 | −0.993 | −1.019 | +0.026 | +0.001 |

- **The balance closes within 1–4%**, with the CV total systematically about 2% above the record (viscous and unsteady terms are left out). The 75° pressure part reproduces the S10 `pressure_load` of −1.053.
- **At 40–75° the load is pressure.** The CSF inside the volume is at most 0.06. At 20° it reaches about 0.5, because the 20° meniscus runs into the rim.
- **The MCL-extended ψ is ruled out at 60–75°.** Unmasked faces that average a ghost-cell ψ carry at most 0.004 there. They are not negligible at 20°.
- **The transfer to the disk is ruled out as the error source.**

## 2. The pressure through the meniscus is not a step

Along the midplane the pressure does not jump from p_L to p_G at C_L = 0.5. It has a suction lobe inside the band, on the gas side (figure, left and centre):

| Case | Bulk Δp (probe) | σκ, local apex fit | Band-integrated Δp = ∫(p − p_G)dy / 2s | Lowest p − p_G in the band |
|---|---:|---:|---:|---:|
| 40°, 100 | −4.086 | −4.050 | −4.477 | −5.27 |
| 40°, 150 | −3.699 | −3.592 | −3.876 | −4.28 |
| 60°, 100 | −0.500 | −0.497 | −0.855 | −2.99 |
| 60°, 150 | −0.299 | −0.349 | −0.513 | −2.41 |
| 70°, 100 | +1.459 | +1.296 | +1.231 | −0.91 |
| 75°, 100 | +2.411 | +2.139 | +2.197 | −0.51 |
| 75°, 150 | +2.255 | +2.083 | +2.057 | −1.08 |
| 75°, 150, Cn .0075 | +2.428 | +2.173 | +2.126 | −1.04 |

- **At 70–75° the bulk jump is 8–13% above σκ, but the band-integrated jump is within −5% to +3% of it** (absolute −0.07 to +0.06). The suction lobe offsets the raised bulk liquid pressure.
- **At 40–60° the bulk jump matches σκ (local fit), but the band-integrated jump is more negative**, by 0.43 and 0.36 on D/h = 100 and 0.28 and 0.16 on D/h = 150. Nothing offsets the lobe there, so it adds attraction. It shrinks with refinement.
- **The +12% at 40° (D/h = 100) in S10–S12 is a fit artefact.** The global circle fit includes contour points near the contact regions and reads κ about 10% low. The local apex fit gives a bulk-jump excess of 0.9%. The 75° excess survives the local fit.

## 3. The disks feel the band-integrated pressure

With the neck height 2s from the C_L = 0.5 contour (corrected totals from the S10 rim replays and the S11 report):

| Case | Model at θ | Model at θ_app | Recorded total | 2σ − ∫(p − p_G)dy | 2σ − Δp_bulk·2s | θ_app |
|---|---:|---:|---:|---:|---:|---:|
| 40°, 100 | 3.114 | 3.363 | 3.652 | 3.732 (+2.2%) | 3.550 | 35.41° |
| 40°, 150 | 3.114 | 3.298 | 3.297 | 3.448 (+4.6%) | 3.366 | 36.64° |
| 60°, 100 | 1.784 | 1.896 | 2.048 | 2.057 (+0.4%) | 1.889 | 58.50° |
| 60°, 150 | 1.784 | 1.844 | 1.899 | 1.896 (−0.2%) | 1.795 | 59.19° |
| 70°, 100 | 1.007 | 1.043 | 1.0695 | 1.066 (−0.3%) | 0.957 | 69.55° |
| 75°, 100 | 0.600 | 0.616 | 0.609 | 0.600 (−1.6%) | 0.497 | 74.81° |
| 75°, 150 | 0.600 | 0.682 | 0.683 | 0.668 (−2.3%) | 0.573 | 74.00° |
| 75°, 150, Cn .0075 | 0.600 | 0.633 | 0.649 | 0.634 (−2.4%) | 0.489 | 74.60° |

Percentages in brackets compare with the recorded total.

- **The neck estimate from the band-integrated pressure tracks the recorded force within −2.4% to +4.6%.** The estimate from the bulk probe misses by 10% at 70° and 16–25% at 75°. This is what the grain transmits.
- **Two effects make up the force excess over the model at the imposed θ:**
  - **The realised apparent angle θ_app** sits 0.2–1° below θ at 60–75° and 3.4–4.6° below at 40°. It is steady (spread ≤ 0.06° over t = 1.1–1.5). It accounts for the whole fine-grid excess at 40° and 75° (+0.0% and +0.1% at θ_app).
  - **The uncompensated suction lobe at 40–70° on the coarse grid**: +8.6%, +8.0% and +2.5% at θ_app for 40°, 60° and 70°. It drops to 0% and +3% on D/h = 150.
- **The liquid inventory is not the cause.** The sharp half-bridge areas are 0.0212–0.0220 against the seeded 0.021. Using them in the model lowers it by 1–4% and leaves the coarse residual in place.

## 4. Why the meniscus is not at equilibrium

In the potential form, a uniform ψ gives f_σ = ∇(KψC_L). That is an exact gradient, so it balances the pressure exactly and leaves no spurious current. Here ψ is not uniform across the band at the neck:

| Case | Kψ, liquid side (C_L > 0.7) | Kψ, gas side (C_L < 0.3) | Equilibrium (σκ) | \|u·∇C\| | \|Pe⁻¹∇²ψ\| | Correlation | \|v\| in band |
|---|---:|---:|---:|---:|---:|---:|---:|
| 40°, 100 | +4.5 | −12.5 | −4.05 | 0.64 | 0.47 | 0.78 | 0.044 |
| 40°, 150 | +2.6 | −10.2 | −3.59 | 0.46 | 0.31 | 0.81 | 0.022 |
| 60°, 100 | +7.9 | −7.6 | −0.50 | 0.31 | 0.31 | 0.80 | 0.016 |
| 60°, 150 | +6.1 | −6.4 | −0.35 | 0.25 | 0.24 | 0.85 | 0.011 |
| 70°, 100 | +6.8 | −3.5 | +1.30 | 0.14 | 0.13 | 0.79 | 0.008 |
| 75°, 100 | +7.5 | −2.2 | +2.14 | 0.14 | 0.11 | 0.74 | 0.008 |
| 75°, 150 | +8.9 | −4.0 | +2.08 | 0.22 | 0.20 | 0.84 | 0.009 |

- **Each meniscus sits in a steady circulation that crosses the interface.** Within the band, advection by the flow balances CH diffusion (correlation 0.74–0.88, matching magnitudes). That diffusion needs a ψ dipole across the band: positive on the liquid side, negative on the gas side. The dipole produces both the bulk pressure offset and the suction lobe. The spurious currents (u_max 0.4–0.75, S12) are part of this same state, not a separate error.
- **What keeps the state going is not identified.** A closed CH–NS system would relax to uniform ψ and zero current, so a non-conservative step must sustain it. Over t = 1.1–1.5 the liquid budget (D/h = 100) shows a clip ↔ MCL exchange at every angle, largest at small θ:

  | θ | Clip | MCL | C1-B correction |
  |---|---:|---:|---:|
  | 20° | −0.095 | +0.122 | −0.027 |
  | 40° | −0.057 | +0.068 | −0.012 |
  | 60° | −0.056 | +0.060 | −0.004 |
  | 70° | −0.040 | +0.041 | −0.0006 |
  | 75° | −0.034 | +0.034 | +0.0001 |

  Rates are in D² per t_g; one bridge holds 0.042 D². On D/h = 150 the rates are about 0.75 of these.
- **Hypotheses tested and not supported:**
  - **A cycle at 75° only** (clip, then C1-B re-adding liquid at the convex meniscus). The exchange runs at every angle and C1-B is idle at 75°.
  - **A clipped gas tail.** ψ next to exactly clipped cells (C_L = 0 or the 1 − C_S cap) is no more extreme than elsewhere.
  - **The wall-term mismatch.** Already refuted by S12.
- **Remaining candidates:** the clip/MCL rim cycle acting through the contact lines, and the unbalanced capillary force where the CSF is masked next to the rim. Separating them needs runs (§6).

## 5. Consequences for the study

Equivalent contact-angle offset = force excess ÷ |dF/dθ|, with model slopes of 0.057, 0.075, 0.080 and 0.082 per degree at 40°, 60°, 70° and 75°:

| θ | Excess over the model at θ: D/h 100 | D/h 150 | Part due to θ_app: 100 | 150 | Remainder (lobe): 100 | 150 |
|---|---:|---:|---:|---:|---:|---:|
| 40° | 9.5° | 3.2° | 4.6° | 3.4° | 5.1° | ≈ 0 |
| 60° | 3.5° | 1.5° | 1.5° | 0.8° | 2.0° | 0.7° |
| 70° | 0.8° | — | 0.45° | — | 0.3° | — |
| 75° | 0.1° | 1.0° | 0.2° | 1.0° | ≈ 0 | ≈ 0 |

- **Robust:**
  - the stand/fold bracket at 70–75° (S11);
  - the sign of the pull and its zero near 82° for gap 0.05 D;
  - the 20° and 40° outcomes.

  The bias near the transition is at most about 1.5° (70° on D/h = 150, §6.4), against a 5° spacing.
- **Restate finding 29:** the +11% at 75° is a bulk-pressure diagnostic that does not reach the grains. It is not a load error.
- **Absolute cohesion at 40–60° on D/h = 100 is about 8% high at θ_app** (+15–17% at the imposed θ). Quote forces from D/h = 150, or against θ_app.
- **Report θ in measured θ_app, not only the imposed angle.** The 1° shortfall at 75° on D/h = 150 is the whole "+14%".
- **The 30–150° extension is the exposed part:**
  - Above 80° the pull is a small difference of two loads, so 1° of θ_app is about ±40% of the pull at 80°.
  - Every bridge there is convex, so the bulk-pressure offset will be present in every case. The lobe compensates only below 90° (§6.1).
  - Moving grains have not been checked.
- **Correction to the 2 December discussion:** the spurious currents do matter, but as a symptom of the non-equilibrium meniscus, which is what shapes the band pressure. They do not act through their own dynamic pressure, which stays at 1–2% of the jump.
- **Suggested wording for the paper** (valid up to 75°; §6.1 limits it above):
  > "The bulk pressure difference across convex menisci exceeds σκ by 13%, 8% and 4% at D/h = 100, 150 and 200, because the diffuse meniscus carries a steady cross-interface Cahn–Hilliard flux. The pressure integrated through the interface, which is what loads the grains, matches σκ to within 5%. The pair force follows the bridge model at the measured apparent angle to within 0.1% at 75° on D/h = 150 and 200, and to within 4% at 60–70° on D/h = 150."

  This updates the 2 December version with the D/h = 200 run (§6.4).

  Above 90° the sentence needs: "and to within about 1° of contact angle for non-wetting bridges".

## 6. New fixed pairs (2–3 December)

The four tests proposed on 2 December, as fixed pairs from t = 0 to 1.5 at gap 0.05 D. They use the S11 corrected inputs: `ccf_disk_rim`, `ibm_face_reaction`, `ibm_weight_interior`, and C1-B on liquid only. Means are over t = 1.1–1.5, with the §1–3 diagnostics.

**Binaries.**
- `s3u` is the clean build of c2d2b282.
- `s3w` is s3u plus `[vof] rim_cycle_off_after`, which is uncommitted. After that time it skips three things: the per-stage clip, the clip in the C_S rebuild, and the MCL projection with its admissibility clip. ρ and μ then use a clamped C_L, so they stay positive while C_L itself is left as it is.
- With the switch off, s3w is bitwise equal to s3u over 200 steps (smoke tests in `runs/S13_open_points/_smoke/`).
- `s3v` missed the C_S-rebuild clip and is superseded. No production run used it.

**Same-binary controls.** They reproduce the earlier runs: 75° gives 0.6098 (0.6093 before), and 40° gives 3.674 (3.652). The 40° pair still drifts by −0.012 per 0.1 t_g.

| Run | θ | D/h | Change | Job | Status |
|---|---:|---:|---|---|---|
| `c075_ctl`, `c040_ctl` | 75, 40 | 100 | none (control) | 569159–60 | done |
| `c075_pe4`, `c040_pe4` | 75, 40 | 100 | Pe_CH = 480 (× 4) | 569161–62 | done |
| `c075_rimoff`, `c040_rimoff` | 75, 40 | 100 | `rim_cycle_off_after = 1` | 569163–64 | done |
| `c090`, `c105`, `c120` | 90, 105, 120 | 100 | — | 569165–67 | done |
| `f090` → `f090_b` | 90 | 150 | SMG → PFMG + SMG fallback | 569168 → 569803 → 570435 | done. f090 aborted at t = 0.49 (PCG+SMG breakdown, 905 misses in 60k solves). f090_b was resumed at t = 1.0 after the node104 outage; 7424 PFMG misses were redone by SMG, none fatal. |
| `f070` | 70 | 150 | SMG | 569169 | done |
| `s075` | 75 | 200 | Cn = 0.75 h, dt = 1.25e-5, SMG | 569170 → 570434 | done. Resumed at t = 1.0 after the node104 outage; 3 SMG misses in 120k steps. |

After a resume, the cumulative `vof_mass.dat` columns restart from 0. The budget rates over t = 1.1–1.5 are not affected.

### 6.1 Convex bridges: the compensation does not carry over above 90°

![convex bridges](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/figures/S13/fig2_convex_bridges.png)

*Left: midplane p − p_G through the upper neck (dotted lines: σκ). Centre: Kψ. Right: pair force relative to the model at the imposed θ.*

| θ | Bulk Δp vs σκ | Band Δp vs σκ | Lowest p − p_G in band | Recorded | Model at θ | Model at θ_app | θ_app | 2σ − ∫(p − p_G)dy |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 75° (control) | +12.7% | +2.7% | −0.51 | 0.610 | 0.600 | 0.616 (−1.1%) | 74.81° | 0.600 (−1.6%) |
| 90° | +10.9% | +7.3% | +0.01 | −0.749 | −0.654 | −0.670 (+11.7%) | 90.20° | −0.780 (+4.2%) |
| 105° | +6.3% | +4.2% | +0.09 | −2.065 | −1.894 | −1.978 (+4.4%) | 106.06° | −2.130 (+3.1%) |
| 120° | +5.0% | +3.9% | +0.35 | −3.300 | −3.036 | −3.218 (+2.5%) | 122.59° | −3.407 (+3.3%) |

σκ comes from the local apex fit at 75° and 90°, and from the global fit at 105° and 120°, where the apex fit returns the wrong sign.

- **There is no suction lobe at or above 90°.** The gas-side Kψ stays positive (+2.0, +3.5 and +7.4). Nothing offsets the raised bulk pressure, so the band-integrated jump stays 4–7% above σκ.
- **The band-integrated pressure still predicts the recorded force within 3–4%.** The mechanism of §3 holds; only the compensation is gone.
- **The force excess is still about 1° of contact angle.**
  - The excess over the model at θ_app is 0.95°, 1.05° and 1.07° (model slopes −0.083, −0.083 and −0.076 per degree).
  - Against the imposed θ it is 1.2°, 2.1° and 3.5°, because θ_app overshoots θ for non-wetting bridges (+0.2°, +1.1° and +2.6°).
- **Relative to the pull it is large near the zero.** At 90° the error is 12% of the repulsion; at 80° it would be larger still (§5).
- **The CSF share of the control-volume load grows with θ** (0.16, 0.41 and 0.75 against 0.03 at 75°). The convex meniscus meets the rim inside the control volume, as the 20° meniscus does.
- **On D/h = 150 the 90° error halves** (§6.4). The force is +6.2% over the model at θ_app (0.5°) and +2.7% over the model at θ (0.2°). θ_app = 89.74°.
- **Non-wetting bridges stay attached and steady.** θ_app varies by < 0.001° over t = 1.1–1.5, and the force varies by < 0.1%.

### 6.2 CH mobility (Pe × 4): the ψ dipole is not set by the mobility

![mobility](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/figures/S13/fig3_mobility.png)

| Case | Kψ liquid / gas | \|u·∇C\| | \|Pe⁻¹∇²ψ\| | \|v\| in band | Bulk Δp vs σκ | Band Δp − bulk Δp | θ_app | Recorded vs model at θ_app |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 75°, Pe 120 | +7.5 / −2.2 | 0.144 | 0.109 | 0.0084 | +12.7% | −0.21 | 74.81° | −1.1% |
| 75°, Pe 480 | +8.0 / −1.9 | 0.073 | 0.029 | 0.0045 | +13.3% | −0.21 | 75.05° | −2.3% |
| 40°, Pe 120 | +4.5 / −12.5 | 0.638 | 0.471 | 0.044 | +0.9% | −0.39 | 35.41° | +9.2% |
| 40°, Pe 480 | +7.5 / −14.7 | 0.213 | 0.153 | 0.014 | +6.6% | −0.50 | 37.48° | +13.5% |

- **The steady advection–diffusion balance would scale the dipole with Pe** (× 4 at fixed flow). Instead, at 75° the dipole is unchanged and the flow slows by half. At 40° the dipole grows by 20–70% and the flow slows by a factor of 3.
- **So the dipole is imposed, and the circulation adjusts to carry the flux the dipole drives.** That points at a source fixed at the rim, not in the band.
- **θ_app moves toward the imposed angle with lower mobility** (40°: 35.4° → 37.5°; 75°: 74.81° → 75.05°).
- **The coarse 40° residual at θ_app grows** (+9.2% → +13.5%) with a deeper lobe (−5.3 → −6.1). The mobility does not cure it.

### 6.3 Clip and MCL projection switched off: inconclusive

![rim off](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/figures/S13/fig4_rim_off.png)

| t | 75°: force | θ_app | 40°: force | θ_app |
|---|---:|---:|---:|---:|
| 1.0 (switch) | 0.610 | 74.8° | 3.708 | 35.5° |
| 1.1 | 1.295 | 65.3° | 1.588 | 38.0° |
| 1.2 | 1.313 | 68.5° | −0.776 | 87.5° |
| 1.3 | 0.733 | 69.2° | −1.840 | 105.9° |
| 1.4 | −0.124 | 81.1° | −2.223 | 111.2° |
| 1.5 | −0.805 | 91.9° | −2.330 | 110.9° |

- **The MCL projection is what holds the contact angle.** Without it the frozen extension does not keep the angle. Both bridges drift past 90°, and the 40° bridge settles near 111° and repels.
- **Without the clip, C_L reaches −0.025 in the gas.** The liquid integral grows by 1.8% (75°) and 5.1% (40°), with C1-B taking back part of it.
- **The circulation does not stop.** Max |u| rises to 1.4–1.5 while the angle relaxes.
- **The test cannot separate the rim cycle from the wetting condition.** A redesign would keep the MCL projection and switch off only the clip, or make the clip ↔ MCL exchange conservative.

### 6.4 Grid convergence at 70°, 75° and 90° (Cn = 0.75 h)

![convergence](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/figures/S13/fig6_convergence.png)

*Left: bulk and band-integrated jump over σκ. Centre: θ_app − θ. Right: force over the model at θ and at θ_app.*

**75°:**

| D/h | Bulk Δp vs σκ | Band Δp vs σκ | Lowest p − p_G | \|v\| in band | θ_app | Recorded | vs model at θ | vs model at θ_app | 2σ − ∫(p − p_G)dy |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | +12.7% | +2.7% | −0.51 | 0.0084 | 74.81° | 0.610 | +1.6% (0.1°) | −1.1% | 0.600 (−1.6%) |
| 150 | +8.3% | −1.2% | −1.08 | 0.009 | 74.00° | 0.683 | +13.8% (1.0°) | +0.1% | 0.668 (−2.3%) |
| 200 | +4.1% | −1.2% | −0.53 | 0.0039 | 74.58° | 0.635 | +5.8% (0.4°) | +0.0% | 0.616 (−3.1%) |

- **The bulk-pressure excess is a resolution error.** It falls roughly in proportion to h (and Cn = 0.75 h): +12.7% → +8.3% → +4.1%. Finding 29's "+11% at all resolutions" no longer holds.
- **The force follows the model at the measured θ_app on every grid** (−1.1%, +0.1%, +0.0%). All of the force error at 75° is the apparent-angle shortfall.
- **θ_app does not converge monotonically** (−0.19°, −1.00°, −0.42°). The offset stays below 1° on every grid.

**70° and 90°:**

| Case | Bulk Δp vs σκ | Band Δp vs σκ | Lowest p − p_G | θ_app | Recorded | vs model at θ | vs model at θ_app | 2σ − ∫(p − p_G)dy |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 70°, D/h 100 (S11) | +12.6% | −5.0% | −0.91 | 69.55° | 1.0695 | +6.2% | +2.5% | −0.3% |
| 70°, D/h 150 | +8.3% | −9.9% | −1.72 | 69.12° | 1.1197 | +11.2% | +4.0% | −0.9% |
| 90°, D/h 100 | +10.9% | +7.3% | +0.01 | 90.20° | −0.749 | +14.5% | +11.7% | +4.2% |
| 90°, D/h 150 | +7.0% | +4.3% | −0.02 | 89.74° | −0.671 | +2.7% | +6.2% | +6.3% | Bulk Δp vs σκ | Band Δp vs σκ | Lowest p − p_G | θ_app | Recorded | vs model at θ | vs model at θ_app | 2σ − ∫(p − p_G)dy |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 70°, D/h 100 (S11) | +12.6% | −5.0% | −0.91 | 69.55° | 1.0695 | +6.2% | +2.5% | −0.3% |
| 70°, D/h 150 | +8.3% | −9.9% | −1.72 | 69.12° | 1.1197 | +11.2% | +4.0% | −0.9% |

- **The fine grid does not reduce the 70° excess.** θ_app is further from θ (−0.88° against −0.45°), and the lobe is twice as deep and over-compensates.
- **The band-integrated pressure still gives the recorded force within 1%.**
- **The equivalent angle offset is 1.4°** (0.9° from θ_app, 0.5° from the lobe), against 0.8° on D/h = 100. §5 is corrected to "≤ 1.5°". The 70–75° bracket still stands against the 5° spacing.
- **At 90° the fine grid halves the error** at θ_app (11.7% → 6.2%, i.e. 0.95° → 0.47°). The bulk jump converges as it does at 75°.

### 6.5 Visuals

![fields](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/figures/S13/fig5_fields.png)

*Every new run at t = 1.5: p − p_G (solid masked), C_L = 0.5 and streamlines.*
- The blue band on the gas side of the 40°, 70° and 75° menisci is the suction lobe. It is absent at 90–120°.
- Each meniscus sits between counter-rotating cells on both sides.
- Pe × 4 halves max |u| at 75° (0.42 → 0.27).
- All 12 runs are included; `f090_b` and `s075` were added on 4 December.

## 7. Open points for the next step

- **The source of the imposed ψ dipole at the rim.** §6.2 rules out the band, and §6.3 shows the MCL projection cannot simply be switched off. Candidate test: the clip alone off, MCL kept.
- **Convex bridges.** The force is right at θ_app within about 1°, but θ_app itself overshoots θ by 1–2.6° above 100°. The 30–150° extension should report θ_app, and the bias should be quoted in degrees, not percent.
- **Grid convergence.**
  - At 75° the force is right at θ_app on every grid, and the bulk excess converges.
  - At 70°, D/h 150 → 200 is missing.
  - Near the transition, the open part is θ_app itself, which scatters by up to 1° with no trend.
- **Not done:** moving grains; θ_app inside the S11 four-disk stacks.
