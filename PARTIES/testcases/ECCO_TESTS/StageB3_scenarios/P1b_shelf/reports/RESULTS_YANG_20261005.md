# Repaired-Yang P1b — completed run and bounded P2 follow-up

**Follow-up, October 6:** the matched Yang P2 is now completed and analyzed in
[RESULTS_YANG_P2_20261006.md](RESULTS_YANG_P2_20261006.md). Settling passes,
but deep transport remains sensitive. Added early field samples exceed the
1% rigidity criterion in both runs; the rigidity result below applies only
to the original sample set. The follow-up also identifies a startup
mask/capacity-consistency lead for the salt jump. Submission and queue status
below are historical.

**Analyzed 2026-10-05.** The continuation **21061279 COMPLETED** with exit 0
after 6 h 40 min 33 s on 640 ranks (**4,272.53 SU**, within the 4,800 cap).
It resumed the existing 21021157 segment and reached the intended t = 20.5.
Profiles finish at 20.5090, the grain record at 20.5040; the saved version-2
checkpoint and its Data/Particle files agree at t = 20.4990, step 4,130,
output index 205. The final few steps beyond that checkpoint are recorded,
but are not a later restart state.

**Finding:** the repair prevents the original instability and the coupled case
now has net melting. It does **not** close numerical acceptance: weighted salt
drift, local salinity overshoot and unintended wake ice remain. A bounded
repaired-Yang P2 diagnostic **21093999** and its no-grain control **21093997**
were submitted following the user's instruction to proceed. Larger production
and long contact continuations remain conditional.

Design/run record: [YANG_ECCO_B3_P1b_SHELF.md](../../../../../../docs/md_files/NASA-JPL/YANG_ECCO_B3_P1b_SHELF.md).
Previous default-operator refinement: [RESULTS_FOLLOWUP_20261004.md](RESULTS_FOLLOWUP_20261004.md).
Figure: [F11_yang_comparison.png](../results/yang_24/F11_yang_comparison.png).
Supervisor videos and saved Python:
[archived Yang videos](../media/archive/yang_24/README.md) (2D, grain close-up and 3D).

## 1. Melting, settling and transported meltwater

Yang uses the repaired build_v3 non-ice capacity C_L + C_S. Its matched no-grain
background is the completed strip24_yang **21019101**, scaled by 2,304 to the
8 × 8 d cross-section. Salt and tracer retain their different conventions:
Yang S is liquid salinity; tracer is a volume-averaged meltwater field.

| Quantity | Repaired Yang P1b | Default P1b |
|---|---:|---:|
| Net melt near t = 20.5 (d³) | **+0.4581** | **−0.3372** |
| Net melt at common t = 9.5 (d³) | +0.2131 | −0.4269 |
| Mean settling speed on the clear plateau | 14.362 mm/s | 14.353 mm/s |
| Contact time (code units, descriptive only) | 10.3490 | 10.3540 |
| Peak excess tracer below 4 d (grain volumes) | 1.2574 | 1.2563 |
| Excess below 4 d at grain depth 8 d | 1.1219 | 1.1215 |
| Excess below 12 d at grain depth 16 d | 0.21145 | 0.21122 |

The Yang control melts by 0.4466 d³ at its endpoint. Net ice loss is
nonnegative at all saved profile times in the grain run. This repairs the
sign of net melting, but is not a validated ocean melt-rate or transfer-law claim.
The sublayer is an evolving snapshot in a closed, slack-current box.

The maximum operator-induced speed difference on centre depths 2–16.49 d is
0.0631% of peak. Transport remains almost unchanged on the same window when
each grain run is compared with its own background. These are **operator
comparisons at 24/d**, not a Yang refinement result. The old default P2 cannot
serve as a same-operator refinement partner.

## 2. Health and remaining failures

The audit reads complete profiles and full physical-cell slabs from eleven
stored field frames at t ≈ 0, 0.7, 1, 2, 4, 6, 8, 9.5, 10.5, 15 and 20.5.
Duplicated high planes are excluded. Field extrema and rigidity bounds are
sampled, not certified over all steps or unsampled frames.

| Check | Result |
|---|---|
| Sampled T, S, tracer, velocity and phase fields | Finite |
| Minimum sampled liquid tracer | 3.22×10⁻¹⁵ |
| Maximum sampled bulk-ice/domain speed ratio | 0.806%, within 1% |
| Tracer/net-melt mismatch | ≤ 7.04×10⁻⁷ relative |
| Heat-budget error, B.2 normalization | ≤ 6.65×10⁻⁹ |
| Capacity-weighted salt maximum relative drift | **1.69×10⁻⁴ (0.0169%)** |
| Sampled liquid salinity range | **0.6281–1.03935** |
| Maximum ice below depth 0.5 d | **0.00555 d³**, about 1.06% of a grain volume |

**Correct salt accounting matters.** The inherited `analyze_profiles.py`
integrates S without capacity weighting and reports a 0.384% raw-field change.
That is not Yang's conserved salt inventory. The correct algorithmic inventory
for this build is

```text
Q_S = integral((clip(C_L + C_S, 0, 1) + 1e-6) * S) dV
```

This includes salt in the sediment extension, which is reported separately
from integral(C_L*S). Q_S starts at 1,228.8972, loses up to **0.2081** near
t = 1, and ends down **0.1700** at the last stored field. The matched control
loses only 0.000213 after area scaling, with maximum relative drift 1.74×10⁻⁷.
The coupled drift is real under the implemented capacity definition; it
cannot be explained by the unweighted diagnostic alone. It exceeds both the
original 10⁻⁸ target and the earlier 1-D Yang deviation of 1.8×10⁻⁵. Its small
fraction of the entire box does not establish negligible error for per-grain
transport. The cause is not yet isolated.

Salinity reaches 1.03935 near the grain surface at t ≈ 8, exceeding the
ambient value by 3.93%. The cell meets the established liquid-selection rule
(C_L ≈ 0.966, C_S ≈ 0.034). The short dev3 run had remained bounded through
t = 1.2; its success did not establish this longer bound. The ice wake also
persists: net melting alone does not close the no-new-ice criterion.

## 3. Pressure behavior and cost

There are no parsed pressure calls at the 2,000-iteration cap in this
continuation, and the outer projection remains at iteration 0. Median pressure
cost is about 2.23 s/step before t = 8, 2.34 s at t = 9.2–9.6, and 1.84 s
after t = 10.5. Field-to-field costs are approximately 196–223 SU per code-time
unit. This baseline crosses contact without the earlier P2 slowdown.

That comparison changes grid, operator and MPI allocation; it does **not**
prove that the repair cures the 32/d near-wall pressure-conditioning problem.
The original P2 checkpoint remains preserved and its contact continuation is deferred.

## 4. Submitted matched refinement diagnostic

| Job | Case | Observation window | Resources / cap |
|---|---|---|---|
| **21093997** | strip32_yang_short, matched no-grain control | t = 0–8.3 | 8 ranks, shared, 15 min; **2 SU** |
| **21093999** | p2_yang_short, repaired Yang at 32/d | t = 0–8.3 | 5 nodes, 640 ranks, 18 h; **11,520 SU** |

P2 depends on successful control completion. It starts a new refined case;
it does not convert or overwrite a 24/d checkpoint. Both jobs use the verified
build_v3 binary SHA256 `eb4090d9820474bce53201f76fa442bf020f546ea9d10eaf3e72ff2b8c4adabd`.
The staged numeric deck preserves all dimensional physics. It reduces dx,
Cn and melt_band_eps by 25%, changes Pe_CH consistently, and halves max_dt
to 0.0025 and the starting timestep to 0.00025. Fields every 0.1 allow about
0.20 d of grain travel, within the 0.25 d target; profiles remain every ten steps.
The strip background scales by 4,096 and uses zero buoyancy, following the
already validated horizontally uniform strip method.

Time 8.3 should cover matched grain depths through 16 d with bottom clearance
over 3 d, based on both recorded trajectories. It stops before the old P2
pressure-cost growth near t = 9.2. Score settling against 2%, and selected
nonzero tracer penetration and liquid covariance-flux profiles against 5%.
Also compare capacity salt drift, physical liquid salt, salinity overshoot,
net melt, wake ice, heat/tracer budgets, rigidity and actual cost. This is a
combined space/time/interface-width screen; it will not isolate those three
error sources or establish full DNS convergence.

The old P2's measured cost to t = 8 is 971.8 SU/code-time: approximately
**8,066 SU to t = 8.3**, **10,485 with 30% contingency**. Yang, a different MPI
allocation and more frequent fields may change throughput; the wall cap is
binding and both jobs have requeue disabled. Storage is about 0.9 TB for P2.
Shell syntax, scheduler acceptance, archived deck differences, control matching,
boundary header and executable hash were checked before submission.

Live balance at submission: **44,319.2 SU**. Combined outstanding caps:
**11,522 SU**, leaving **32,797.2 SU** after reservation. At the recorded queue
check the control is pending on Priority; P2 is pending on its control dependency.

**Subsequent live check:** the control completed in 84 s (**0.187 SU**) to
t = 8.3045 and released P2's dependency. P2 is now the only queued job,
pending on Priority. Balance **44,319.0 SU**, **32,799.0 SU** after reserving
P2's outstanding **11,520 SU** cap. The control checkpoint files agree, its
sampled fields are finite, and its net melt is positive.

## 5. Reproduction and artifacts

`analyze_yang.py` is a saved-data audit and never submits simulations:

```bash
/apps/anvil/external/apps/anaconda/2025.06/bin/python3 scripts/analyze_yang.py \
  --out /anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/analysis_yang_20261005
```

Use `--skip-frames` only to reuse the saved full-field audit. Summary, frame
and control inventories, transport CSVs, pressure-step CSV and F11 are copied
into `results/yang_24/`. Simulation inputs, plan, exact submission commands
and IDs are archived under scratch `submit_yang_p2_20261005/`; compact plan and
submission copies are saved beside the analysis. The original simulations and
historical analyses remain intact.
