# P1b follow-up study — twins, resolution screening and allocation

**Analyzed 2026-10-04.** Baseline results: [RESULTS_20977443.md](RESULTS_20977443.md).
Design and run record: [YANG_ECCO_B3_P1b_SHELF.md](../../../../../../docs/md_files/NASA-JPL/YANG_ECCO_B3_P1b_SHELF.md).
Compact figures, JSON summaries and CSVs are saved in [default_refinement/](../results/default_refinement/).

**Finding:** the grain carries approximately one grain volume of meltwater below 4 d,
with a small stratification effect on its speed. The 24-to-32-cells/d comparison
passes the settling screen but **does not pass the scalar-transport screen**:
deep penetration changes by about 15%, and deep salt/tracer covariance flux profiles
by 23–37%. Larger production remains conditional on resolving that sensitivity.
The repaired-Yang production result is still outstanding.

## 1. Completed runs and the missing Yang segment

| Job | Case | Endpoint | State / cost |
|---|---|---|---|
| 21019097 | No-ice, stratified lid twin | t = 4.509 profiles; grain record t = 4.504 | Completed, 227.6 SU |
| 21019098 | No-ice, uniform T/S lid twin; passive initial meltwater tracer | Same endpoint | Completed, 212.3 SU |
| 21006081 | P2, 32 cells/d, default operator | t = 9.777 profiles / checkpoint; grain record t = 9.775 | Completed checkpoint-stop, 12,164.4 SU |
| 21019101 | Repaired-Yang strip control | t = 20.5 | Completed, 0.22 SU |
| 21021157 | Initial Yang segment, 128 ranks | t = 0.015269501953756393, step 20 | Completed checkpoint-stop, 14.72 SU |
| 21021949 | Yang continuation | No new solver steps | Failed in shell setup after 5 s, 0.89 SU |
| 21060999 | Corrected continuation | Never started | Canceled, 0 SU |
| **21061279** | Corrected Yang continuation, submitted in this study | Resumes the existing checkpoint | Pending, **4,800-SU cap** |

P2 was planned to reach t = 12; job completion signifies a successful saved segment,
not completion of that observation window. Its final bottom gap is 0.542 d and it
has not contacted the wall. Contact and the refined post-contact trail remain untested.

The October 2 continuation failed because `SLURM_SUBMIT_DIR` was the home directory,
despite `--chdir` setting the batch work directory. A provenance copy under `set -e`
therefore failed before `srun`. The corrected script copies Slurm's spooled script
from `$0`; shell syntax and Slurm acceptance were checked. All three checkpoint
files agree in time, and the binary matches build_v3. Exactly one Yang continuation
was submitted, with a directory lock, normal checkpoint-stop and automatic requeue
disabled. It preserves the earlier segment and does not start the physics again.

## 2. No-ice twins: stratification has a small speed effect

Both twins have the same 8 × 12 × 8 d box, no-slip lid, grain starting clearance,
default scalar operator, build_v3 and passive tracer. Only the T/S stratification
changes. P1b has an ice interface at y = 20 in a taller box. Compare centre depth
relative to each interface and require bottom clearance > 3 d for speed measurements.

| Grain depth | Uniform twin / P1b terminal − 1 | Stratified / uniform − 1 | P1b / stratified − 1 |
|---|---|---|---|
| 2 d | −18.21% | +0.033% | +1.94% |
| 4 d | −3.66% | −0.647% | +0.305% |
| 6 d | −0.617% | −0.791% | +0.062% |
| 8 d | −0.083% | −0.562% | +0.176% |

The slow approach to terminal speed is already present in uniform water. The
stratification perturbation is under 0.8% at the listed depths; it does not account
for the large initial speed deficit. The uniform comparison includes acceleration
from rest and the wall geometry, so it is **not a pure wall-drag measurement**.
P1b versus the stratified twin changes the ice kernel and boundary geometry together;
the near-ice difference cannot be assigned to physical melting alone.

**Tracer reference:** no ice and no source make the no-grain reference a no-flux
1-D diffusion problem with D = 1/56.8094. The saved initial mean profile agrees with
init 38 to 2.0×10⁻¹⁴, and the total integral matches the no-grain reference to
2.3×10⁻¹³ d³. Total tracer drift is ≤ 4.5×10⁻¹⁵ relative. The reference uses exact
temporal evolution of the discrete cell-centred diffusion matrix through a DCT;
it retains spatial discretization error. An independent matrix-exponential check
agrees to 1.7×10⁻¹⁶. No additional simulation is needed for this reference.

Transport is interpolated to **matched grain depths**, rather than selecting the
first saved profile after crossing a depth. At centre depth 8 d:

| Run | Excess below 4 d | Below 6 d | Below 8 d |
|---|---|---|---|
| P1b, matched default control | 1.1215 | 0.6196 | 0.08788 |
| Uniform lid twin, diffusion reference | 1.1475 | 0.6282 | 0.08824 |
| Stratified lid twin, diffusion reference | 1.1061 | 0.6169 | 0.08767 |

Values are grain volumes. The stratified twin carries 3.6% less below 4 d than the
uniform twin, while P1b is 1.4% above the stratified twin. The transported inventory
is therefore established by advecting the initial sublayer within this window;
continued melting is not required for the measured order-one signal. This does not
establish a physical melt-rate claim for P1b's default kernel.

Figure: [F7_twins.png](../results/default_refinement/F7_twins.png).

## 3. P2: settling passes; deep scalar transport remains sensitive

P1b and P2 use the same dimensional case and default operator. Refinement changes
24 → 32 cells/d: **dx, Cn and melt_band_eps decrease by 25%**, and the timestep cap
halves from 0.005 to 0.0025. This is a combined refinement screen, not independent
space/time convergence. P2's no-grain strip control is scaled by 4,096 to the
64 d² cross-section; the strip method was validated at 24/d against the full control.

**Settling:** on the common ice-clear, wall-clear centre-depth window 2–16.495 d,
maximum speed difference is **0.398% of peak**, below the declared 2% target.
Terminal means are 1.96512 and 1.96290 U_ref: P2 is 0.113% slower. Ambient control
S/tracer differences below 2 d are ≤ 1.8×10⁻⁵ / 7.4×10⁻⁶ at the sampled times;
T differs by up to 0.00186 there at t = 9.5.

**Transport:** subtract each run's own control and compare at equal grain position.
Normalize maximum absolute differences by the P1b penetration peak in the common
time window. Only nonzero signals ≥ 0.1 grain volumes enter this screen.

| Inventory below depth | Maximum normalized difference | P2 change when its profile sampling is coarsened to P1b's cadence |
|---|---|---|
| 2 d | 0.69% | 0.026% |
| 4 d | 0.54% | 0.069% |
| 6 d | 1.28% | 0.136% |
| 8 d | 3.64% | 0.279% |
| **12 d** | **14.99%** | **0.662%** |

The deeper discrepancy exceeds the 5% target. Its maximum occurs near grain depth
12.24 d, well before the bottom slowdown. Coarsening the fine profile cadence produces
a much smaller change; unequal sampling does not explain this difference. At t = 9.5,
the inventory below 12 d is 0.2170 versus 0.2333 grain volumes, a 7.5% endpoint change.
The shortfall is in the deep trail, not the order-one inventory below 4 d.

The liquid covariance flux profiles reinforce the result. At matched grain depth
12 d, maximum normalized S/tracer profile differences are **23.15%**; at 16 d,
**36.78%**. Temperature flux differences at those states are 1.93% and 4.67%.
The comparison uses the common liquid row window more than 2 d below ice and with
row height > 3.5 d, and normalizes by the larger sampled profile peak. These are
finite, non-negligible flux scales, not near-zero percentage ratios.

The two-run pair does not isolate whether space, time, diffuse width or moving-grain
scalar transport causes the sensitivity. Do not launch a larger production case
on the premise that increasing box size fixes it.

Figures: [F8_p2_resolution.png](../results/default_refinement/F8_p2_resolution.png),
[F9_p2_transport_audit.png](../results/default_refinement/F9_p2_transport_audit.png).

## 4. Health, melt artifacts and resolved-scale limits

| P2 diagnostic | Result |
|---|---|
| Relative salt drift | 2.70×10⁻¹⁴; absolute 3.32×10⁻¹¹ |
| Tracer minus net phase change | 6.29×10⁻⁷ relative; 9.87×10⁻⁸ absolute |
| Relative heat-budget error | 2.74×10⁻¹⁰ |
| Liquid tracer minimum in audited frames | 3.22×10⁻¹⁵ |
| Liquid salinity maximum in audited frames | 1 + 5.3×10⁻¹⁴ |
| Bulk-ice speed / domain maximum | ≤ 0.591%; absolute ≤ 7.28×10⁻⁵ m/s |
| Sampled velocity, S and tracer fields | Finite at t = 0, 1, …, 9 and the endpoint |
| Integrated dissipation to common endpoint | 517.29 versus 513.12; +0.81% |

Budget closure does not establish full numerical acceptance. Both resolutions
retain the wrong sign of net melt under the default kernel: at t = 9.5,
−0.4269 d³ (P1b) versus −0.3493 d³ (P2). Refinement changes the magnitude by 18.2%
without changing the sign. Wake ice below 0.5 d reaches 0.00407 versus 0.00130 d³,
a 68% decrease, but remains an unintended artifact.

Sampled wake tracer cuts have widths of approximately 0.81–1.25 d, spanning
20–40 cells. The frame locations differ by 0.167 d in grain depth, so these cuts
are descriptive and are not a matched-state acceptance test. Filament width and
particle resolution do not certify the thinnest scalar gradients, Batchelor scales,
or a converged DNS. No mixing-efficiency or effective-diffusivity claim is made.
P2's 0.2-code-unit field cadence permits approximately 0.39 d of grain displacement
at terminal speed, exceeding the roadmap's 0.25 d target. Its 0.025-unit profile
cadence and per-step grain records support the quantitative comparisons above;
future field sampling should be tightened for detailed moving-filament analysis.

## 5. Measured cost and the allocation decision

`mybalance` reports **48,591.7 SU** remaining on `phy250167` (386,853 total;
338,261.3 used). The only new submission is Yang continuation **21061279**:
5 wholenode nodes × 128 ranks × 7.5 h = **4,800 SU maximum**. Reserving that cap
leaves **43,791.7 SU**. No duplicate run, new concentration arm, new resolution arm
or P2 continuation was submitted.

**P2 pressure slowdown ([F10](../results/default_refinement/F10_p2_solver_cost.png)):**

| Time window | Median pressure seconds per step | Median largest HYPRE iteration count |
|---|---|---|
| 0–8 | 9.61 | 58 |
| 8–9.2 | 8.74 | 51 |
| 9.2–9.4 | 18.34 | 207 |
| 9.4–9.6 | 80.70 | 1,168.5 |
| 9.6–9.78 | 197.58 | 2,000 |

Individual HYPRE calls hit the cap at startup too, then recover; the late sustained
growth is the cost issue. The outer projection loop stays at iteration 0 in the
parsed records, so a capped individual call is not itself a fatal projection failure.
The run exits normally and preserves its checkpoint.

The last saved interval, t = 9.5995–9.7770, consumed 4.14 wall hours on 512 ranks,
or **11,928 SU per code-time unit**. Extrapolating that rate to t = 12 gives
**26.5k SU**, or **34.5k with 30% contingency**. This is not a bound: contact may
change solver cost again. The earlier average-rate estimate of 2.8k SU is unsuitable
for a continuation. Since finishing contact would consume most of the unreserved
balance without resolving the deep-tracer screen, it is deferred.

**Forward order for the allocation request:** first obtain the repaired-Yang
comparison using the completed strip control; then diagnose deep scalar sensitivity
with matched short refinements before bottom approach, and separately investigate
the pressure conditioning near the wall. A longer contact segment, additional
concentrations, a larger box or a 48/d case follows only after those questions have
a costed justification. Use these measured costs and the new Yang throughput when
requesting additional time; the roadmap's August hero/sweep estimates are historical,
not a current submission commitment.

## 6. Saved analysis and reproduction

Scratch artifacts remain under
`/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/analysis_twins/`
and `analysis_p2/`; provenance and queue/allocation snapshots are in
`analysis_followup_20261004/`. Compact outputs are copied to `results/default_refinement/`.
The full P2 frame audit is reused from `p2_frames.json`; the follow-up audit reads
saved profiles, particle trajectories, logs and field metadata, with no solver run.

```bash
cd PARTIES/testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf
python3 scripts/compare_twins.py --out /anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/analysis_twins
python3 scripts/compare_p2.py --skip-frames --out /anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/analysis_p2
python3 scripts/audit_followup.py --out /anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/analysis_p2
```

Use the Anvil anaconda/2025.06 Python. Omit `--skip-frames` only when the saved P2
frame audit must be refreshed. CSVs expose matched-depth transport, profile-sampling
sensitivity and per-step pressure cost; JSON files retain the metrics used above.
