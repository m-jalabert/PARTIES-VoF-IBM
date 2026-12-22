# JFM campaign: a sediment grain released beneath a melting ice-shelf base

DNS campaign (PARTIES, `build_jfm_v6`, cut-cell scalars) for a JFM paper on
**meltwater drag-down** and **melt enhancement** by sediment grains settling
from a melting ice–ocean interface. It extends the accepted cut-cell P1b pair
(cut24/cut32).

| Read | For |
|---|---|
| [PLAN.md](PLAN.md) | The science plan (§1–5), workflow and storage (§6), steps and sub-steps (§7), open decisions (§9) |
| `steps/<N>_<step>/<id>_<slug>/README.md` | A sub-step's approved plan and its live State |
| `steps/<N>_<step>/<id>_<slug>/REPORT.md` | A sub-step's results, figures and decision |
| `tools/registry.py` | All runs (`--refresh` for live Slurm state, `--find <case>` for paths) |

**Working with it.** One conversation per sub-step: *"let's move with
sub-step 0b of PhaseChange-ECCO"*. Claude boots from this page, presents the
sub-step plan and waits for approval, then runs it to its report (PLAN §6.3).

**Where data lives** (same relative path on every tier, PLAN §6.1):

| Tier | Root | Holds |
|---|---|---|
| git (here) | `~/PARTIES/PARTIES/JFM_campaign/` | plans, tools, decks, scripts, reports, ledgers, figure data, figures, article |
| scratch | `/anvil/scratch/x-mjalabert/JFM_campaign/steps/<N>_<step>/<id>_<slug>/` | `stage/`, `runs/`, `logs/`, `work/` (temporary, 30-day purge) |
| project | `/anvil/projects/x-phy250167/NASA-JPL/JFM_campaign/` | **No new JFM data (user, 2026-12-08).** Only what step 0 put there: `builds/` and the 0b cut pair |
| scratch (reduced) | `/anvil/scratch/x-mjalabert/JFM_campaign/steps/<N>_<step>/<id>_<slug>/reduced/` | reduced products from step 1 on (next to `runs/`; also archived to Granite) |
| Granite | `/nsf/access/bkhy/mjalabert/JFM_campaign/steps/<N>_<step>/<id>_<slug>/raw/` | full raw output: files ≥ 100 MB as they are + `small.tar` (Globus collection "NCSA Granite" only; `tools/jfm_archive.py`) |

## Status

Each sub-step edits **only its own row**. States: `planned`,
`plan-approved`, `running`, `analysing`, `review`, `done`, `skipped`.

| Sub-step | State | Date | Report | Note |
|---|---|---|---|---|
| 0a | **done** | 2026-12-07 | [REPORT](steps/0_infrastructure/0a_case_builder/REPORT.md) | Tools ready; smoke bit-identical to cut24 (171 SU); accepted |
| 0b | **done** | 2026-12-07 | [REPORT](steps/0_infrastructure/0b_reduction/REPORT.md) | Reduced pair + strips; publication numbers byte-identical; 3 SU; raw cut pair in JFM_campaign/…/0b_reduction/raw; accepted |
| 0c | **done** | 2026-12-07 | [REPORT](steps/0_infrastructure/0c_analysis_lib/REPORT.md) | jfm_lib + JFM style + ledger; C1 bit-identical (61/61); D3 core–ring footprint, D8 Sh_ex ≈ 18; 0 SU; accepted |
| 0d | **done** | 2026-12-08 | [REPORT](steps/0_infrastructure/0d_granite_archive/REPORT.md) | Cut pair + build + P1b archive_control on Granite (1.87 TB), C1–C7 PASS, 10/10 recalled bit-identical; 0 SU; tape recall test at ≥ 7 d (1a); accepted |
| 0e | done | 2026-12-07 | [REPORT](steps/0_infrastructure/0e_article_methods/REPORT.md) | `article/` compiles (JFM class); §2, §3, Table 1, App. A drafted; 0 numerals outside the ledger; 22 verified refs; 0 SU |
| 1a | **done** | 2026-12-09 | [REPORT](steps/1_reference/1a_persistence/REPORT.md) | Analysed from raw (reductions held); C3–C5 PASS; O1 growing (enh. 1.85% at t*=30); 7386 SU; accepted |
| 1b | **done** | 2026-12-09 | [REPORT](steps/1_reference/1b_mechanism_twins/REPORT.md) | Analysed from raw; s_melt ≈ 0 (R4 = R0 to 1e-6); passive drag-down +8–21 %; heat flux +1.9 % without melt; C2 FAIL immaterial; 4989 SU; accepted |
| 1c | **done** | 2026-12-09 | [REPORT](steps/1_reference/1c_credibility/REPORT.md) | R3 (grid) and R6 (wall) PASS all; R2 (dt/2) FAIL C2/C3: settling −1.3 %, drag-down +3.5…+8.6 %, ice loss +4.1 %; grid error opposite (+1.2 %), so 24/32 agreement is a cancellation; keep dt, quote both; 22470 SU; accepted |
| 2a | **done** | 2026-12-10 | [REPORT](steps/2_standoff/2a_standoff_pilots/REPORT.md) | Gates PASS; ΔV_I/R0: H025 1.10 (marginal), H300 0.04–0.06; drag-down M₄ ×0.27 at g = 3 d → **GO** for 2b; 6086 SU (H025 on slow nodes); accepted; plan: H600 → H200, 2c to reconsider |
| 2b | **done** | 2026-12-11 | [REPORT](steps/2_standoff/2b_standoff_sweep/REPORT.md) | Monotonic exponential collapse E_H ≈ 1.6 exp(−g/0.83 d), g₅₀ = 0.99 d (0.31 δ_S); power law rejected; M₂ → 0 at 3 d, M₈ 0.58; suction rank corr 1; 10.79k SU (+52 %, slow machine); accepted |
| 2c | skipped | 2026-12-11 | | H025_n32 not run (user, after 2b): near-ice end flattens; ℓ and g₅₀ set by 0.75–3 d; grid error from 1c R3; saves ≈ 12–16k SU |
| 3a | **done** | 2026-12-22 | [REPORT](steps/3_concentration/3a_dense/REPORT.md) | Hindered settling −17.5 % / −5.0 % (R0 = 0.92 × isolated, fit w∞ = SN +0.4 %); drag-down sub-linear (C04 M₄ 0.40); ice loss/grain linear at D16 (1.03), C04 0.86 at equal time; → 3b = C12 + C16; 1.69k SU; accepted |
| 3b | planned | | | |
| 4a | planned | | | |
| 4b | planned | | | |
| 4c | planned | | | |
| 5a | planned | | | |
| 5b | planned | | | |
| 6a | planned | | | |
| 6b | planned | | | |
| 7a | planned | | | |
| 7b | planned | | | |
| 8a | planned | | | Stretch goal |
| 8b | planned | | | Stretch goal |
| 9a | planned | | | |
| 9b | planned | | | |
| 9c | planned | | | |
| 10a | planned | | | |
| 10b | planned | | | |
| 10c | planned | | | |
| 10d | planned | | | |
