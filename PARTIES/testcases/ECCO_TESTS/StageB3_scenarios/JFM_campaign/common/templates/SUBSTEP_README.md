# Sub-step <id>: <title>

**Plan:** `docs/md_files/NASA-JPL/JFM_P1b_CAMPAIGN_PLAN.md` §7 (step <N>),
§4.<x> (group). **Inputs:** <sub-steps whose REPORT.md this one uses; runs
reused>. **State:** <P1 … P8, one line>; details in State at the end.

## Goal

<The questions this sub-step answers (plan §1.2 / §4), in two or three
lines.>

## Runs

| Case | Change from the reference deck | Grid | Nodes × wall | SU estimate | Raw GB | Control |
|---|---|---|---|---|---|---|
| | | | | | | |

Built with `common/jfm_case.py <arguments>`; the decks are in `inputs/`.

## Declared criteria (before any result)

| # | Criterion | Requirement |
|---|---|---|
| C1 | Health | `jfm_health.py` PASS on every run |
| C2 | | |

## Analysis and deliverables

- **Figures** (plan IDs): <e.g. H-a, H-c → Fig. 7 panels>. Each figure gets
  `figdata/<fig>.npz` + `scripts/<fig>.py` + `figures/<fig>.pdf` (`.png`).
- **Ledger keys:** <e.g. `H.excess_ice_loss.g075`>.
- **REPORT.md** follows the template.

## Resources

| SU (estimate / cap) | Scratch peak | Project (reduced) | Granite |
|---|---|---|---|
| | | | |

## State

- <date>: plan written; waiting for approval.
