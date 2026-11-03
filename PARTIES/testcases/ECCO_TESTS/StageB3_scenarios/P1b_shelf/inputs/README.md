# Inputs

The files at this level are the historical base production template and physical record.
`ctrl`, `smoke`, `gate`, `diag`, `dev3` and `variants` contain their named input families.

Exact decks for the latest completed comparison are in [completed_runs/](completed_runs/):
`yang_24`, `yang_32`, `control_yang_24` and `control_yang_32`. Their manifest records source runs and hashes.
The 24-cell snapshot retains the continuation's `resume=1`; its full checkpoint remains in scratch.

The generator [prepare.py](../scripts/prepare.py) writes to `inputs/` by default, or to an
explicit `--out` directory. Regenerating the template is distinct from restoring a completed run.
The staging helper [stage_case.py](../scripts/stage_case.py) copies existing inputs into a new flat stage.
