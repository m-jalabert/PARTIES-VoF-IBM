# Batch launchers

These launchers retain the historical resource limits, binary choices and checkpoint guards.
They expect flat scratch staging, not the organized source tree. Use
[stage_case.py](../scripts/stage_case.py) to copy existing inputs, scripts and jobs into a new stage.
Submit from that stage only after choosing the correct case, binary and costed resources.

`job_dev4.sh` runs the October 25 repair tests from a `make_dev4.py` stage. It also runs
`make_dev5.py`, `make_dev6.py` and `make_dev7.py` stages: pass `TAG=dev5`, `dev6`, `dev6s`, `dev7`
or `dev7s` (the `s` tags are the smoke stages) with `ARMS=a` or `ARMS=b`.
`job_bounded_yang.sh` and `job_resume_yang.sh` are the recorded campaign launchers; their
explicit stage/run guards still point at those archived scratch campaigns. Moving the scripts
did not change any completed simulation or submit a new job.
