# Scripts

| Task | Script |
|---|---|
| New paired movies and comparison graph | [make_refinement_videos.py](make_refinement_videos.py) |
| Verify both paired MP4s and saved-state provenance | [verify_refinement_videos.py](verify_refinement_videos.py) |
| Interior vs fluid tracer split (October 25) | [split_interior_tracer.py](split_interior_tracer.py) |
| Early bulk-ice motion location | [locate_early_ice_motion.py](locate_early_ice_motion.py) |
| Stage / score the dev4 repair tests | [make_dev4.py](make_dev4.py), [compare_dev4.py](compare_dev4.py) |
| Stage / score dev5 (A4 at 32/d, seal-off arm) | [make_dev5.py](make_dev5.py), [compare_dev5.py](compare_dev5.py) |
| Stage / score the repaired 24/32 pair | [make_repair_pair.py](make_repair_pair.py), [compare_repair_p2.py](compare_repair_p2.py) |
| Repaired strip controls vs October strips | [check_strip_controls.py](check_strip_controls.py) |
| Exact advective term of the Yang salt inventory | [salt_advection_budget.py](salt_advection_budget.py) |
| Support tracer budget: convection vs switching | [support_tracer_budget.py](support_tracer_budget.py) |
| Repaired 24/d run vs the October 5 run | [analyze_repair24.py](analyze_repair24.py) |
| Offline 2-D prototype of interior treatments (S0–S6) | [proto_capacity_transport.py](proto_capacity_transport.py) |
| Unit test of the exact cut-cell sphere geometry (C) | [test_scc.c](test_scc.c) |
| Stage / score dev6 (cut-cell tracer, build_v5c; `--smoke` for the short C24/U24 stage) | [make_dev6.py](make_dev6.py), [compare_dev6.py](compare_dev6.py) |
| Stage / score dev7 (cut-cell Yang salt, build_v6; no-ice twin NT24 for S + c = 1) | [make_dev7.py](make_dev7.py), [compare_dev7.py](compare_dev7.py) |
| Cut-cell pair movies (2D/3D) and figures (pair summary, dev6/dev7 validation) | [make_cut_pair_videos.py](make_cut_pair_videos.py), [make_cut_pair_figures.py](make_cut_pair_figures.py) |
| Full-domain salinity, meltwater and flow/settling movies (combined 2D/3D views) | [make_full_domain_videos.py](make_full_domain_videos.py) |
| Repaired Yang refinement audit | [compare_yang_p2.py](compare_yang_p2.py) |
| Repaired Yang 24-cell audit | [analyze_yang.py](analyze_yang.py) |
| Default baseline / refinement / twins | `analyze_p1b.py`, `compare_p2.py`, `compare_twins.py`, `audit_followup.py` |
| Gate and smoke checks | `analyze_gate.py`, `check_smoke.py`, `check_dev3.py` |
| Physical input generation | [prepare.py](prepare.py) |
| New flat scratch stage for existing launchers | [stage_case.py](stage_case.py) |

Run these from the study root using `python scripts/<name>.py`. Analysis scripts keep their
shared imports in this directory. Earlier movie generators remain available; archived video
packages also retain the generators used to produce them.
