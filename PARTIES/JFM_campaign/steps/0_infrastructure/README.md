# Step 0: infrastructure

**Plan:** `PLAN.md` §6, §7 step 0. **State:** **done** — 0a–0e accepted by the user (2026-12-07/08).
About 170 SU in all (the 0a smoke run); everything else ran on the login node.

## Conclusions

| Sub-step | Outcome |
|---|---|
| [0a case builder](0a_case_builder/REPORT.md) | `jfm_case.py`, `jfm_submit.py`, `jfm_health.py`, `registry.py`; default decks reproduce cut24 exactly; smoke run at 640 ranks bit-identical to cut24 |
| [0b reduction](0b_reduction/REPORT.md) | `jfm_reduce.py`: time series, ice maps, midplanes, near-ice plane, grain crops (~2–5 GB per run instead of ~0.6–1.4 TB); P1b publication numbers reproduced byte-identically from the reduced products |
| [0c analysis library](0c_analysis_lib/REPORT.md) | `jfm_lib` (D1–D9), JFM figure style, ledger; 61/61 publication numbers bit-identical; new D3 core–ring footprint and D8 exchange Sherwood number (Sh_ex ≈ 18) |
| [0d Granite archive](0d_granite_archive/REPORT.md) | `jfm_archive.py` (hybrid layout, three-layer sha256 verification); cut pair + build + P1b archive on Granite (1.87 TB); 10/10 recalled objects bit-identical. Never pass a Globus `--sync-level` (Granite then records SHA1) |
| [0e article](0e_article_methods/REPORT.md) | `article/` compiles with the JFM class; §2, §3, Table 1, App. A drafted; numbers only through ledger keys |

## Caveats carried forward

- **Resume is not bit-identical** with `build_jfm_v6` (Resume.h5 stores only the phase-field state;
  1a gate). Long continuations start from t = 0 unless the resume is fixed (new build + regression).
- **Storage:** project space is frozen for JFM (only the build and the 0b cut pair live there);
  reduced products stay on scratch and go to Granite with the raw data.
- **REDUCED_OK needs the archive first** (archived sha256); since 2026-12-09 `jfm_archive.py plan
  --before-reduced-ok` breaks the circular wait (see Step 1 README).
- Article: affiliation and corresponding e-mail still TODO in `article/main.tex`.
