# JFM figure requirements and the campaign style (read 2026-12-07)

Sources (read on 2026-12-07):
- [P] JFM "Preparing your materials":
  https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/information/author-instructions/preparing-your-materials
- [A] Cambridge "Journals artwork guide":
  https://www.cambridge.org/core/services/authors/journals/journals-artwork-guide
- [T] The JFM LaTeX template `JFM-FLM_AUTemplate` (class `JFM-FLM_Au.cls`),
  linked from [P]: https://www.cambridge.org/core/services/aop-file-manager/file/6336d49bb048e80011023dc6

| Item | Requirement (source) | Campaign choice (`tools/jfm_lib/jfm.mplstyle`, `jfmfig.py`) |
|---|---|---|
| Format | "The preferred figure format for submission is vector PDF or EPS (with editable labels and colour in RGB format)". Raster ≥ 300 dpi also accepted [P]. PDF "recommended for line and combination artwork", fonts embedded [A] | Vector PDF, RGB; PNG preview at 300 dpi for the reports only |
| Width | Not stated in [P] or [A]. "Provide figures at the same size or larger than they will be reproduced" [A]. Class: `\textwidth = 32pc` (5.31 in, 13.5 cm) [T] | Drawn at print size: full 5.31 in, two-thirds 3.54 in, half 2.60 in |
| Font | "Fonts … should be embedded … approved fonts, in 9 pt: Arial, Courier, Symbol, Times, Times New Roman"; one font throughout [A]. The class sets text with `newtxtext`/`newtxmath` (Times) [T] | STIX (Times-compatible text and math), 9 pt everywhere; legends 8 pt (the smallest text, still above the 8.7 bp caption size of the class) |
| Font embedding | Embedded [A] | `pdf.fonttype 42` (TrueType, embedded); `jfmfig.check_pdf` refuses Type 3 |
| Line width | "The minimum acceptable width of any line is 0.5pt" [P]. Lines < 0.3 pt may vanish; plot lines ≈ 1 pt [A] | Nothing below 0.5 pt (minor ticks, hatches); axes 0.6 pt; data lines 1.0 pt |
| Raster resolution | Line art 1000 dpi, halftone 300 dpi, combination 600 dpi [A]. JFM publishes raster at 150 and 300 dpi [P] | Field maps are rasterised inside the vector PDF at 600 dpi (combination) |
| Colour | Colour free online; print colour only if agreed or paid [A] | Colour, but readable in greyscale: resolutions and runs differ by line style too |
| Accessibility | Colour-blind-safe palettes, avoid red/green, use line styles or markers as well as colour, describe them in captions [A] | Okabe–Ito cycle; `cividis` (sequential) and a blue–white–vermilion diverging map; 24/d solid blue, 32/d dashed vermilion, controls dotted grey; captions name the line styles |
| Panel labels | Not stated. The typesetter relabels figures [P] | Lower case "(a)", "(b)" in the top-left corner (plan §6.3) |
| File names | "Fig1.eps", "Fig2a.tiff" [P] | Working names `figNN_<topic>_<group>`; renamed at submission (step 10d) |
| Captions | One caption per figure, beneath it, cited in the text; captions in the manuscript, not in the image [P], [A] | Draft captions in each REPORT.md |
| Review PDF | ≤ 6 MB [P] | Each figure ≤ 5 MB (plan), checked by `jfmfig.check_pdf` |
| Movies | MP4 (H.264), ≤ 50 MB each [P] | For the supplementary movies (step 9) |
| Graphical abstract | Aspect ratio 1.2:1 (e.g. 6 cm × 5 cm), single panel, legible as a 2.4 cm × 2 cm thumbnail [P] | Step 10 |

Conflicting statements: [P] gives 0.5 pt as the minimum line width and [A] gives
0.3 pt, so the campaign uses 0.5 pt. [P] asks for RGB and [A] for CMYK, so the
campaign uses RGB, because JFM's own page asks for it. Not stated anywhere: figure height limits, figure
counts, a panel-label convention.
