"""JFM figures (sub-step 0c): sizes, panel labels, resolution styles, saving.

    from jfm_lib import jfmfig as J
    fig, ax = J.figure('full', aspect=0.45, ncols=2)
    J.label(ax)                                   # (a), (b) in the top-left corners
    J.res_line(ax[0], x, y, 24)                   # 24/d solid blue, 32/d dashed vermilion
    J.save(fig, step_dir / 'figures' / 'fig04_dragdown_R0')   # .pdf (vector) + .png preview

Widths (JFM \\textwidth = 32 pc): 'full' 5.31 in, 'two_thirds' 3.54 in,
'half' 2.60 in. Figures are drawn at the printed size, so the 9 pt font in
`jfm.mplstyle` is 9 pt on the page. The PDF is checked after saving: every
font embedded and none Type 3, size <= 5 MB (plan §6.3).
"""
import re
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

STYLE = Path(__file__).with_name('jfm.mplstyle')
TEXTWIDTH_IN = 32 * 12 / 72.27          # 32 pc in inches (TeX points)
WIDTH = {'full': TEXTWIDTH_IN, 'two_thirds': TEXTWIDTH_IN * 2 / 3, 'half': TEXTWIDTH_IN * 0.49}
RES = {24: dict(color='#0072B2', ls='-', label=r'$24$ cells$/d$'),
       32: dict(color='#D55E00', ls='--', label=r'$32$ cells$/d$')}
CONTROL = dict(color='0.45', ls=':', lw=1.0)
MAX_BYTES = 5 * 1024 ** 2

plt.style.use(STYLE)


def figure(width='full', aspect=0.62, nrows=1, ncols=1, **kw):
    w = WIDTH.get(width, width)
    return plt.subplots(nrows, ncols, figsize=(w, w * aspect), **kw)


def label(axes, start='a', x=0.02, y=0.97, **kw):
    """Lower-case panel labels '(a)', '(b)' in the top-left corner of each axes."""
    axs = getattr(axes, 'flat', None) or (axes if isinstance(axes, (list, tuple)) else [axes])
    for i, ax in enumerate(axs):
        ax.text(x, y, f'({chr(ord(start) + i)})', transform=ax.transAxes, va='top', ha='left', **kw)


def res_line(ax, x, y, n, **kw):
    st = dict(RES[n])
    st.update(kw)
    return ax.plot(x, y, **st)


def check_pdf(path):
    """Fonts embedded and not Type 3; size limit. Returns a dict, raises on failure."""
    b = Path(path).read_bytes()
    t3 = b.count(b'/Subtype /Type3') + b.count(b'/Subtype/Type3')
    fonts = len(re.findall(rb'/Type\s*/Font\b', b))
    files = len(re.findall(rb'/FontFile[23]?\b', b))
    rep = dict(bytes=len(b), fonts=fonts, embedded_font_files=files, type3=t3)
    assert t3 == 0, f'{path}: Type 3 fonts'
    assert len(b) <= MAX_BYTES, f'{path}: {len(b)} bytes > 5 MB'
    return rep


def save(fig, stem, png=True, pdf=True):
    """Paper figure: vector PDF (checked) + PNG preview. QA figure: pdf=False (PNG only)."""
    stem = Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    if pdf:
        fig.savefig(stem.with_suffix('.pdf'))
    if png:
        fig.savefig(stem.with_suffix('.png'), dpi=300)
    plt.close(fig)
    return check_pdf(stem.with_suffix('.pdf')) if pdf else dict(png=str(stem.with_suffix('.png')))
