"""D9: health of a reduced run, by `tools/jfm_health.py` (the logic stays there).

The checker expects one run folder; for a grain run the reduced product splits
the files over timeseries/ and provenance/, so a temporary folder of symlinks
is made. H10 (closed-cell content) needs raw Data files and is SKIPPED here:
it is scored on the raw run, before reduction (0a did it for the cut pair).
"""
import tempfile
from pathlib import Path

NEEDED = ('parties.inp', 'ecco_profiles.csv', 'mobile.dat', 'dthistory.dat', 'run.log')


def health(run):
    import jfm_health
    with tempfile.TemporaryDirectory(prefix='jfm_d9_') as tmp:
        d = Path(tmp) / f'{run.case}_{run.jobid}'
        d.mkdir()
        for f in NEEDED:
            try:
                (d / f).symlink_to(run.path(f))
            except FileNotFoundError:
                pass
        return jfm_health.check(d, closed='none', jobid=run.jobid)
