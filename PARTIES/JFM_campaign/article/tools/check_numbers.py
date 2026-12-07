#!/usr/bin/env python3
"""Every number in the article comes from the ledger (plan 0e, criterion C2; reused in 10d).

Scans main.tex, sections/*.tex and tables/*.tex. After removing
- comments, \\LG{...} calls, and the arguments of referencing and layout commands
  (\\ref, \\eqref, \\cite*, \\label, \\input, \\includegraphics, \\begin/\\end, lengths,
  \\documentclass, \\usepackage, \\bibliography*, \\cline, tabular column specs),
- the patterns listed in tools/number_allowlist.tsv (each with its reason),
- inside mathematics only ($...$, \\[...\\], equation/gather/align environments): the structural
  integers 0, 1 and 2 (as in 1 - f, m = 0, \\sqrt{2}) and numeric subscripts (\\rho_0),
any remaining digit is an error. Numerals in prose are never allowed. Output: one line per offending numeral with file and line,
and a JSON report (--report) that the sub-step REPORT quotes.

    python tools/check_numbers.py [--report path]
"""
import argparse
import json
import re
import sys
from pathlib import Path

ART = Path(__file__).resolve().parents[1]

STRIP_ARG = r'(?:LG|ref|eqref|cref|Cref|autoref|pageref|cite[a-z]*|label|' \
            r'input|include|includegraphics|begin|end|documentclass|usepackage|RequirePackage|bibliography|' \
            r'bibliographystyle|cline|cmidrule|hspace|vspace|setlength|addtolength|linenumbers|lefttitle|' \
            r'righttitle|email|newcommand|renewcommand|def|graphicspath|multicolumn|multirow|resizebox|' \
            r'rule|raisebox|arraystretch|tabcolsep|textwidth|columnwidth|hphantom|phantom|aff|parbox|fbox)(?![a-zA-Z])\*?'


def strip(text):
    text = re.sub(r'(?<!\\)%.*', '', text)                                   # comments
    text = re.sub(r'\\(?:begin|end)\{(?:tabular|array)\}(\{[^{}]*(?:\{[^{}]*\}[^{}]*)*\})', '', text)  # col specs
    text = re.sub(r'\\begin\{(?:tabular|array)\}\{[^}]*\}', '', text)
    # \cmd[opt]{arg}{arg}: drop options and the first argument(s) of the listed commands
    pat = re.compile(r'\\' + STRIP_ARG + r'(\[[^\]]*\])*(\{(?:[^{}]|\{[^{}]*\})*\})*')
    text = pat.sub(' ', text)
    text = re.sub(r'\[[0-9.]+(?:pt|em|ex|cm|mm|in|pc)\]', ' ', text)        # \\[2pt]
    text = re.sub(r'-?[0-9.]+\s*\\?(?:pt|em|ex|cm|mm|in|pc|textwidth|linewidth)\b', ' ', text)
    return text


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--report', type=Path)
    a = p.parse_args()
    allow = []
    for line in (ART / 'tools' / 'number_allowlist.tsv').read_text().splitlines():
        if line.strip() and not line.startswith('#'):
            pat, why = line.split('\t', 1)
            allow.append((re.compile(pat), pat, why))
    files = [ART / 'main.tex'] + sorted((ART / 'sections').glob('*.tex')) + sorted((ART / 'tables').glob('*.tex'))
    bad, used = [], {pat: 0 for _, pat, _ in allow}
    n_lg = 0
    MATH = re.compile(r'(?<!\\)\$\$?.*?(?<!\\)\$\$?|\\\[.*?\\\]|\\begin\{(equation|gather|align|multline)\*?\}.*?'
                      r'\\end\{\1\*?\}', re.S)
    for f in files:
        raw = f.read_text()
        nocom = '\n'.join(re.sub(r'(?<!\\)%.*', '', l) for l in raw.splitlines())
        n_lg += len(re.findall(r'\\LG\{', nocom))
        math_spans = [m.span() for m in MATH.finditer(nocom)]
        lines = nocom.split('\n')
        off = 0
        for i, line in enumerate(lines, 1):
            s = strip(line)
            for rx, pat, _ in allow:
                s, n = rx.subn(lambda m: ' ' * len(m.group()), s)
                used[pat] += n
            s = re.sub(r'_\{?[0-9]\}?', lambda m: ' ' * len(m.group()), s)  # index subscripts
            # positions in `s` differ from `line` after stripping; decide math by searching the token
            for m in re.finditer(r'(?<![\w.])\d+(?:\.\d+)?', s):
                tok = m.group()
                in_math = any(a <= off + line.find(tok) < b for a, b in math_spans) if tok in line else False
                if in_math and tok in ('0', '1', '2'):
                    used.setdefault('<math integers 0-2>', 0)
                    used['<math integers 0-2>'] += 1
                    continue
                bad.append(dict(file=str(f.relative_to(ART)), line=i, numeral=tok, math=in_math,
                                text=raw.splitlines()[i - 1].strip()[:110]))
            off += len(line) + 1
    rep = dict(files=[str(f.relative_to(ART)) for f in files], ledger_calls=n_lg, offending=len(bad), items=bad,
               allowlist=[dict(pattern=pat, why=why, matches=used[pat]) for _, pat, why in allow]
               + [dict(pattern='<math integers 0-2>', why='structural integers inside mathematics', matches=used.get('<math integers 0-2>', 0))])
    if a.report:
        a.report.write_text(json.dumps(rep, indent=1) + '\n')
    for b in bad:
        print(f"{b['file']}:{b['line']}: '{b['numeral']}'  {b['text']}")
    print(f'check_numbers: {len(files)} files, {n_lg} \\LG calls, {len(bad)} numerals outside the ledger')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
