"""Convert docs/report.md into a standalone LaTeX document (pdflatex-safe).

Usage (from the repository root):
    python tools/md2tex.py docs/report.md docs/latex

Figures are referenced as ![caption](latex/figures/<name>.png) in the markdown and
must already exist in <out_dir>/figures.
"""
import re, sys, os

SRC, OUT_DIR = sys.argv[1], sys.argv[2]
md = open(SRC, encoding='utf-8').read()

FIGS = {  # caption prefix -> figure name in <out_dir>/figures
    'Layout of a pressurized': 'plant-layout',
    'Steam path through': 'turbine-steam-path',
    'Defence in depth': 'safety-barriers',
    'IPCC AR5': 'lifecycle-emissions',
    'The play loop': 'play-loop',
    'Measured in the PWR': 'heaters-vs-efficiency',
}
LINKS = {  # in-doc link id -> label of the heading it points at
    '47446': 'exp1', '48156': 'exp2', '49072': 'exp3', '49731': 'exp4',
    '50349': 'exp5', '52584': 'exp8', '53255': 'missions',
}
HEAD_LABELS = {  # heading text prefix -> label
    '1. Read the cycle': 'exp1', '2. Cooling water': 'exp2', '3. Feedwater heaters': 'exp3',
    '4. Turbine isentropic': 'exp4', '5. Reheat and': 'exp5', '8. The challenge': 'exp8',
    'What each mission teaches': 'missions',
}

GREEK = {'Δ': r'\Delta', 'ρ': r'\rho', 'β': r'\beta', 'θ': r'\theta', 'η': r'\eta', 'α': r'\alpha',
         'λ': r'\lambda', 'ε': r'\varepsilon', 'φ': r'\varphi'}
SUP = dict(zip('⁰¹²³⁴⁵⁶⁷⁸⁹⁻', '0123456789-'))
SUB = dict(zip('₀₁₂₃₄₅₆₇₈₉ₚ', '0123456789p'))
TEXTMAP = {
    '°': r'\textdegree{}', '–': '--', '—': '---', '≈': r'$\approx$', '×': r'$\times$', '−': r'$-$',
    '÷': r'$\div$', '·': r'$\cdot$', '″': "$''$", 'ṁ': r'$\dot m$', '≥': r'$\geq$', '≤': r'$\leq$',
    '→': r'$\rightarrow$', ' ': '~', '’': "'", '‘': '`', '“': '``', '”': "''", '…': r'\ldots{}',
    'µ': r'$\mu$', '±': r'$\pm$', '∝': r'$\propto$',
}
TEXTMAP.update({k: f'${v}$' for k, v in GREEK.items()})
unknown = set()
IN_SOURCES = [False]
SEEN_URLS = set()
holds = []


def hold(tex):
    holds.append(tex)
    return f'\x00{len(holds) - 1}\x00'


def math_ident(base, sub):
    b = ''.join(GREEK.get(c, c) + (' ' if c in GREEK else '') for c in base).replace('ṁ', r'\dot m').replace('″', "''")
    s = sub if len(sub) == 1 else r'\mathrm{' + sub.replace(',', '{,}') + '}'
    return f'${b.strip()}_{{{s}}}$'


def esc(t):
    return (t.replace('\\', r'\textbackslash{}').replace('&', r'\&').replace('%', r'\%').replace('#', r'\#')
             .replace('$', r'\$').replace('{', r'\{').replace('}', r'\}').replace('~', r'\textasciitilde{}')
             .replace('^', r'\^{}').replace('_', r'\_'))


def inline(t):
    t = t.replace(r'\[', '[').replace(r'\]', ']').replace(r'\*', '*').replace(r'\_', '_').replace('&#91;', '[')
    # links first (their text is converted recursively)
    def link(m):
        txt, url = m.group(1), m.group(2)
        if url.startswith('#'):
            lab = LINKS.get(url.rsplit('.', 1)[-1])
            return hold(rf'\hyperref[{lab}]{{{inline(txt)}}}') if lab else inline(txt)
        u = url.replace('%', r'\%').replace('#', r'\#')
        if IN_SOURCES[0]:
            tail = r' \\ {\footnotesize\url{' + u + '}}'
        elif u in SEEN_URLS:
            tail = ''
        else:
            SEEN_URLS.add(u); tail = r'\footnote{\url{' + u + '}}'
        return hold(r'\href{' + u + '}{' + inline(txt) + '}' + tail)
    t = re.sub(r'\[([^\]]+)\]\(([^)\s]+)\)', link, t)
    t = re.sub(r'\*\*(.+?)\*\*', lambda m: hold(r'\textbf{' + inline(m.group(1)) + '}'), t)
    # symbol identifiers with underscores: W_t, Q_in, ΔT_lm, q″_critical, η_T, V_θ
    t = re.sub(r'([A-Za-zΔηρθαεṁ][A-Za-z″]*)_([A-Za-z0-9θ]+(?:,[A-Za-z]+)?)',
               lambda m: hold(math_ident(m.group(1), m.group(2).replace('θ', r'\theta'))), t)
    t = re.sub('[⁰¹²³⁴⁵⁶⁷⁸⁹⁻]+', lambda m: hold('$^{' + ''.join(SUP[c] for c in m.group(0)) + '}$'), t)
    t = re.sub('[₀₁₂₃₄₅₆₇₈₉ₚ]+', lambda m: hold('$_{' + ''.join(SUB[c] for c in m.group(0)) + '}$'), t)
    t = esc(t)
    t = re.sub(r'"([^"]*)"', r"``\1''", t)
    out = []
    for ch in t:
        if ord(ch) > 127:
            if ch in TEXTMAP:
                out.append(TEXTMAP[ch])
            else:
                unknown.add(ch); out.append(ch)
        else:
            out.append(ch)
    t = ''.join(out)
    while '\x00' in t:
        t = re.sub('\x00(\\d+)\x00', lambda m: holds[int(m.group(1))], t)
    t = t.replace('$$', '')        # join adjacent inline-math pieces
    return t


def table(rows):
    cells = [[c.strip() for c in r.strip().strip('|').split('|')] for r in rows]
    head, body = cells[0], cells[2:]
    n = len(head)
    width = [max(len(r[k]) if k < len(r) else 0 for r in [head] + body) for k in range(n)]
    cols = ['l' if w <= 14 else r'>{\raggedright\arraybackslash}X' for w in width]
    if not any('X' in c for c in cols):
        cols[-1] = r'>{\raggedright\arraybackslash}X'
    spec = '@{}' + ' '.join(cols) + '@{}'
    hrow = ' & '.join(r'\textbf{' + inline(h) + '}' for h in head) + r' \\'
    rows = [' & '.join(inline(c) for c in (r + [''] * n)[:n]) + r' \\' for r in body]
    if len(body) <= 10:   # short tables: one unbreakable block
        return '\n'.join([r'\begin{center}\small', r'\begin{tabularx}{\linewidth}{' + spec + '}', r'\toprule',
                          hrow, r'\midrule'] + rows + [r'\bottomrule', r'\end{tabularx}', r'\end{center}'])
    return '\n'.join([r'{\small', r'\begin{xltabular}{\linewidth}{' + spec + '}', r'\toprule', hrow, r'\midrule',
                      r'\endhead'] + rows + [r'\bottomrule', r'\end{xltabular}}'])


def equation(code):
    code = code.strip().replace('–', '--')
    for ch in code:
        if ord(ch) > 127:
            unknown.add(ch)
    return (r'\begin{equation*}' '\n' r'\adjustbox{max width=\linewidth}{$\displaystyle ' + code + '$}\n'
            r'\end{equation*}')


def figure(caption):
    for key, name in FIGS.items():
        if caption.startswith(key):
            if not os.path.exists(os.path.join(OUT_DIR, 'figures', name + '.png')):
                raise SystemExit('missing figure: figures/' + name + '.png')
            return (r'\begin{figure}[tbp]' '\n' r'\centering' '\n'
                    rf'\includegraphics[width=0.94\linewidth]{{figures/{name}}}' '\n'
                    rf'\caption{{{inline(caption)}}}' '\n' rf'\label{{fig:{name}}}' '\n' r'\end{figure}')
    raise SystemExit('no figure for caption: ' + caption)


os.makedirs(os.path.join(OUT_DIR, 'figures'), exist_ok=True)
lines = md.split('\n')
body, i, title = [], 0, ''
while i < len(lines):
    ln = lines[i]
    if ln.startswith('```'):
        j = i + 1
        while not lines[j].startswith('```'):
            j += 1
        body.append(equation('\n'.join(lines[i + 1:j]))); i = j + 1; continue
    if ln.startswith('# '):
        title = ln[2:].strip(); i += 1; continue
    if re.match(r'^[A-Z][a-z]{2} \d+, \d{4} · ', ln):   # byline from the doc export
        i += 1; continue
    if ln.startswith('## ') or ln.startswith('### '):
        lvl, txt = (1, ln[3:]) if ln.startswith('## ') else (2, ln[4:])
        txt = txt.strip()
        if txt.startswith('Part 1: '):
            body.append(r'\part{How the plant works}'); txt = txt[len('Part 1: '):].capitalize()
        elif txt.startswith('Part 2: '):
            body.append(r'\clearpage' '\n' r'\part{Learning it hands-on}'); txt = txt[len('Part 2: '):]
        if txt == 'Sources':
            IN_SOURCES[0] = True
            body.append(r'\section*{Sources}' '\n' r'\addcontentsline{toc}{section}{Sources}')
        else:
            body.append(r'\needspace{10\baselineskip}' '\n' + (r'\section{' if lvl == 1 else r'\subsection*{') + inline(txt) + '}')
        for pre, lab in HEAD_LABELS.items():
            if txt.startswith(pre):
                body.append(rf'\label{{{lab}}}')
        i += 1; continue
    if ln.startswith('|'):
        j = i
        while j < len(lines) and lines[j].startswith('|'):
            j += 1
        body.append(table(lines[i:j])); i = j; continue
    m = re.match(r'^(\s*)([-*]|\d+\.) ', ln)
    if m:
        ordered = m.group(2)[0].isdigit()
        items, j = [], i
        while j < len(lines):
            mm = re.match(r'^(\s*)([-*]|\d+\.) (.*)$', lines[j])
            if mm and (mm.group(2)[0].isdigit()) == ordered and not mm.group(1):
                items.append(mm.group(3)); j += 1
            elif lines[j].startswith('    ') and items:
                items[-1] += ' ' + lines[j].strip(); j += 1
            else:
                break
        env = 'enumerate' if ordered else 'itemize'
        start = int(m.group(2)[:-1]) if ordered else 1
        o = [rf'\begin{{{env}}}' + (rf'\setcounter{{enumi}}{{{start - 1}}}' if ordered and start > 1 else '')]
        o += [r'\item ' + inline(it) for it in items] + [rf'\end{{{env}}}']
        body.append('\n'.join(o)); i = j; continue
    if ln.startswith('!['):
        cap = re.match(r'!\[(.*)\]\([^)]*\)\s*$', ln).group(1)
        body.append(figure(cap)); i += 1; continue
    if not ln.strip():
        i += 1; continue
    para = [ln]
    i += 1
    while i < len(lines) and lines[i].strip() and not re.match(r'^(#|\||```|\s*([-*]|\d+\.) |&#91;)', lines[i]):
        para.append(lines[i]); i += 1
    body.append(inline(' '.join(para)))

preamble = r'''\documentclass[11pt,a4paper]{article}
% Compile with pdfLaTeX (Overleaf default) or any TeX Live / MiKTeX installation.
\usepackage[T1]{fontenc}
\usepackage{lmodern}
\usepackage{textcomp}
\usepackage{microtype}
\usepackage[margin=2.3cm]{geometry}
\usepackage{amsmath,amssymb}
\usepackage{graphicx}
\usepackage{adjustbox}
\usepackage{float}
\usepackage{needspace}
\usepackage{flafter}
\usepackage{booktabs}
\usepackage{array}
\usepackage{xltabular}
\usepackage{enumitem}
\usepackage{xcolor}
\usepackage[font=small,labelfont=bf]{caption}
\usepackage{tocloft}
\setlength{\cftbeforesecskip}{1pt}
\setlength{\cftbeforepartskip}{6pt}
\usepackage{xurl}
\usepackage[colorlinks,linkcolor=black,urlcolor=blue!60!black]{hyperref}
\setlist{itemsep=2pt,topsep=4pt}
\setlength{\parskip}{0.55em}
\setlength{\parindent}{0pt}
\renewcommand{\arraystretch}{1.25}
\setcounter{tocdepth}{1}
\title{''' + inline(title) + r'''}
\author{Simon}
\date{10 December 2026}
\begin{document}
\maketitle
\tableofcontents
\clearpage
'''
tex = preamble + '\n\n'.join(body) + '\n\n\\end{document}\n'
tex = tex.replace('Q = $\\dot m$c$_{p}\\Delta$T', '$Q = \\dot m\\, c_p\\, \\Delta T$')
open(os.path.join(OUT_DIR, 'main.tex'), 'w', encoding='utf-8', newline='\n').write(tex)
print('wrote', len(tex), 'chars;', len(body), 'blocks; unknown chars:', ''.join(sorted(unknown)) or 'none')
