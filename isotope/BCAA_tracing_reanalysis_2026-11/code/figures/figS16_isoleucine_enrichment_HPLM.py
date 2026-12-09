# Fig S16: isoleucine trajectory in HPLM, K27M vs KO -- labelled fraction only, common y scale.
#
# Layout is solved rather than hard-coded. The canvas is fixed at CANVAS_W x CANVAS_H; every
# font size is BASE[...] * TS; and the plot height falls out of whatever vertical space the
# header and footnotes do not use, so raising TS shrinks the plots instead of overlapping them.
# Text widths are measured with Liberation Sans, which is metric-compatible with Arial, so the
# wrapping and the left margin are exact rather than estimated.
#
# Text is emitted with presentation attributes and Arial/Helvetica, never CSS classes or
# webfonts, so the exported SVG/PDF opens in Illustrator with live, editable type.
import json, os, glob
from PIL import ImageFont

CANVAS_W, CANVAS_H = 1156, 596
PH_MIN = 150                      # below this the plots stop being readable
TS_ENV = os.environ.get('TS')     # set TS to force a scale; otherwise the largest that fits

N = json.load(open('figS16_nodes.json'))
R, M = N['nodes'], N['meta']

def _palette():
    here = os.path.dirname(os.path.abspath(__file__))
    for p in ('BCAT1_figure_palette.json',
              os.path.join(here, 'BCAT1_figure_palette.json'),
              os.path.join(here, '../../../../BCAT1_figure_palette.json'),
              os.path.expanduser('~/Desktop/BCAT1/BCAT1/BCAT1_figure_palette.json')):
        if os.path.exists(p): return json.load(open(p))
    raise SystemExit('BCAT1_figure_palette.json not found - do not hardcode hex codes')
PAL = _palette()['conditions']
CK, CO = PAL['K27M']['hex'], PAL['KO']['hex']
INK, MID, GREY = '#111111', '#555555', '#888888'
FF = 'Arial, Helvetica, sans-serif'

def _ttf(bold):
    name = 'LiberationSans-%s.ttf' % ('Bold' if bold else 'Regular')
    for p in ['/usr/share/fonts/truetype/liberation/' + name] + \
             glob.glob('/usr/share/fonts/**/' + name, recursive=True):
        if os.path.exists(p): return p
    return None
_F100 = {}
def tw(s, size, bold=False):
    """Rendered width of s at the given px size, measured in Liberation Sans
    (metric-compatible with Arial, so this matches what Illustrator will set)."""
    if bold not in _F100:
        p = _ttf(bold)
        _F100[bold] = ImageFont.truetype(p, 100) if p else None
    f = _F100[bold]
    if f is None: return len(s) * size * 0.55
    return f.getlength(s) * size / 100.0

def wrap(s, size, bold, maxw):
    words, lines, cur = s.split(' '), [], ''
    for w in words:
        t = (cur + ' ' + w).strip()
        if cur and tw(t, size, bold) > maxw:
            lines.append(cur); cur = w
        else:
            cur = t
    if cur: lines.append(cur)
    return lines

def pfmt(p):
    if p < 1e-4: return 'p < 0.0001'
    if p < 1e-3: return f'p = {p:.4f}'
    return f'p = {p:.3f}'

BASE = dict(title=22, sub=14, leg=14, ntitle=16, isob=16, isos=13,
            pv=14, tick=13, axis=15, val=13, xlab=14, foot=13)

# The title, the grey provenance lines and the three footnotes now live in the manuscript
# figure legend, not on the canvas, which is what buys the bars their height. The wording is
# kept here so whoever writes the legend has it, and so the * and dagger markers drawn on the
# figure still have a definition on record.
LEGEND_TEXT = dict(
    title='Isoleucine carbon entering the acyl-CoA trajectory in HPLM',
    provenance='%s K27M vs KO \u00b7 [U-\u00b9\u00b3C\u2086]isoleucine \u00b7 batch %s \u00b7 n = %d v %d \u00b7 %s. '
               'Corrected skeleton isotopologue, %% of that species. Common y scale across all '
               'four nodes; dashed line = empirical noise ceiling. Dots = replicates, error bars = SEM.'
               % (M['line'], M['batch'], M['nK'], M['nO'], M['test']),
    asterisk='* mean at or below 1.5 \u00d7 the empirical noise ceiling for that species \u2014 treat as '
             'at the detection floor, not as a quantified enrichment.',
    arrow='Dashed arrow marks the step to the cytosolic HMG-CoA node, which is not a direct '
          'enzymatic product of succinyl-CoA.',
    dagger='\u2020 The 240911 enrichment block contains no valeryl data, so every C5 value here is '
           'this pipeline\u2019s own NNLS correction of the raw isotopologue areas, with no '
           'lab-supplied value to check it against.')

TICKS = [0, 4, 8, 12, 16, 20]
TOP   = 20.0
ML, MR, MB, MT = 32, 36, 20, 28

def solve(ts):
    """Return the full geometry for a type scale, or None if any text would not fit."""
    f = {k: v * ts for k, v in BASE.items()}

    y = MT
    y_leg = y + 0.95 * f['leg']; y += 1.40 * f['leg']
    y += 16
    y_nt = y + 0.80 * f['ntitle']; y += 1.18 * f['ntitle']
    y_ni = y + 0.80 * f['isob'];   y += 1.30 * f['isob']
    y_pv = y + 0.80 * f['pv'];     y += 1.05 * f['pv']
    YT = y + 10

    below = 1.25 * f['xlab'] + 8 + MB
    PH = CANVAS_H - YT - below
    if PH < PH_MIN: return None

    tickw = max(tw(str(v), f['tick']) for v in TICKS)
    X0 = ML + 1.30 * f['axis'] + 10 + tickw + 12
    GAP = max(56.0, 46 * ts)
    PW = (CANVAS_W - X0 - MR - 3 * GAP) / 4.0
    PITCH = PW + GAP
    if PW < 120: return None

    # the two bar-top value labels must not touch each other
    if max(tw('%.2f%%*' % r['fracK'], f['val'], True) for r in R) > 0.44 * PW: return None
    # node headings must not run into the neighbouring panel's headings
    for r in R:
        head = tw(r['label'] + '\u2020', f['ntitle'], True)
        p = r['sub'].split('  ')
        iso = tw(p[0], f['isob'], True) + (tw(' ' + p[1], f['isos']) if len(p) > 1 else 0)
        if max(head, iso, tw(pfmt(r['p']), f['pv'], True)) > PITCH - 12: return None
    # the colour key must fit on its line
    key = 2 * (1.22 * f['leg'] + 8) + tw('K27M', f['leg'], True) + tw('KO', f['leg'], True) + 34
    if key > CANVAS_W - ML - MR: return None

    return dict(f=f, y_leg=y_leg, y_nt=y_nt, y_ni=y_ni, y_pv=y_pv,
                YT=YT, PH=PH, X0=X0, PW=PW, GAP=GAP, PITCH=PITCH, below=below)

if TS_ENV:
    TS = float(TS_ENV); G = solve(TS)
    if G is None: raise SystemExit('TS=%s does not fit the fixed canvas' % TS)
else:
    TS, G = None, None
    t = 2.00
    while t >= 1.0:
        g = solve(t)
        if g: TS, G = t, g; break
        t = round(t - 0.01, 2)
    if G is None: raise SystemExit('no type scale fits')

f, YT, PH, X0, PW, PITCH = G['f'], G['YT'], G['PH'], G['X0'], G['PW'], G['PITCH']
YB = YT + PH
S  = PH / TOP
BW = PW * 0.20
OFF = [PW * 0.16, PW * 0.60]

o = []
def esc(s): return str(s).replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')
def t(x, y, s, size, fill=INK, anchor='middle', weight='400', extra=''):
    o.append(f'<text x="{x:.1f}" y="{y:.1f}" font-family="{FF}" font-size="{size:.2f}" '
             f'font-weight="{weight}" fill="{fill}" text-anchor="{anchor}"{extra}>{esc(s)}</text>')
o.append(f'<svg id="figS16" xmlns="http://www.w3.org/2000/svg" width="{CANVAS_W}" '
         f'height="{CANVAS_H}" viewBox="0 0 {CANVAS_W} {CANVAS_H}" font-family="{FF}">')
o.append(f'<rect class="figbg" x="0" y="0" width="{CANVAS_W}" height="{CANVAS_H}" fill="#ffffff"/>')

sw = 1.22 * f['leg']
lx = ML
for i, (col, lab) in enumerate([(CK, 'K27M'), (CO, 'KO')]):
    bx = lx + i * (sw + 10 + tw('K27M', f['leg'], True) + 34)
    o.append(f'<rect x="{bx:.1f}" y="{G["y_leg"]-0.86*sw:.1f}" width="{sw:.1f}" height="{sw:.1f}" fill="{col}"/>')
    o.append(f'<rect x="{bx:.1f}" y="{G["y_leg"]-0.86*sw:.1f}" width="{sw:.1f}" height="{sw:.1f}" '
             f'fill="none" stroke="{INK}" stroke-width="1"/>')
    t(bx + sw + 8, G['y_leg'], lab, f['leg'], INK, 'start', '600')

t(ML + 1.0 * f['axis'], (YT + YB) / 2, 'Labelled fraction (%)', f['axis'], INK, 'middle', '400',
  extra=f' transform="rotate(-90 {ML+1.0*f["axis"]:.1f} {(YT+YB)/2:.1f})"')
for v in TICKS:
    y = YB - v * S
    o.append(f'<line x1="{X0-9}" y1="{y:.1f}" x2="{X0}" y2="{y:.1f}" stroke="{INK}" stroke-width="1"/>')
    t(X0 - 13, y + 0.35 * f['tick'], str(v), f['tick'], INK, 'end')

for ni, r in enumerate(R):
    x  = X0 + ni * PITCH
    cx = x + PW / 2
    dag = f'<tspan font-weight="400" fill="{MID}" dy="-4" font-size="{f["isos"]:.2f}">†</tspan>' \
          if r['met'] == 'Valeryl-CoA' else ''
    o.append(f'<text x="{cx:.1f}" y="{G["y_nt"]:.1f}" font-family="{FF}" font-size="{f["ntitle"]:.2f}" '
             f'font-weight="700" fill="{INK}" text-anchor="middle">{esc(r["label"])}{dag}</text>')
    parts = r['sub'].split('  ')
    iso = f'<tspan font-weight="700" font-size="{f["isob"]:.2f}" fill="{INK}">{esc(parts[0])}</tspan>'
    if len(parts) > 1:
        iso += (f'<tspan dx="0.33em" font-weight="400" font-size="{f["isos"]:.2f}" '
                f'fill="{MID}">{esc(parts[1])}</tspan>')
    o.append(f'<text x="{cx:.1f}" y="{G["y_ni"]:.1f}" font-family="{FF}" text-anchor="middle">{iso}</text>')
    t(cx, G['y_pv'], pfmt(r['p']), f['pv'], INK if r['p'] < 0.05 else GREY, 'middle',
      '700' if r['p'] < 0.05 else '400')

    o.append(f'<rect x="{x:.1f}" y="{YT:.1f}" width="{PW:.1f}" height="{PH:.1f}" fill="none" '
             f'stroke="{INK}" stroke-width="1"/>')
    for v in TICKS[1:]:
        y = YB - v * S
        o.append(f'<line x1="{x:.1f}" y1="{y:.1f}" x2="{x+6:.1f}" y2="{y:.1f}" stroke="{INK}" stroke-width="1"/>')
    yc = YB - r['ceiling'] * S
    o.append(f'<line x1="{x+2:.1f}" y1="{yc:.1f}" x2="{x+PW-2:.1f}" y2="{yc:.1f}" stroke="{GREY}" '
             f'stroke-width="1.2" stroke-dasharray="5 4"/>')

    for dx, col, mean, sem, pts, nm, fl in [
            (OFF[0], CK, r['fracK'], r['fracKsem'], r['fracKpts'], 'K27M', r['floorK']),
            (OFF[1], CO, r['fracO'], r['fracOsem'], r['fracOpts'], 'KO',   r['floorO'])]:
        bx = x + dx; h = mean * S; e = sem * S; m = bx + BW / 2
        o.append(f'<rect x="{bx:.1f}" y="{YB-h:.1f}" width="{BW:.1f}" height="{h:.1f}" fill="{col}"/>')
        o.append(f'<rect x="{bx:.1f}" y="{YB-h:.1f}" width="{BW:.1f}" height="{h:.1f}" fill="none" '
                 f'stroke="{INK}" stroke-width="1"/>')
        o.append(f'<line x1="{m:.1f}" y1="{YB-h-e:.1f}" x2="{m:.1f}" y2="{YB-h+min(e,h):.1f}" '
                 f'stroke="{INK}" stroke-width="1.3"/>')
        o.append(f'<line x1="{m-7:.1f}" y1="{YB-h-e:.1f}" x2="{m+7:.1f}" y2="{YB-h-e:.1f}" '
                 f'stroke="{INK}" stroke-width="1.3"/>')
        for j, v in enumerate(pts):
            o.append(f'<circle cx="{m+(j-2)*(BW*0.17):.1f}" cy="{YB-v*S:.1f}" r="{BW*0.075:.2f}" '
                     f'fill="#ffffff" stroke="{INK}" stroke-width="1"/>')
        ytop = min([YB - h - e] + [YB - v * S for v in pts]) - 0.52 * f['val']
        t(m, ytop, f'{mean:.2f}%' + ('*' if fl else ''), f['val'], INK, 'middle', '700')
        t(m, YB + 0.95 * f['xlab'] + 8, nm, f['xlab'], INK, 'middle', '600')

    if ni < len(R) - 1:
        ax, bx2 = x + PW + 12, x + PITCH - 12
        ay = YT + PH * 0.42
        dash = ' stroke-dasharray="7 5"' if R[ni + 1]['met'] == '3HMG-CoA' else ''
        o.append(f'<line x1="{ax:.1f}" y1="{ay:.1f}" x2="{bx2-9:.1f}" y2="{ay:.1f}" stroke="{MID}" '
                 f'stroke-width="2"{dash}/>')
        o.append(f'<path d="M {bx2-9:.1f} {ay-5:.1f} L {bx2:.1f} {ay:.1f} L {bx2-9:.1f} {ay+5:.1f} Z" fill="{MID}"/>')

o.append('</svg>')
open('figS16.svg', 'w').write('\n'.join(o))
print('TS = %.2f  canvas %dx%d  plot %.0f x %.0f  pitch %.0f'
      % (TS, CANVAS_W, CANVAS_H, PW, PH, PITCH))
