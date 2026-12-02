#!/usr/bin/env python3
"""Figure 3 of the HaploGraph manuscript: cross-chromosome structure, drawn as SVG (1500 x 1290 units).
Python standard library only. Reads the same tiles as the website (the folder that holds index.json):

  chrpair_by_band.tsv     chrom_a chrom_b lift_band n_edges mean_weight
  matrix/chr1_chr2.tsv    bin_a bin_b lift_band n_edges mean_weight max_lift      (1 Mb squares)
  index.json              bin_bp, max_bin

Usage:
  python3 make_fig3.py TILES_DIR fig3_cross_chromosome.svg [CHR_A CHR_B]     (default chr1 chr2)
  python3 make_fig3.py --demo    fig3_demo.svg                               (synthetic, watermarked)

Panels:  A  edges per chromosome pair (22 x 22, upper triangle; diagonal = within a chromosome)
            and edges per lift band, within and between chromosomes
         B  one chromosome pair as a matrix of 1 Mb squares: raw count (left, log colour) and
            enrichment over the density expectation (right), the same maths and colours as the website
"""
import json
import math
import os
import random
import sys

W, H = 1500, 1290
FONT = 'Helvetica, Arial, "Liberation Sans", "DejaVu Sans", sans-serif'
INK, MUTE, GRID = '#1f2937', '#64748b', '#e2e8f0'
PANEL_FILL, PANEL_STROKE = '#f5f9fd', '#dbe5ef'
BETWEEN, WITHIN = '#94a3b8', '#0f4c81'
LR_MAX = 3  # enrichment colour range x1/8 ... x8, as on the website
BLUES = ['#f7fbff', '#deebf7', '#c6dbef', '#9ecae1', '#6baed6', '#4292c6', '#2171b5', '#08519c', '#08306b']
RDBU = ['#67001f', '#b2182b', '#d6604d', '#f4a582', '#fddbc7', '#f7f7f7', '#d1e5f0', '#92c5de', '#4393c3', '#2166ac', '#053061']
BAND_ORDER = ['2-3', '3-5', '5-10', '10-20', '>=20']

out = []


def add(s):
    out.append(s)


def esc(s):
    return str(s).replace('&', '&amp;').replace('<', '&lt;')


def text(x, y, s, size=20, weight='normal', anchor='start', fill=INK, rot=None):
    t = f' transform="rotate({rot} {x} {y})"' if rot else ''
    add(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" '
        f'fill="{fill}"{t}>{esc(s)}</text>')


def rect(x, y, w, h, fill='none', stroke='none', sw=1, rx=0):
    add(f'<rect x="{x:.1f}" y="{y:.1f}" width="{max(w, 0):.1f}" height="{max(h, 0):.1f}" rx="{rx}" '
        f'fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')


def line(x1, y1, x2, y2, stroke=GRID, sw=1.2):
    add(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{stroke}" stroke-width="{sw}"/>')


def panel(x, y, w, h, letter, title, sub=''):
    rect(x, y, w, h, PANEL_FILL, PANEL_STROKE, 1.5, 14)
    text(x + 20, y + 40, letter, 30, 'bold')
    text(x + 58, y + 40, title, 24, 'bold')
    if sub:
        text(x + w - 20, y + 40, sub, 19, anchor='end', fill=MUTE)


def si(v):
    a = abs(v)
    for lim, suf in ((1e9, 'B'), (1e6, 'M'), (1e3, 'k')):
        if a >= lim:
            return f'{v / lim:.3g}{suf}'
    return f'{v:.4g}'


def thousands(v):
    return f'{int(round(v)):,}'


def chr_key(name):
    s = name[3:] if name.startswith('chr') else name
    return (0, int(s)) if s.isdigit() else (1, {'X': 23, 'Y': 24, 'M': 25}.get(s, 99))


def band_label(b):
    return '≥ 20' if b == '>=20' else b.replace('-', '–')


def ramp(stops, t):
    """Piecewise-linear colour ramp, t in [0, 1]."""
    t = max(0.0, min(1.0, t))
    p = t * (len(stops) - 1)
    i = min(int(p), len(stops) - 2)
    f = p - i
    a, b = stops[i], stops[i + 1]
    c = [round(int(a[k:k + 2], 16) * (1 - f) + int(b[k:k + 2], 16) * f) for k in (1, 3, 5)]
    return '#%02x%02x%02x' % tuple(c)


def col_blues(t):
    return ramp(BLUES, t)


def col_enr(lr):
    """Red = more edges than expected, blue = fewer; same mapping as the website (d3 RdBu)."""
    return ramp(RDBU, 0.5 - max(-LR_MAX, min(LR_MAX, lr)) / (2 * LR_MAX))


def read_tsv(path):
    with open(path, encoding='utf-8') as fh:
        head = fh.readline().rstrip('\n').split('\t')
        for ln in fh:
            if ln.strip():
                yield dict(zip(head, ln.rstrip('\n').split('\t')))


# ------------------------------------------------------------------ data
def load(tiles, a, b):
    with open(os.path.join(tiles, 'index.json'), encoding='utf-8') as fh:
        idx = json.load(fh)
    pairs = {}  # (a, b) -> {band: n}
    for r in read_tsv(os.path.join(tiles, 'chrpair_by_band.tsv')):
        pairs.setdefault((r['chrom_a'], r['chrom_b']), {})[r['lift_band']] = int(r['n_edges'])
    path = os.path.join(tiles, 'matrix', f'{a}_{b}.tsv')
    swap = False
    if not os.path.exists(path):
        path = os.path.join(tiles, 'matrix', f'{b}_{a}.tsv')
        swap = True
    cells = {}
    for r in read_tsv(path):
        x, y = int(r['bin_a']), int(r['bin_b'])
        if swap:
            x, y = y, x
        cells[(x, y)] = cells.get((x, y), 0) + int(r['n_edges'])
    nx = idx['max_bin'][a] + 1
    ny = idx['max_bin'][b] + 1
    return pairs, cells, nx, ny, idx['bin_bp']


def demo(a, b):
    random.seed(7)
    chrs = [f'chr{i}' for i in range(1, 23)]
    size = {c: 250 - 11 * i for i, c in enumerate(chrs)}
    pairs = {}
    for i, c1 in enumerate(chrs):
        for c2 in chrs[i:]:
            base = (size[c1] * size[c2]) ** 0.9 * 55 * (0.35 if c1 == c2 else 1) * random.uniform(0.8, 1.2)
            pairs[(c1, c2)] = {bd: int(base * f) for bd, f in zip(BAND_ORDER, (0.55, 0.25, 0.14, 0.05, 0.01))}
    nx, ny = 249, 242
    dens_x = [random.random() ** 2 if 120 < i < 130 or 0 <= i < 3 else 0.4 + random.random() * 0.8 for i in range(nx)]
    dens_y = [random.random() ** 2 if 90 < i < 98 else 0.4 + random.random() * 0.8 for i in range(ny)]
    cells = {}
    for x in range(nx):
        for y in range(ny):
            m = 40 * dens_x[x] * dens_y[y]
            if 60 < x < 75 and 30 < y < 42:
                m *= 4
            n = int(random.expovariate(1 / (m + 0.01)))
            if n:
                cells[(x, y)] = n
    return pairs, cells, nx, ny, 1000000


# ------------------------------------------------------------------ panel A
def legend_bar(x, y, w, h, fn, left, right, caption):
    n = 40
    for i in range(n):
        rect(x + w * i / n, y, w / n + 0.6, h, fn(i / (n - 1)))
    text(x, y + h + 18, left, 15, fill=MUTE)
    text(x + w, y + h + 18, right, 15, anchor='end', fill=MUTE)
    text(x + w / 2, y + h + 18, caption, 15, anchor='middle', fill=MUTE)


def panel_a(pairs):
    X0, Y0, PW, PH = 20, 20, 1460, 520
    chrs = sorted({c for p in pairs for c in p}, key=chr_key)
    n = len(chrs)
    tot = {}
    for (c1, c2), d in pairs.items():
        tot[(c1, c2)] = sum(d.values())
    allv = sum(tot.values())
    within = sum(v for (c1, c2), v in tot.items() if c1 == c2)
    panel(X0, Y0, PW, PH, 'A', 'Edges per chromosome pair and lift band',
          f'{thousands(allv)} edges, {len(tot)} chromosome pairs')
    # heatmap, upper triangle
    gx, gy, cs = X0 + 110, Y0 + 112, 18.4
    vmax = max(tot.values())
    vmin = max(1, min(v for v in tot.values() if v > 0))
    lmin, lmax = math.log10(vmin), math.log10(vmax)

    def colour(v):
        return col_blues(0.08 + 0.92 * (math.log10(max(v, 1)) - lmin) / max(lmax - lmin, 1e-9))

    for i, c1 in enumerate(chrs):
        for j, c2 in enumerate(chrs):
            if j < i:
                continue
            v = tot.get((c1, c2), tot.get((c2, c1), 0))
            rect(gx + j * cs, gy + i * cs, cs - 1, cs - 1, colour(v) if v else '#ffffff', 'none')
            if i == j:
                rect(gx + j * cs, gy + i * cs, cs - 1, cs - 1, 'none', WITHIN, 1.8)
    for i, c in enumerate(chrs):
        lab = c[3:]
        text(gx - 8, gy + i * cs + cs * 0.75, lab, 12.5, anchor='end', fill=MUTE)
        text(gx + i * cs + cs / 2 - 0.5, gy - 8, lab, 12.5, anchor='middle', fill=MUTE)
    text(gx + n * cs / 2, gy - 30, 'chromosome', 16, anchor='middle', fill=MUTE)
    text(gx - 56, gy + n * cs / 2, 'chromosome', 16, anchor='middle', fill=MUTE, rot=-90)
    lx = gx + 4
    legend_bar(lx, gy + 16.2 * cs, 250, 14, lambda t: colour(10 ** (lmin + t * (lmax - lmin))),
               si(vmin), si(vmax), 'edges (log)')
    rect(lx, gy + 14.4 * cs, 15, 15, 'none', WITHIN, 1.8)
    text(lx + 22, gy + 14.4 * cs + 13, 'within a chromosome', 15, fill=MUTE)

    # bars: edges per lift band, within and between
    bx0, bx1 = X0 + 740, X0 + PW - 50
    by0, by1 = Y0 + 130, Y0 + PH - 100
    bands = [b for b in BAND_ORDER if any(b in d for d in pairs.values())]
    wi = {b: sum(d.get(b, 0) for (c1, c2), d in pairs.items() if c1 == c2) for b in bands}
    be = {b: sum(d.get(b, 0) for (c1, c2), d in pairs.items() if c1 != c2) for b in bands}
    top = max(max(be.values()), max(wi.values()))
    dec_hi = math.ceil(math.log10(top))
    dec_lo = max(0, math.floor(math.log10(max(1, min(v for v in list(wi.values()) + list(be.values()) if v > 0)))) - 0)

    def yv(v):
        return by1 - (math.log10(max(v, 1)) - dec_lo) / max(dec_hi - dec_lo, 1) * (by1 - by0)

    for d in range(dec_lo, dec_hi + 1):
        line(bx0, yv(10 ** d), bx1, yv(10 ** d))
        text(bx0 - 10, yv(10 ** d) + 5, si(10 ** d), 14, anchor='end', fill=MUTE)
    text(bx0 - 66, (by0 + by1) / 2, 'edges (log)', 16, anchor='middle', fill=MUTE, rot=-90)
    gw = (bx1 - bx0) / len(bands)
    for k, b in enumerate(bands):
        cx = bx0 + gw * (k + 0.5)
        bw = gw * 0.30
        for off, v, colr in ((-bw - 3, be[b], BETWEEN), (3, wi[b], WITHIN)):
            rect(cx + off, yv(v), bw, by1 - yv(v), colr)
            text(cx + off + bw / 2, yv(v) - 7, si(v), 14, anchor='middle', fill=INK)
        text(cx, by1 + 26, band_label(b), 17, anchor='middle')
        share = (wi[b] + be[b]) / (sum(wi.values()) + sum(be.values()))
        text(cx, by1 + 48, f'{share * 100:.1f}% of edges', 14, anchor='middle', fill=MUTE)
    text((bx0 + bx1) / 2, by1 + 76, 'lift band', 16, anchor='middle', fill=MUTE)
    rect(bx0 + 20, by0 - 36, 16, 16, BETWEEN)
    text(bx0 + 42, by0 - 23, 'between chromosomes', 16, fill=MUTE)
    rect(bx0 + 250, by0 - 36, 16, 16, WITHIN)
    text(bx0 + 272, by0 - 23, 'within a chromosome', 16, fill=MUTE)
    return within, allv


# ------------------------------------------------------------------ panel B
def enrichment(cells, nx, ny):
    """Same as lib/matrix.js: expected = row total x column total / grand total, log2((n+1)/(e+1))."""
    mx, my, total = [0.0] * nx, [0.0] * ny, 0.0
    for (x, y), n in cells.items():
        mx[x] += n
        my[y] += n
        total += n
    lr = {}
    for (x, y), n in cells.items():
        e = mx[x] * my[y] / total if total else 0
        lr[(x, y)] = math.log2((n + 1) / (e + 1))
    return lr


def matrix(x0, y0, cs, nx, ny, cells, fn, ca, cb, bin_bp):
    rect(x0, y0, nx * cs, ny * cs, '#ffffff', '#cbd5e1', 1)
    for (x, y), v in cells.items():
        add(f'<rect x="{x0 + x * cs:.2f}" y="{y0 + y * cs:.2f}" width="{cs + 0.15:.2f}" height="{cs + 0.15:.2f}" fill="{fn(v)}"/>')
    rect(x0, y0, nx * cs, ny * cs, 'none', '#94a3b8', 1)
    step = 50
    mb = bin_bp / 1e6
    for k in range(0, nx, step):
        line(x0 + k * cs, y0 + ny * cs, x0 + k * cs, y0 + ny * cs + 6, '#94a3b8', 1.2)
        text(x0 + k * cs, y0 + ny * cs + 24, f'{k * mb:g}', 14, anchor='middle', fill=MUTE)
    for k in range(0, ny, step):
        line(x0 - 6, y0 + k * cs, x0, y0 + k * cs, '#94a3b8', 1.2)
        text(x0 - 10, y0 + k * cs + 5, f'{k * mb:g}', 14, anchor='end', fill=MUTE)
    text(x0 + nx * cs / 2, y0 + ny * cs + 50, f'{ca} position (Mb)', 16, anchor='middle', fill=MUTE)
    text(x0 - 56, y0 + ny * cs / 2, f'{cb} position (Mb)', 16, anchor='middle', fill=MUTE, rot=-90)


def panel_b(cells, nx, ny, ca, cb, bin_bp):
    X0, Y0, PW, PH = 20, 560, 1460, 710
    total = sum(cells.values())
    panel(X0, Y0, PW, PH, 'B', f'{ca} × {cb}: raw count and enrichment',
          f'{thousands(total)} edges, {thousands(len(cells))} squares of {bin_bp / 1e6:g} Mb')
    cs = 2.0
    gy = Y0 + 110
    gx1 = X0 + 120
    gx2 = X0 + 120 + nx * cs + 150
    nmax = max(cells.values())
    lr = enrichment(cells, nx, ny)
    text(gx1, gy - 36, 'raw edges per square', 18, 'bold')
    text(gx2, gy - 36, 'enrichment over the density expectation', 18, 'bold')
    matrix(gx1, gy, cs, nx, ny, cells,
           lambda n: col_blues(0.12 + 0.88 * math.log(n + 1) / math.log(nmax + 1)), ca, cb, bin_bp)
    lrcells = {k: lr[k] for k in cells}
    matrix(gx2, gy, cs, nx, ny, lrcells, col_enr, ca, cb, bin_bp)
    # legends to the right of each matrix would not fit; put them under the titles
    lgy = gy + ny * cs + 74
    legend_bar(gx1 + 20, lgy - 8, 360, 14, lambda t: col_blues(0.12 + 0.88 * t), '1', thousands(nmax), 'edges per square (log)')
    legend_bar(gx2 + 20, lgy - 8, 360, 14, lambda t: col_enr(-LR_MAX + 2 * LR_MAX * t),
               f'×{2 ** -LR_MAX:.3g}', f'×{2 ** LR_MAX:g}', 'observed / expected')
    # side notes
    sx = gx2 + nx * cs + 40
    for k, (s, bold) in enumerate((
            ('Expected count', True),
            ('row total × column total', False),
            ('÷ all edges of the pair', False),
            ('Enrichment', True),
            ('log2 of (observed + 1)', False),
            ('÷ (expected + 1)', False))):
        text(sx, gy + 30 + k * 26 + (12 if k > 2 else 0), s, 15, 'bold' if bold else 'normal', fill=INK if bold else MUTE)


def main(argv):
    if len(argv) < 3:
        sys.exit(__doc__)
    is_demo = argv[1] == '--demo'
    ca, cb = (argv[3], argv[4]) if len(argv) >= 5 else ('chr1', 'chr2')
    pairs, cells, nx, ny, bin_bp = demo(ca, cb) if is_demo else load(argv[1], ca, cb)
    if not pairs or not cells:
        sys.exit('empty tables')
    add(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family=\'{FONT}\'>')
    add(f'<rect width="{W}" height="{H}" fill="#ffffff"/>')
    within, allv = panel_a(pairs)
    panel_b(cells, nx, ny, ca, cb, bin_bp)
    if is_demo:
        add('<text x="750" y="650" font-size="120" font-weight="bold" text-anchor="middle" fill="#dc2626" fill-opacity="0.16" '
            'transform="rotate(-18 750 650)">DEMO DATA</text>')
        text(750, 13, 'synthetic data to check the layout, not results', 18, anchor='middle', fill='#dc2626')
    add('</svg>')
    with open(argv[2], 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(out))
    print('written', argv[2], '| pairs', len(pairs), '| edges', allv, '| within share %.1f%%' % (100 * within / allv),
          '| squares', len(cells))


if __name__ == '__main__':
    main(sys.argv)
