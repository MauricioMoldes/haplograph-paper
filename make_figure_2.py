#!/usr/bin/env python3
"""Figure 2 of the HaploGraph manuscript: overview of the graph, drawn as SVG (1500 x 1000 units).
Python standard library only. Every number in the figure is read from the three tables that
haplograph_genomewide.py writes with MODE=stats:

  stats_nodes.tsv    node  chr  support  degree
  stats_chrpair.tsv  chr  chr1 chr2 ...      (edges per chromosome pair; each edge counted once)
  stats_hist2d.tsv   scope weight_lo weight_hi lift_lo lift_hi edges   (scope = same | cross)

Usage:
  python3 make_fig2.py STATS_DIR fig2_overview.svg
  python3 make_fig2.py --demo   fig2_demo.svg       (synthetic data, watermarked, for layout only)

Panels:  A  clusters and edge endpoints per chromosome
         B  distributions of edge weight and lift
         C  node degree distribution, stacked by cluster support
"""
import math
import os
import random
import sys

W, H = 1500, 1000
FONT = 'Helvetica, Arial, "Liberation Sans", "DejaVu Sans", sans-serif'
INK, MUTE, GRID = '#1f2937', '#64748b', '#e2e8f0'
PANEL_FILL, PANEL_STROKE = '#f5f9fd', '#dbe5ef'
BETWEEN, WITHIN = '#94a3b8', '#0f4c81'          # same meaning as in Figure 1: grey = between chromosomes
NODE_COL = '#4f7fb0'
SHADES = ['#9ec5e8', '#4f7fb0', '#1f3b5c']       # light to dark: low, medium, high support
SUPPORT_BANDS = [(0, 100, '25–99'), (100, 500, '100–499'), (500, 10 ** 9, '≥ 500')]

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
    """Short number: 1.2M, 340k, 25."""
    a = abs(v)
    for lim, suf in ((1e9, 'B'), (1e6, 'M'), (1e3, 'k')):
        if a >= lim:
            return f'{v / lim:.3g}{suf}'
    return f'{v:.4g}'


def thousands(v):
    return f'{int(round(v)):,}'


def nice_top(vmax, n=4):
    """Linear axis: (ticks, top) with round tick steps."""
    if vmax <= 0:
        return [0, 1], 1
    raw = vmax / n
    e = 10 ** math.floor(math.log10(raw))
    f = raw / e
    step = (1 if f <= 1 else 2 if f <= 2 else 5 if f <= 5 else 10) * e
    top = math.ceil(vmax / step - 1e-9) * step
    k = int(round(top / step))
    return [i * step for i in range(k + 1)], top


# ------------------------------------------------------------------ data
def chr_key(name):
    s = name[3:] if name.startswith('chr') else name
    return (0, int(s)) if s.isdigit() else (1, {'X': 23, 'Y': 24, 'M': 25}.get(s, 99))


def read_tsv(path):
    with open(path, encoding='utf-8') as fh:
        head = fh.readline().rstrip('\n').split('\t')
        for ln in fh:
            if ln.strip():
                yield dict(zip(head, ln.rstrip('\n').split('\t')))


def load(stats_dir):
    nodes = []  # (chr, support, degree)
    for r in read_tsv(os.path.join(stats_dir, 'stats_nodes.tsv')):
        nodes.append((r['chr'], int(r['support']), int(r['degree'])))
    chrpair = {}
    with open(os.path.join(stats_dir, 'stats_chrpair.tsv'), encoding='utf-8') as fh:
        head = fh.readline().rstrip('\n').split('\t')[1:]
        for ln in fh:
            f = ln.rstrip('\n').split('\t')
            if len(f) > 1:
                for c, v in zip(head, f[1:]):
                    if int(v):
                        chrpair[(f[0], c)] = int(v)
    hist = []  # (scope, wlo, whi, llo, lhi, n)
    for r in read_tsv(os.path.join(stats_dir, 'stats_hist2d.tsv')):
        def num(s):
            return 0.0 if s == '-' else math.inf if s == 'inf' else float(s)
        hist.append((r['scope'], num(r['weight_lo']), num(r['weight_hi']), num(r['lift_lo']), num(r['lift_hi']), int(r['edges'])))
    return nodes, chrpair, hist


def demo():
    random.seed(5)
    length = [248, 242, 198, 190, 181, 171, 159, 145, 138, 134, 135, 133, 114, 107, 102, 90, 83, 80, 59, 64, 47, 51]
    chrs = [f'chr{i + 1}' for i in range(22)]
    nodes = []
    total = 343016
    share = [l * random.uniform(0.85, 1.15) for l in length]
    tot = sum(share)
    for c, s in zip(chrs, share):
        for _ in range(int(total * s / tot)):
            sup = int(math.exp(random.uniform(math.log(25), math.log(1250))))
            deg = int(max(0, random.lognormvariate(math.log(1500 + 40 * sup) , 1.2)))
            nodes.append((c, sup, deg))
    chrpair = {}
    ncount = {c: sum(1 for n in nodes if n[0] == c) for c in chrs}
    grand = 2.8e9
    wts = {}
    for i, a in enumerate(chrs):
        for b in chrs[i:]:
            wts[(a, b)] = ncount[a] * ncount[b] * random.uniform(0.7, 1.3) * (0.06 if a == b else 1)
    s_same = sum(v for (a, b), v in wts.items() if a == b)
    s_cross = sum(v for (a, b), v in wts.items() if a != b)
    for (a, b), v in wts.items():
        chrpair[(a, b)] = int(v / (s_same if a == b else s_cross) * grand * (0.053 if a == b else 0.947))
    wb = [5, 6, 7, 8, 9, 10, 12, 15, 20, 25, 30, 40, 50, 75, 100, 150, 200, 300, 500, 1000, math.inf]
    lb = [2, 2.5, 3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 100, math.inf]
    hist = []
    for scope, frac in (('cross', 0.947), ('same', 0.053)):
        for i in range(len(wb) - 1):
            for j in range(len(lb) - 1):
                n = grand * frac * math.exp(-0.28 * i) * math.exp(-0.45 * j) * 0.02
                if n >= 1:
                    hist.append((scope, wb[i], wb[i + 1], lb[j], lb[j + 1], int(n)))
    return nodes, chrpair, hist


# ------------------------------------------------------------------ panels
def panel_a(nodes, chrpair, chrs):
    cnt = {c: 0 for c in chrs}
    for c, _, _ in nodes:
        cnt[c] += 1
    within = {c: chrpair.get((c, c), 0) for c in chrs}
    between = {c: sum(v for (a, b), v in chrpair.items() if a != b and c in (a, b)) for c in chrs}
    n_edges = sum(chrpair.values())
    n_between = sum(v for (a, b), v in chrpair.items() if a != b)
    panel(15, 15, 1470, 450, 'A', 'Clusters and edges per chromosome',
          f'{thousands(len(nodes))} clusters, {thousands(n_edges)} edges, {100 * n_between / max(n_edges, 1):.1f}% between chromosomes')
    x0, x1 = 120, 1450
    slot = (x1 - x0) / len(chrs)
    bw = slot * 0.70

    def bars(y0, y1, vals_fn, stacked, title):
        tops = [sum(vals_fn(c)) for c in chrs]
        ticks, top = nice_top(max(tops))
        for t in ticks:
            yy = y1 - t / top * (y1 - y0)
            line(x0 - 6, yy, x1, yy)
            text(x0 - 12, yy + 6, si(t), 17, anchor='end', fill=MUTE)
        for i, c in enumerate(chrs):
            bx = x0 + i * slot + (slot - bw) / 2
            base = y1
            for v, col in zip(vals_fn(c), stacked):
                h = v / top * (y1 - y0)
                rect(bx, base - h, bw, h, col)
                base -= h
        text(46, (y0 + y1) / 2, title, 19, anchor='middle', fill=MUTE, rot=-90)

    bars(82, 232, lambda c: [cnt[c]], [NODE_COL], 'Clusters')
    bars(272, 422, lambda c: [within[c], between[c]], [WITHIN, BETWEEN], 'Edge endpoints')
    for i, c in enumerate(chrs):
        text(x0 + (i + 0.5) * slot, 448, c[3:], 18, anchor='middle', fill=INK)
    text(x0 - 12, 448, 'chr', 17, anchor='end', fill=MUTE)
    lx = 1010
    rect(lx, 262, 14, 14, WITHIN)
    text(lx + 22, 275, 'within a chromosome', 18)
    rect(lx + 240, 262, 14, 14, BETWEEN)
    text(lx + 262, 275, 'between chromosomes', 18)


def log_axis_y(y0, y1, x0, x1, vmax, vmin):
    lo = math.floor(math.log10(max(vmin, 1)))
    hi = math.ceil(math.log10(vmax))
    if hi == lo:
        hi += 1
    dec = list(range(lo, hi + 1))
    step = 1 if len(dec) <= 7 else 2

    def ymap(v):
        return y1 - (math.log10(max(v, 10 ** lo)) - lo) / (hi - lo) * (y1 - y0)
    for k in dec[::step]:
        yy = y1 - (k - lo) / (hi - lo) * (y1 - y0)
        line(x0 - 6, yy, x1, yy)
        text(x0 - 12, yy + 6, si(10 ** k), 17, anchor='end', fill=MUTE)
    return ymap


def panel_b(hist):
    panel(15, 480, 780, 505, 'B', 'Edge weight and lift')
    legend_y = 558
    rect(40, legend_y - 12, 14, 14, BETWEEN)
    text(62, legend_y, 'all edges', 18)
    rect(165, legend_y - 12, 14, 14, WITHIN)
    text(187, legend_y, 'within a chromosome', 18)

    def hist_panel(x0, x1, idx_lo, idx_hi, keep_labels, xtitle, ytitle):
        bins = {}
        for sc, wl, wh, ll, lh, n in hist:
            lo, hi = (wl, wh) if idx_lo == 1 else (ll, lh)
            b = bins.setdefault((lo, hi), [0, 0])
            b[0] += n
            if sc == 'same':
                b[1] += n
        keys = sorted(bins)
        tot = [bins[k][0] for k in keys]
        y0, y1 = 592, 860
        ymap = log_axis_y(y0, y1, x0, x1, max(tot), min(v for v in tot if v > 0))
        slot = (x1 - x0) / len(keys)
        base = y1
        for i, k in enumerate(keys):
            bx = x0 + i * slot + slot * 0.08
            for v, col in ((bins[k][0], BETWEEN), (bins[k][1], WITHIN)):
                if v > 0:
                    rect(bx, ymap(v), slot * 0.84, base - ymap(v), col)
            lab = k[0]
            if lab in keep_labels:
                text(x0 + i * slot + slot / 2, y1 + 24, f'{lab:g}', 17, anchor='middle', fill=MUTE)
        if keys and keys[-1][1] == math.inf:
            text(x1, y1 + 46, f'last bin: ≥ {keys[-1][0]:g}', 16, anchor='end', fill=MUTE)
        text((x0 + x1) / 2, y1 + 72, xtitle, 19, anchor='middle')
        if ytitle:
            text(36, (y0 + y1) / 2, ytitle, 19, anchor='middle', fill=MUTE, rot=-90)

    hist_panel(100, 395, 1, 2, {5, 10, 20, 50, 100, 500}, 'Weight (individuals carrying both)', 'Edges')
    hist_panel(470, 765, 3, 4, {2, 3, 5, 10, 20, 50}, 'Lift', '')


def panel_c(nodes):
    degs = sorted(d for _, _, d in nodes)
    n = len(degs)

    def pct(p):
        return degs[min(n - 1, int(p * n))]
    zero = sum(1 for d in degs if d == 0)
    panel(810, 480, 675, 505, 'C', 'Node degree')
    x0, x1, y0, y1 = 885, 1455, 640, 860
    dmax = max(degs[-1], 10)
    nb = 36
    lg = math.log10(dmax * 1.0001)
    counts = [[0] * len(SUPPORT_BANDS) for _ in range(nb)]
    for c, s, d in nodes:
        if d < 1:
            continue
        b = min(nb - 1, int(math.log10(d) / lg * nb))
        for k, (lo, hi, _) in enumerate(SUPPORT_BANDS):
            if lo <= s < hi:
                counts[b][k] += 1
                break
    ticks, top = nice_top(max(sum(c) for c in counts))
    for t in ticks:
        yy = y1 - t / top * (y1 - y0)
        line(x0 - 6, yy, x1, yy)
        text(x0 - 12, yy + 6, si(t), 17, anchor='end', fill=MUTE)
    slot = (x1 - x0) / nb
    for b in range(nb):
        base = y1
        for k in range(len(SUPPORT_BANDS)):
            h = counts[b][k] / top * (y1 - y0)
            rect(x0 + b * slot + slot * 0.06, base - h, slot * 0.88, h, SHADES[k])
            base -= h
    for e in range(0, int(lg) + 1):
        xx = x0 + e / lg * (x1 - x0)
        line(xx, y1, xx, y1 + 6, MUTE, 1.2)
        text(xx, y1 + 28, si(10 ** e), 17, anchor='middle', fill=MUTE)
    text((x0 + x1) / 2, y1 + 62, 'Degree (distinct partner clusters, log scale)', 19, anchor='middle')
    text(836, (y0 + y1) / 2, 'Clusters', 19, anchor='middle', fill=MUTE, rot=-90)
    lx, ly = 835, 558
    text(lx, ly, 'Cluster support (individuals):', 17, 'bold')
    xx = lx + 262
    for k, (_, _, lab) in enumerate(SUPPORT_BANDS):
        rect(xx, ly - 12, 14, 14, SHADES[k])
        text(xx + 22, ly, lab, 17)
        xx += 22 + 12 * len(lab) + 22
    text((x0 + x1) / 2, 950, f'median {thousands(pct(0.5))}  \u00b7  99th percentile {thousands(pct(0.99))}  \u00b7  maximum {thousands(degs[-1])}', 18, anchor='middle')
    if zero:
        text((x0 + x1) / 2, 974, f'{thousands(zero)} clusters with no edge are not shown', 16, anchor='middle', fill=MUTE)


def main(argv):
    if len(argv) < 3:
        sys.exit(__doc__)
    is_demo = argv[1] == '--demo'
    nodes, chrpair, hist = demo() if is_demo else load(argv[1])
    if not nodes or not chrpair or not hist:
        sys.exit('one of the stats tables is empty')
    chrs = sorted({c for c, _, _ in nodes}, key=chr_key)
    add(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family=\'{FONT}\'>')
    add(f'<rect width="{W}" height="{H}" fill="#ffffff"/>')
    panel_a(nodes, chrpair, chrs)
    panel_b(hist)
    panel_c(nodes)
    if is_demo:
        add(f'<text x="750" y="560" font-size="120" font-weight="bold" text-anchor="middle" fill="#dc2626" fill-opacity="0.16" '
            f'transform="rotate(-18 750 560)">DEMO DATA</text>')
        text(750, 13, 'synthetic data to check the layout, not results', 18, anchor='middle', fill='#dc2626')
    add('</svg>')
    with open(argv[2], 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(out))
    print('written', argv[2], '| clusters', len(nodes), '| chromosomes', len(chrs), '| hist rows', len(hist))


if __name__ == '__main__':
    main(sys.argv)
