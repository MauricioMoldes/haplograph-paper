#!/usr/bin/env python3
"""Figure 4 of the HaploGraph manuscript: screenshots of the web resource, composed as SVG with panel letters.
Python standard library only.

Usage:
  python3 make_fig4.py A_genome.png B_pair.png C_network.png fig4_resource.svg

Layout (1500 x auto): A and B stacked on the left (500 wide), C large on the right (960 wide).
Each screenshot is embedded in the SVG, so export_figs.sh turns it into PDF and PNG as for the other figures.
"""
import base64
import struct
import sys

FONT = 'Helvetica, Arial, "Liberation Sans", "DejaVu Sans", sans-serif'
INK, STROKE = '#1f2937', '#cbd5e1'
W, M, GAP = 1500, 20, 20
LEFT_W = 500
RIGHT_W = W - 2 * M - GAP - LEFT_W


def png_size(path):
    with open(path, 'rb') as fh:
        head = fh.read(24)
    if head[:8] != b'\x89PNG\r\n\x1a\n':
        sys.exit(f'{path} is not a PNG')
    return struct.unpack('>II', head[16:24])


def embed(path):
    with open(path, 'rb') as fh:
        return base64.b64encode(fh.read()).decode('ascii')


def main(argv):
    if len(argv) != 5:
        sys.exit(__doc__)
    a, b, c, out_path = argv[1:]
    sz = {k: png_size(p) for k, p in (('A', a), ('B', b), ('C', c))}
    ha = LEFT_W * sz['A'][1] / sz['A'][0]
    hb = LEFT_W * sz['B'][1] / sz['B'][0]
    hc = RIGHT_W * sz['C'][1] / sz['C'][0]
    left_h = ha + GAP + hb
    body = max(left_h, hc)
    H = int(M + body + M)
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" viewBox="0 0 {W} {H}" '
           f'width="{W}" height="{H}" font-family=\'{FONT}\'>', f'<rect width="{W}" height="{H}" fill="#ffffff"/>']

    def shot(letter, path, x, y, w, h):
        out.append(f'<image x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" preserveAspectRatio="xMidYMid meet" '
                   f'xlink:href="data:image/png;base64,{embed(path)}"/>')
        out.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" fill="none" stroke="{STROKE}" stroke-width="1.5"/>')
        out.append(f'<rect x="{x + 8:.1f}" y="{y + 8:.1f}" width="34" height="34" rx="8" fill="#ffffff" fill-opacity="0.92" stroke="{STROKE}"/>')
        out.append(f'<text x="{x + 25:.1f}" y="{y + 34:.1f}" font-size="26" font-weight="bold" text-anchor="middle" fill="{INK}">{letter}</text>')

    shot('A', a, M, M, LEFT_W, ha)
    shot('B', b, M, M + ha + GAP, LEFT_W, hb)
    shot('C', c, M + LEFT_W + GAP, M, RIGHT_W, hc)
    out.append('</svg>')
    with open(out_path, 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(out))
    print('written', out_path, f'| {W} x {H} |', {k: f'{v[0]}x{v[1]}' for k, v in sz.items()})


if __name__ == '__main__':
    main(sys.argv)
