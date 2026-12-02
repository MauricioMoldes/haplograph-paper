#!/usr/bin/env python3
"""Take the three screenshots for Figure 4 from the live site (needs: pip install playwright; playwright install chromium).

Usage:
  python3 capture_fig4.py OUT_DIR [NODE_ID]

NODE_ID is the cluster to select in panel C, e.g. chr21_39655927-39674795_cluster90. Without it the network is shown unselected.
"""
import os
import sys
from urllib.parse import quote

from playwright.sync_api import sync_playwright

BASE = 'https://haplograph.haploblocks.org/'
CHR_NET = 21
SHOTS = [
    ('A_genome.png', '#/'),
    ('B_pair.png', '#/pair/1-2'),
]


def main(argv):
    if len(argv) < 2:
        sys.exit(__doc__)
    out = argv[1]
    node = argv[2] if len(argv) > 2 else None
    os.makedirs(out, exist_ok=True)
    shots = list(SHOTS) + [('C_network.png', f'#/chr/{CHR_NET}' + (f'?sel={quote(node)}' if node else ''))]
    with sync_playwright() as p:
        br = p.chromium.launch()
        ctx = br.new_context(viewport={'width': 1440, 'height': 900}, device_scale_factor=2)
        page = ctx.new_page()
        for name, frag in shots:
            page.goto(BASE + frag)
            page.reload()                       # hash-only changes do not reload the app
            page.wait_for_load_state('networkidle')
            page.wait_for_timeout(4000)         # tiles and force layout settle
            path = os.path.join(out, name)
            page.screenshot(path=path)
            print('written', path, BASE + frag)
        br.close()


if __name__ == '__main__':
    main(sys.argv)
