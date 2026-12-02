# HaploGraph: figure code and results

Code and results behind the figures of the HaploGraph manuscript (1000 Genomes, N = 2,548; 343,016 nodes; 2,797,635,191 edges at lift >= 2 and weight >= 5).

- Web resource: https://haplograph.haploblocks.org/ (source: https://github.com/MauricioMoldes/haplograph-chord)
- `stats/` output of `MODE=stats` of `haplograph_genomewide.py` (`stats_nodes.tsv` is stored gzipped)
- `make_figure_2.py STATS_DIR out.svg` Figure 2, overview of the graph
- `make_figure_3.py TILES_DIR out.svg [chrA chrB]` Figure 3, cross-chromosome structure, from the tiles of the web resource
- `capture_fig4.py OUT_DIR [NODE]` and `make_fig4.py A.png B.png C.png out.svg` Figure 4, screenshots of the web resource
- `export_figs.sh out.svg` writes PDF and PNG with `rsvg-convert`

Python standard library only, except `capture_fig4.py` (Playwright). Statistics run on the cluster:

    qsub -l walltime=01:00:00 -v MODE=stats,LIFT_MIN=2,MIN_WEIGHT=5,TAG=l2w5_stats haplograph_genomewide.pbs
