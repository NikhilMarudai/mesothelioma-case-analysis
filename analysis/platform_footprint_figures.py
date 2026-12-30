"""Figures for the platform-footprint note. Reads only the tables written by platform_footprint.py."""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
import json, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
B, OR, AQ, YE, INK, MUT, GR = '#257de0', '#f47230', '#00b894', '#f2a600', '#191919', '#666666', '#e4e4e4'
SEQ = LinearSegmentedColormap.from_list('seq', ['#ffffff', '#cce3fd', '#6aabf1', '#257de0', '#0e3d7e']); DIV = LinearSegmentedColormap.from_list('div', ['#1757ac', '#84b9f3', '#f1f1f1', '#f9b48f', '#c04a10'])
plt.rcParams.update({'font.size': 10, 'text.color': INK, 'axes.labelcolor': MUT, 'xtick.color': MUT, 'ytick.color': INK, 'axes.edgecolor': GR, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlesize': 11, 'axes.titleweight': 'bold', 'axes.titlelocation': 'left', 'legend.frameon': False, 'figure.facecolor': 'white', 'svg.hashsalt': 'pf'})
SHORT = {'Agilent V7+UTR, FFPE (BostonGene)': 'Agilent V7+UTR, FFPE', 'Agilent V7, FFPE (BostonGene)': 'Agilent V7, FFPE', 'IDT exome, FFPE (Tempus)': 'IDT exome, FFPE (Tempus)', 'Agilent V4 capture, frozen (SU2C)': 'SU2C capture, frozen*', 'Ribo-depleted FFPE (TCGA)': 'Ribo-depleted, FFPE', 'Capture alone (same frozen tissue)': 'Capture alone, frozen', 'Fixation alone (same capture kit)': 'Fixation alone', 'Ribo-depleted, fresh cells (Treehouse)': 'Ribo-depleted, cells', 'Caris older assay (Agilent V7), FFPE': 'Caris older assay', 'Caris hybrid assay, FFPE': 'Caris hybrid assay', 'Outside-lab polyA (BostonGene), frozen': 'Outside-lab polyA'}
ORDER = list(SHORT)


def heat(ax, M, cmap, lo, hi, fmt, txt=None):
    v = M.to_numpy(float); ax.imshow(np.ma.masked_invalid(v), cmap=cmap, vmin=lo, vmax=hi, aspect='auto'); t = v if txt is None else txt
    for i in range(v.shape[0]):
        for j in range(v.shape[1]):
            if np.isfinite(v[i, j]): r, g, b, _ = cmap((np.clip(v[i, j], lo, hi) - lo) / (hi - lo)); ax.text(j, i, fmt(t[i][j]), ha='center', va='center', fontsize=8, color='white' if .3 * r + .59 * g + .11 * b < .55 else INK)
            else: ax.text(j, i, '–', ha='center', va='center', color=MUT, fontsize=8)
    ax.set_xticks(range(v.shape[1]), M.columns, rotation=40, ha='right', fontsize=8.5); ax.set_yticks(range(v.shape[0]), M.index, fontsize=8.5); ax.tick_params(length=0); ax.set_xticks(np.arange(-.5, v.shape[1]), minor=True); ax.set_yticks(np.arange(-.5, v.shape[0]), minor=True); ax.grid(which='minor', color='white', lw=2); ax.tick_params(which='minor', length=0)
    for s in ax.spines.values(): s.set_visible(False)
def done(f, O, n): f.savefig(O / f'{n}.png', dpi=160, bbox_inches='tight', metadata={'Software': None}); plt.close(f)


def draw(O, prof=None):
    T = lambda n, **k: pd.read_csv(O / f'{n}.tsv', sep='\t', **k); S = json.loads((O / 'summary.json').read_text())
    if (O / 'q1_read_level_groups.tsv').exists() and prof:      # 1 reads
        G = T('q1_read_level_groups', index_col=0); od = [g for g in ['polyA, frozen (BostonGene)', 'V7+UTR capture, FFPE (BostonGene)', 'Caris older', 'Caris hybrid', 'patient'] if g in G.index]; G = G.loc[od]; n = T('q1_read_level').group.value_counts(); f, (a, b) = plt.subplots(1, 2, figsize=(13, 4.4), gridspec_kw=dict(width_ratios=[1.15, 1], wspace=.12)); left = np.zeros(len(G)); y = np.arange(len(G))[::-1]
        P = pd.DataFrame({'coding': G.coding, 'UTRs': G.utr3 + G.utr5, 'intron and intergenic': G.intron + G.intergenic, 'non-coding exon': G.ncRNA})
        for (k, v), c in zip(P.items(), [B, OR, AQ, YE]):
            a.barh(y, v, left=left, color=c, height=.58, ec='white', lw=1.5, label=k)
            for yy, l, w in zip(y, left, v):
                if w > .06: a.text(l + w / 2, yy, f'{w:.0%}', ha='center', va='center', fontsize=9, color='white' if c == B else INK)
            left += v.to_numpy()
        a.set_yticks(y, [f'{g}\n(n={n[g]})' for g in G.index]); a.set_xticks([]); a.spines[['bottom', 'left']].set_visible(False); a.tick_params(length=0); a.set_title('Where the sequenced bases fall (median library)'); a.legend(ncol=4, loc='upper left', bbox_to_anchor=(-.02, 0), fontsize=9, handlelength=1)
        x = np.arange(100) + .5
        for g, c, ls in [('polyA, frozen (BostonGene)', MUT, '-'), ('V7+UTR capture, FFPE (BostonGene)', B, '-'), ('Caris older', AQ, '-'), ('Caris hybrid', OR, '-'), ('patient', INK, '--')]:
            q = [p for k, p in prof.values() if k == g]
            if q: b.plot(x, np.median(q, 0) * 100, color=c, lw=2, ls=ls, label=g)
        b.axhline(1, color=GR, lw=1, zorder=0); b.set_xlabel('position along the transcript, 5′ to 3′ (%)'); b.set_ylabel('share of depth (even = 1)'); b.set_ylim(0, 3.3); b.yaxis.set_label_position('right'); b.yaxis.tick_right(); b.spines['left'].set_visible(False); b.legend(fontsize=8.5, loc='upper right'); b.set_title('Depth along the transcript'); done(f, O, 'fig1_reads')
    K = T('q1_gene_classes').pivot(index='gene_class', columns='platform', values='median_fold').reindex(columns=[c for c in ORDER if c in T('q1_gene_classes').platform.unique()]); rows = ['ribosomal proteins', 'transcript under 1 kb', 'GC over 60%', 'GC under 38%', 'non-polyadenylated (published list)', 'mitochondrial-encoded', 'Caris panel genes']; K = K.loc[rows]; K.columns = [SHORT[c] for c in K]; K.index = ['ribosomal protein genes', 'transcript under 1 kb', 'GC over 60%', 'GC under 38%', 'genes without a polyA tail', 'mitochondrial genes', '720 Caris panel genes']      # 2 classes
    f, a = plt.subplots(figsize=(11.5, 3.9)); heat(a, np.log2(K), DIV, -4, 4, lambda v: f'{v:.1f}×' if v >= .95 else f'1/{1 / v:.0f}' if v < .67 else f'{v:.1f}×', K.to_numpy()); a.set_title('How far each method moves a class of genes against standard polyA (median fold; blue = under-read, orange = over-read)'); done(f, O, 'fig2_gene_classes')
    X = T('q1_explained_terms'); V = X.pivot(index='term', columns='platform', values='r2_alone'); V = V[[c for c in ORDER if c in V]]; fu = X.groupby('platform').full_r2.first(); V.loc['all terms together'] = fu[V.columns]; V = V.loc[['length and exon count', 'GC content', 'expression level', 'coding and 3′UTR share', 'share of transcript under a probe', 'polyA status, histones', 'all terms together']]; V.columns = [SHORT[c] for c in V]      # 3 explained
    f, a = plt.subplots(figsize=(10.5, 3.7)); heat(a, V.clip(lower=0), SEQ, 0, .65, lambda v: f'{v:.0%}'); a.axhline(5.5, color=INK, lw=1); a.set_title('Share of each platform’s per-gene shift that named causes predict, in genes held out of the fit'); done(f, O, 'fig3_explained')
    C = T('q1_footprint_similarity', index_col=0); o = [c for c in ORDER if c in C]; C = C.loc[o, o]; C.index = C.columns = [SHORT[c] for c in o]; f, a = plt.subplots(figsize=(8.6, 6.2)); heat(a, C, DIV, -1, 1, lambda v: f'{v:.2f}'); a.set_title('Do two platforms bend the same genes the same way? (rank correlation of per-gene shifts)'); done(f, O, 'fig4_similarity')
    # 5 the published Caris shift
    if (O / 'm10_scatter.tsv').exists():
        Q = T('m10_scatter'); f, ax = plt.subplots(1, 2, figsize=(11, 4.7), sharey=True); 
        for a, k, t in [(ax[0], 'older', 'Caris older assay (11 open libraries)'), (ax[1], 'hybrid', 'Caris hybrid assay (2 open libraries)')]:
            i = Q.panel == 0; a.scatter(Q.published[i], Q[k][i], s=5, color=B, alpha=.18, lw=0, rasterized=True, label='other genes'); a.scatter(Q.published[~i], Q[k][~i], s=9, color=OR, alpha=.65, lw=0, rasterized=True, label='panel genes'); a.plot([-5, 4], [-5, 4], color=MUT, lw=1, ls='--'); a.set_xlim(-5, 4); a.set_ylim(-6, 10.5); a.set_title(t); a.set_xlabel('Caris’s own published conversion, log2'); r = S['M10_checks'][{'older': 'Caris older assay (Agilent V7), FFPE', 'hybrid': 'Caris hybrid assay, FFPE'}[k]]; a.text(.03, .95, f"rank correlation outside the panel {r['off_panel']:.2f}\npanel genes read {r['panel_boost_fold']:.1f}× the rest", transform=a.transAxes, va='top', fontsize=9.5)
        ax[0].set_ylabel('shift measured in open Caris samples, log2'); h = ax[1].legend(loc='lower right', markerscale=2.5, fontsize=9); [q.set_alpha(1) for q in h.legend_handles]; done(f, O, 'fig5_published_shift')
    # 6 what earns its keep on tumours of known type
    M = T('q6_robust_features').set_index('features'); m = T('m10_published_caris_shift').set_index('correction'); t5 = T('q5_caris_controls').set_index(['control', 'correction']); rows = []; old = lambda c: t5.reset_index().query('correction==@c and control not in ["pancreatic","rectal"]').extreme.median()
    add = lambda n, p, r, o, e: rows.append((n, p, r, o, e)); b = M.loc['M0 all robust genes']; add('nothing', b.E_pancreatic, b.E_rectal, b.E_older, b.E0_outside_polyA)
    for n, c in [('public paired tumours (another vendor)', 'BostonGene pairs only'), ('+ older Caris samples', 'pairs + older Caris'), ('+ the other hybrid sample', 'pairs + older Caris + other hybrid control')]: add(n, t5.loc[('pancreatic', c)].extreme, t5.loc[('rectal', c)].extreme, old(c) if 'older' not in n and 'hybrid' not in n else np.nan, b.E0_outside_polyA)
    w = m.loc['M10 published Caris shift']; add('Caris’s own published conversion', w.pancreatic, w.rectal, w.older_median, w.E0); w = M.loc['M9 self-fitted curve']; add('each sample’s own length and GC curve', w.E_pancreatic, w.E_rectal, w.E_older, w.E0_outside_polyA); w = m.loc['M10 then M9']; add('both of the last two', w.pancreatic, w.rectal, w.older_median, w.E0)
    if (O / 'm8_common_territory.tsv').exists():
        q = T('m8_common_territory').set_index('counted_over')
        for k, n in [('common territory', 'count only exons Caris probes cover'), ('common territory + self-fitted curve', 'same, plus own curve')]: w = q.loc[k]; add(n, w.pancreatic, w.rectal, w.older_median, w.get('E0_polyA', np.nan))
    f, a = plt.subplots(figsize=(9.6, .5 * len(rows) + 1.3)); y = np.arange(len(rows))[::-1]
    for yy, r in zip(y, rows):
        a.plot([min(r[1:4]), max(r[1:4])] if np.isfinite(r[3]) else [min(r[1:3]), max(r[1:3])], [yy, yy], color=GR, lw=3, zorder=1); a.plot([r[4]] * 2, [yy - .32, yy + .32], color=INK, lw=2, zorder=2)
        for v, c, mk in [(r[1], B, 'o'), (r[2], OR, 's'), (r[3], AQ, 'D')]: a.scatter(v, yy, s=70, color=c, marker=mk, ec='white', lw=1.5, zorder=3)
    for l, c, mk in [('hybrid: pancreatic', B, 'o'), ('hybrid: rectal', OR, 's'), ('older assay: median of 11', AQ, 'D')]: a.scatter([], [], color=c, marker=mk, s=60, label=l)
    a.plot([], [], color=INK, lw=2, label='limit: what an ordinary outside-lab polyA tumour scores'); a.legend(loc='upper left', bbox_to_anchor=(-.02, -.13), ncol=2, fontsize=9); a.set_yticks(y, [r[0] for r in rows]); a.tick_params(length=0); a.set_xlim(.08, .55); a.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1, 0)); a.grid(axis='x', color=GR, lw=.7); a.set_axisbelow(True); a.spines['left'].set_visible(False); a.set_xlabel('random gene sets that look “extreme” (a perfect match gives about 10%)'); a.set_title('Tumours of known type: how much false signal is left after each correction'); done(f, O, 'fig6_corrections')
    # 7 truth: same tumour, two libraries
    f, ax = plt.subplots(1, 2, figsize=(12, 3.9), gridspec_kw=dict(wspace=.08), sharey=True); names = {'BG': 'BostonGene, FFPE capture', 'TE': 'Tempus, FFPE capture', 'SU': 'SU2C, frozen capture*', 'TF': 'TCGA, FFPE ribo-depleted'}; y = np.arange(4)[::-1]
    for a, k, t in [(ax[0], 'T', 'Error over 50 general gene sets'), (ax[1], 'tead_error', 'Error of the TEAD score')]:
        for yy, s in zip(y, names):
            v = [M.loc[n, f'{k}_{s}'] for n in ['M0 all robust genes', 'M5 reliable genes', 'M9 self-fitted curve']]; a.plot([min(v), max(v)], [yy, yy], color=GR, lw=3, zorder=1)
            for q, c, mk, dy, l in zip(v, [MUT, AQ, B], ['o', 'D', 's'], [.17, 0, -.17], ['uncorrected', 'only genes that agreed in BostonGene and Tempus', 'each sample’s own curve']): a.scatter(q, yy + dy, s=62, color=c, marker=mk, ec='white', lw=1.2, zorder=3, label=l if s == 'BG' else None)
        a.set_yticks(y, names.values()); a.set_xlim(0); a.set_title(t); a.set_xlabel('percentile points away from the same tumour’s polyA library'); a.grid(axis='x', color=GR, lw=.7); a.set_axisbelow(True); a.tick_params(length=0); a.spines['left'].set_visible(False)
    ax[0].legend(loc='upper left', bbox_to_anchor=(-.02, -.2), ncol=3, fontsize=9); done(f, O, 'fig7_truth')
if __name__ == '__main__': draw(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / 'results/platform-footprint')
