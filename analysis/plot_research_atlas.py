"""Render research atlas figures from saved coordinates and model scores."""

from pathlib import Path
import hashlib
import json

import matplotlib
matplotlib.use('Agg')
from adjustText import adjust_text
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'output/research-report/figures'
SOURCES = {
    'umap': ROOT / 'results/tcga-umap/reference_points.tsv',
    'pca': ROOT / 'results/tcga-umap/reference_PCA.tsv.gz',
    'patient': ROOT / 'results/tcga-umap/patient_projection.tsv',
    'neighbors': ROOT / 'results/tcga-umap/patient_neighbors.tsv',
    'summary': ROOT / 'results/tcga-umap/summary.json',
    'scores': ROOT / 'results/lineage/case_scores.tsv',
}
FIGURE_SIZE = (10, 6.25)
INK = '#182c3b'
MUTED = '#526474'
GRID = '#dce5ea'
PATIENT_COLOR = '#e60044'
PROJECT_COLORS = {
    'ACC': '#0074a5', 'BLCA': '#005e72', 'BRCA': '#de6d08', 'CESC': '#e78d2b',
    'CHOL': '#52a353', 'COAD': '#19824b', 'DLBC': '#2d1a48', 'ESCA': '#b46116',
    'GBM': '#7851a9', 'HNSC': '#ac2e85', 'KICH': '#98614b', 'KIRC': '#be8a39',
    'KIRP': '#c15177', 'LAML': '#bd6cd8', 'LGG': '#75829f', 'LIHC': '#282f22',
    'LUAD': '#2463c5', 'LUSC': '#d9421d', 'MESO': '#008a91', 'OV': '#16a7d5',
    'PAAD': '#352f77', 'PCPG': '#59459f', 'PRAD': '#3b49a7', 'READ': '#8fbe42',
    'SARC': '#827324', 'SKCM': '#586d37', 'STAD': '#b22b46', 'TGCT': '#849508',
    'THCA': '#857256', 'THYM': '#b8a318', 'UCEC': '#823261', 'UCS': '#da6190',
    'UVM': '#742d1d',
}
GDC_PROJECT_LIST = 'https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/tcga-study-abbreviations'
GDC_FULL_NAMES = {
    'CESC': 'Cervical squamous cell carcinoma and endocervical adenocarcinoma',
    'DLBC': 'Lymphoid neoplasm diffuse large B-cell lymphoma',
    'GBM': 'Glioblastoma multiforme',
    'HNSC': 'Head and neck squamous cell carcinoma',
    'KIRC': 'Kidney renal clear cell carcinoma',
    'KIRP': 'Kidney renal papillary cell carcinoma',
    'LGG': 'Brain lower grade glioma',
    'LUSC': 'Lung squamous cell carcinoma',
    'OV': 'Ovarian serous cystadenocarcinoma',
    'PCPG': 'Pheochromocytoma and paraganglioma',
    'SKCM': 'Skin cutaneous melanoma',
    'TGCT': 'Testicular germ cell tumors',
    'UCEC': 'Uterine corpus endometrial carcinoma',
}
DISPLAY_CLASSES = {
    'MESO': 'Mesothelioma',
    'LUSC': 'Lung squamous carcinoma',
    'LUAD': 'Lung adenocarcinoma',
    'MEN': 'Meningioma',
}


def read_inputs():
    umap = pd.read_csv(SOURCES['umap'], sep='\t').set_index('th_dataset_id')
    pca = pd.read_csv(SOURCES['pca'], sep='\t').set_index('th_dataset_id')
    patient = pd.read_csv(SOURCES['patient'], sep='\t').set_index('sample')
    summary = json.loads(SOURCES['summary'].read_text())
    scores = pd.read_csv(SOURCES['scores'], sep='\t').set_index(['model', 'label'])
    neighbors = pd.read_csv(SOURCES['neighbors'], sep='\t')
    if not all(frame.index.is_unique for frame in (umap, pca, patient, scores)):
        raise ValueError('Saved reference, patient and score rows must have unique indices')
    if set(umap.index) != set(pca.index) or not umap.project.equals(pca.loc[umap.index, 'project']):
        raise ValueError('Saved PCA and UMAP reference identities disagree')
    if not umap.study_donor_id.is_unique or len(umap) != summary['reference_samples']:
        raise ValueError('Saved reference must have one tumor per donor and the documented sample count')
    labels = umap.project.str.removeprefix('TCGA-')
    if set(labels) != set(PROJECT_COLORS) or set(labels) != set(summary['project_names']):
        raise ValueError('Saved TCGA projects must match the atlas color and name keys')
    pca = pca.loc[umap.index, [f'PC{i}' for i in range(1, summary['PCA_components'] + 1)]]
    coordinates = pca.join(umap[['umap1', 'umap2']])
    if list(patient.index) != ['PATIENT'] or not np.isfinite(patient.to_numpy(dtype=float)).all():
        raise ValueError('Expected exactly one finite saved patient projection')
    if not np.isfinite(coordinates.to_numpy()).all():
        raise ValueError('Expected finite reference coordinates')
    variances = pca.var()
    explained_pct = 100 * summary['PCA_variance_explained'] * variances / variances.sum()
    return coordinates.assign(project=labels), patient.loc['PATIENT'], summary, scores, explained_pct, neighbors


def save_figure(fig, name):
    for extension in ('pdf', 'svg', 'png'):
        fig.savefig(OUT / f'{name}.{extension}', dpi=300, facecolor='white')
    plt.close(fig)


def inside_window(frame, columns, window):
    x_low, x_high, y_low, y_high = window
    return frame[columns[0]].between(x_low, x_high) & frame[columns[1]].between(y_low, y_high)


def set_heading(fig, title, subtitle):
    fig.text(.075, .945, title, weight='bold', size=18, ha='left', va='top')
    fig.text(.075, .885, subtitle, size=10.5, ha='left', va='top', color=MUTED)


def style_axis(ax):
    ax.set_axisbelow(True)
    ax.grid(color=GRID, linewidth=.55, alpha=.62)
    ax.tick_params(length=3, labelsize=9.5, color='#a4b3bd')
    for name in ('left', 'bottom'):
        ax.spines[name].set_color('#a4b3bd')


def plot_map(reference, patient, columns, axis_names, name, title, zoom_window, *, neighbors=None):
    zoom = neighbors is not None
    shown = reference[inside_window(reference, columns, zoom_window)] if zoom else reference
    plotted_groups = shown.groupby('project', sort=True)
    full_count = f'{len(reference):,} reference tumors across {reference.project.nunique()} TCGA projects'
    subtitle = (f'{len(shown):,} reference tumors inside the dashed window on the full map'
                if zoom else f'{full_count}  |  One dot per donor')
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    fig.subplots_adjust(left=.10, right=.965, top=.834, bottom=.143)
    set_heading(fig, title, subtitle)
    style_axis(ax)
    ax.set(xlabel=axis_names[0], ylabel=axis_names[1])
    for project, group in plotted_groups:
        ax.scatter(group[columns[0]], group[columns[1]], color=PROJECT_COLORS[project],
                   s=21 if zoom else 13, alpha=.80, edgecolors='white', linewidths=.13,
                   zorder=3)

    patient_point = patient.loc[list(columns)].to_numpy(dtype=float)
    ax.scatter(*patient_point, marker='*', s=265, color=PATIENT_COLOR, edgecolors='white',
               linewidths=1.1, zorder=10)
    visible_neighbors = shown.iloc[0:0]
    if zoom:
        left, right, bottom, top = zoom_window
        ax.set(xlim=(left, right), ylim=(bottom, top))
        visible_neighbors = shown.loc[shown.index.isin(neighbors.index)]
        ax.scatter(visible_neighbors[columns[0]], visible_neighbors[columns[1]], s=43,
                   facecolors='none', edgecolors='#102838', linewidths=.9, zorder=7)
    else:
        ax.margins(x=.085, y=.115)
        left, right, bottom, top = zoom_window
        ax.add_patch(Rectangle((left, bottom), right - left, top - bottom, fill=False,
                               linestyle=(0, (4, 3)), linewidth=1.0, edgecolor='#435f72',
                               zorder=2))

    texts, targets = [], []
    for project, group in plotted_groups:
        if zoom and len(group) < 5:
            continue
        center = group.loc[:, list(columns)].median().to_numpy()
        artist = ax.text(*center, project, color=INK, fontsize=10.1 if zoom else 9.4,
                         weight='bold', ha='center', va='center', zorder=8,
                         bbox={'facecolor': 'white', 'edgecolor': 'none', 'pad': 1.25, 'alpha': .87})
        texts.append(artist)
        targets.append(center)
    texts.append(ax.text(*patient_point, 'Patient', color='#b60035', fontsize=11.6,
                         weight='bold', ha='center', va='center', zorder=12,
                         bbox={'facecolor': 'white', 'edgecolor': 'none', 'pad': 2, 'alpha': .92}))
    targets.append(patient_point)
    target_values = np.array(targets)
    static = np.vstack((target_values, visible_neighbors.loc[:, list(columns)].to_numpy()))
    np.random.seed(41)
    adjust_text(texts, x=static[:, 0], y=static[:, 1],
                target_x=target_values[:, 0], target_y=target_values[:, 1],
                expand=(1.21, 1.42), force_text=(.42, .58), force_static=(.34, .48),
                force_pull=(.017, .024), max_move=(10, 10), iter_lim=350,
                min_arrow_len=5, ax=ax,
                arrowprops={'arrowstyle': '-', 'color': '#667a89', 'lw': .55, 'alpha': .8})

    if zoom:
        metric = '50-dimensional PCA' if columns[0] == 'PC1' else '2D UMAP'
        meso_count = (neighbors.project == 'MESO').sum()
        footer = (f'Rings mark {len(visible_neighbors)} of 15 nearest references in {metric} '
                  f'({meso_count} MESO in the full 15).')
    else:
        footer = 'Labels mark project medians and are shifted for clarity. The dashed box marks the patient close-up.'
    fig.text(.075, .028, footer, fontsize=9.2, color=MUTED)
    save_figure(fig, name)
    metadata = {'reference_points_plotted': len(shown), 'projects_plotted': int(shown.project.nunique()),
                'project_labels': [artist.get_text() for artist in texts[:-1]],
                'patient_coordinates': {column: float(value) for column, value in zip(columns, patient_point)},
                'zoom_bounds': dict(zip(('xmin', 'xmax', 'ymin', 'ymax'), zoom_window))}
    if zoom:
        metadata['neighbor_rings'] = {'space': metric, 'visible': len(visible_neighbors), 'total': len(neighbors),
                                      'project_counts': neighbors.project.value_counts().to_dict()}
    return metadata


def plot_classifier(scores):
    fig, axes = plt.subplots(1, 2, figsize=FIGURE_SIZE)
    fig.subplots_adjust(left=.27, right=.958, top=.78, bottom=.19, wspace=.28)
    set_heading(fig, 'Two four-class RNA comparisons',
                'Saved scores for the same specimen  |  Higher scores rank first within each model')
    labels = list(DISPLAY_CLASSES)
    colors = [PROJECT_COLORS.get(label, '#81778d') for label in labels]
    models = (
        ('rank_centroid', 'Reference centroid', 'Expression correlation', (-1.02, 1.02), [-1, -.5, 0, .5, 1]),
        ('rank_logistic', 'Regularized logistic model', 'Decision score', (-1.85, 2.38), [-1, 0, 1, 2]),
    )
    values_by_model = {}
    for ax, (model, heading, unit, limits, ticks) in zip(axes, models):
        values = scores.loc[model].loc[labels, 'score'].to_numpy()
        if not np.isfinite(values).all():
            raise ValueError(f'Expected finite saved scores for {model}')
        values_by_model[model] = dict(zip(labels, map(float, values)))
        ax.barh(range(len(labels)), values, color=colors, height=.57, zorder=3)
        ax.axvline(0, color='#8499a6', lw=.9, zorder=2)
        ax.set_yticks(range(len(labels)), DISPLAY_CLASSES.values() if ax is axes[0] else [])
        ax.tick_params(axis='y', labelsize=10.5, length=0)
        ax.invert_yaxis()
        ax.set_xlim(*limits)
        ax.set_xticks(ticks)
        ax.set_title(heading, fontsize=12.5, weight='bold', loc='left', pad=10)
        ax.set_xlabel(unit, fontsize=10.5)
        ax.set_axisbelow(True)
        ax.xaxis.grid(color=GRID, linewidth=.6)
        ax.spines[['left', 'bottom']].set_visible(False)
        for position, value in enumerate(values):
            shift = .036 * (limits[1] - limits[0])
            ax.text(value + np.sign(value) * shift, position, f'{value:.3f}',
                    ha='left' if value >= 0 else 'right', va='center', fontsize=10.5,
                    weight='bold' if value == values.max() else 'normal')
    fig.text(.075, .080, 'The panels use different scoring units. Neither scale gives a diagnosis probability.',
             fontsize=9.8, color=MUTED)
    save_figure(fig, 'classifier-scores')
    return {'scores': values_by_model}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        'font.family': 'DejaVu Sans', 'font.size': 10.5, 'text.color': INK,
        'axes.labelcolor': INK, 'axes.spines.top': False, 'axes.spines.right': False,
        'xtick.color': MUTED, 'ytick.color': MUTED, 'pdf.fonttype': 42, 'svg.fonttype': 'none',
    })
    reference, patient, summary, scores, explained, neighbors = read_inputs()
    pca_axes = (f'PC1 ({explained.PC1:.1f}% of selected-gene variation)',
                f'PC2 ({explained.PC2:.1f}%)')
    maps = (
        ('umap', 'UMAP2D', ('umap1', 'umap2'), ('UMAP 1 (arbitrary units)', 'UMAP 2 (arbitrary units)'),
         'UMAP reference atlas', (.9, 12.6, -6.2, 2.3),
         'UMAP was fit to 50 reference PCs. The patient was projected afterward. The 2D display emphasizes local neighborhoods.'),
        ('pca', 'PCA50', ('PC1', 'PC2'), pca_axes,
         'PCA reference atlas', (-5.5, 3.0, -5.4, 1.4),
         'The plot shows two of the 50 reference components. Patient neighbor counts in PCA use all 50 components.'),
    )
    figures = {}
    for key, space, columns, axes, title, window, description in maps:
        near = neighbors.loc[neighbors.space.eq(space) & neighbors.neighbor_rank.le(15)]
        ranks = sorted(near.neighbor_rank.tolist())
        selected = reference.loc[near['sample']]
        if ranks != list(range(1, 16)) or not selected.index.is_unique or selected.project.tolist() != near.project.tolist():
            raise ValueError(f'Saved neighbor identities, ranks or projects disagree for {space}')
        for zoom, suffix, heading in ((False, 'atlas', title), (True, 'patient-zoom', f'{key.upper()} patient region')):
            basename = f'{key}-{suffix}'
            figure = plot_map(reference, patient, columns, axes, basename, heading, window,
                              neighbors=selected if zoom else None)
            figures[basename] = {'caption': description, **figure}
    figures['classifier-scores'] = {
        'caption': 'The four classes have separate correlation and decision scores. Values rank classes within a model. The reference-change sensitivity analysis is described in the report.',
        **plot_classifier(scores),
    }
    for basename, figure in figures.items():
        figure['files'] = {ext: f'{basename}.{ext}' for ext in ('pdf', 'svg', 'png')}
    project_key = [
        {'project': f'TCGA-{code}', 'abbreviation': code,
         'name': GDC_FULL_NAMES.get(code, summary['project_names'][code]),
         'color': PROJECT_COLORS[code], 'count': int(count)}
        for code, count in reference.project.value_counts().sort_index().items()
    ]
    metadata = {
        'figure_size_inches': FIGURE_SIZE,
        'reference_points': len(reference),
        'patient_points': 1,
        'projects': project_key,
        'project_names_source': GDC_PROJECT_LIST,
        'patient_color': PATIENT_COLOR,
        'pca_variance_percent': {'PC1': float(explained.PC1), 'PC2': float(explained.PC2)},
        'source_sha256': {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                          for path in SOURCES.values()},
        'figures': figures,
        'uses_saved_coordinates_and_scores': True,
        'refit_models': False,
    }
    (OUT / 'atlas-metadata.json').write_text(json.dumps(metadata, indent=2) + '\n')
    print(f'Rendered {len(figures)} figure sets from {len(reference):,} reference points and saved scores.')


if __name__ == '__main__':
    main()
