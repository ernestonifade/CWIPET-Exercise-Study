import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Ellipse
import streamlit as st
import warnings

warnings.filterwarnings('ignore')

from utils.data_io import load_result_csv, load_data_excel

plt.rcParams['path.simplify'] = True
plt.rcParams['path.simplify_threshold'] = 1.0
plt.rcParams['agg.path.chunksize'] = 10000


# =====================================================================
# DATA LOADER (GitHub)
# =====================================================================
@st.cache_data(ttl=300)
def load_results():
    pca_scores_df = load_result_csv('fig3_pca_scores.csv')
    perm_df       = load_result_csv('fig3_permanova_summary.csv')
    return pca_scores_df, perm_df


load_fig3_results = load_results


# =====================================================================
# HELPERS
# =====================================================================
def confidence_ellipse(x, y, ax, n_std=2.0, **kwargs):
    if x.size == 0 or y.size == 0:
        return None
    cov = np.cov(x, y)
    if not np.isfinite(cov).all():
        return None
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    theta = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    width, height = 2 * n_std * np.sqrt(vals)
    ellipse = Ellipse(xy=np.array([np.mean(x), np.mean(y)]),
                      width=width, height=height, angle=theta, **kwargs)
    ax.add_patch(ellipse)
    return ellipse


# =====================================================================
# VIEW 1: PCA trio
# =====================================================================
def render_pca_trio(pca_scores_df):
    mpl.rcParams['svg.fonttype'] = 'none'
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica', 'FreeSans',
                            'DejaVu Sans', 'sans-serif'],
        'font.size': 8,
        'axes.titlesize': 9,
        'axes.labelsize': 8,
        'xtick.labelsize': 7,
        'ytick.labelsize': 7,
        'legend.fontsize': 7,
        'axes.labelweight': 'bold',
        'axes.titleweight': 'bold',
        'figure.dpi': 100,
        'savefig.dpi': 600,
    })

    fig, ax = plt.subplots(1, 1, figsize=(5.0, 4.2), constrained_layout=True)

    panel_code = '3C'
    panel_title = 'Post-Exercise Adj (4 Candidates)'

    sub_scores = pca_scores_df[
        pca_scores_df['Panel'].astype(str).str.contains(panel_code)
    ]
    if sub_scores.empty:
        st.warning(f"No PCA rows found for Panel {panel_code}.")
        return

    ev1 = sub_scores['EV_PC1'].iloc[0]
    ev2 = sub_scores['EV_PC2'].iloc[0]

    order = ('22C', 'Control', '8C')
    colors = ('#f57a00', '#00f5d4', '#002df5')  
    palette = {lvl: col for lvl, col in zip(order, colors)}
    markers = {'22C': 'o', 'Control': 's', '8C': '^'}

    present_levels = [lvl for lvl in order if lvl in sub_scores['group'].values]

    for lvl in present_levels:
        sub = sub_scores[sub_scores['group'] == lvl]
        if sub.empty:
            continue
        ax.scatter(sub['PC1'], sub['PC2'], color=palette[lvl], alpha=0.9,
                   label=lvl, edgecolor='white', linewidth=0.1,
                   marker=markers.get(lvl, 'o'), s=21)

        if len(sub) >= 3:
            confidence_ellipse(
                sub['PC1'].values, sub['PC2'].values, ax,
                n_std=2.0, edgecolor=palette[lvl],
                facecolor='none', lw=2, ls='--', alpha=0.9,
            )

    cents = (sub_scores.groupby('group')[['PC1', 'PC2']]
             .mean().reindex(present_levels).dropna().reset_index())

    if len(cents) > 1:
        ax.plot(cents['PC1'], cents['PC2'], '-k', lw=1.2, alpha=0.7)
        ax.scatter(cents['PC1'], cents['PC2'], s=21, c='none',
                   edgecolors='k', lw=1.0, zorder=5)
        for i in range(len(cents) - 1):
            ax.annotate(
                '',
                xy=(cents.loc[i + 1, 'PC1'], cents.loc[i + 1, 'PC2']),
                xytext=(cents.loc[i, 'PC1'], cents.loc[i, 'PC2']),
                arrowprops=dict(arrowstyle='-|>', lw=1.0, color='k'),
            )

    ax.set_xlabel(f"PC1 ({ev1 * 100:.2f}% variance)")
    ax.set_ylabel(f"PC2 ({ev2 * 100:.2f}% variance)")
    plt.setp(ax.get_yticklabels(), fontweight='bold')
    plt.setp(ax.get_xticklabels(), fontweight='bold')
    ax.set_title(panel_title, fontweight='bold')
    ax.grid(True, alpha=0.25)
    ax.legend(loc='upper right', frameon=False,
              prop={'weight': 'bold', 'size': 7})

    plt.suptitle("Figure 3C: Multivariate Profile Discrimination — Post-Exercise",
                 y=1.04, fontweight='bold', fontsize=9.5)

    st.pyplot(fig)
    plt.close(fig)


# =====================================================================
# VIEW 2: PCA + PERMANOVA results table
# =====================================================================
def render_pca_results_table(perm_df):
    df = perm_df.copy()

    if df.empty:
        st.info("No PERMANOVA results available.")
        return

    for col in ['Centroid Distance (PC1-2)', 'Pseudo-F Statistic']:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors='coerce').round(3)

    for col in ['p_value_raw', 'p_value_FDR']:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors='coerce').apply(
                lambda p: f'{p:.4f}' if pd.notnull(p) and p >= 0.0001
                else ('< 0.0001' if pd.notnull(p) else 'N/A')
            )

    st.markdown(
        """
        <div style="background-color: #f8f9fa; border-left: 4px solid #007bff;
                    padding: 10px 14px; margin-bottom: 12px; border-radius: 4px;
                    font-size: 11px; line-height: 1.5; color: #343a40;">
            <b>PCA & PERMANOVA Statistical Summary:</b> Pseudo-<i>F</i>,
            centroid separation, and permutation <i>p</i>-values comparing
            group multivariate profiles.
        </div>
        """,
        unsafe_allow_html=True,
    )

    st.subheader('PERMANOVA & PC Centroid Separation (8C vs. Control vs. 22C)')
    st.dataframe(df, use_container_width=True)


# =====================================================================
# MAIN RENDERER
# =====================================================================
def render_figure3():
    pca_scores_df, perm_df = load_results()

    selected_view = st.selectbox(
        'Select Section View:',
        [
            '📊 Figure 3A–C: PCA Trio (Baseline, Post-All, Post-Candidates)',
            '🔍 PCA & PERMANOVA Results Table',
        ],
    )

    st.markdown('---')

    if selected_view == '📊 Figure 3A–C: PCA Trio (Baseline, Post-All, Post-Candidates)':
        st.markdown(
            """
            <div style="background-color: #f8f9fa; border-left: 4px solid #007bff;
                        padding: 10px 14px; margin-bottom: 12px; border-radius: 4px;
                        font-size: 11px; line-height: 1.5; color: #343a40;">
                <b>Figure 3A–C (Multivariate Profile Discrimination):</b>
                Side-by-side PCA score plots comparing group clustering at Baseline
                (Panel A), Post-Exercise across all proteins (Panel B), and
                Post-Exercise restricted to the candidate subset (Panel C).
            </div>
            """,
            unsafe_allow_html=True,
        )
        render_pca_trio(pca_scores_df)

    elif selected_view == '🔍 PCA & PERMANOVA Results Table':
        render_pca_results_table(perm_df)
