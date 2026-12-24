import os
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from adjustText import adjust_text
import streamlit as st
from utils.data_io import render_searchable_table
import warnings

warnings.filterwarnings('ignore')

plt.rcParams['path.simplify'] = True
plt.rcParams['path.simplify_threshold'] = 1.0
plt.rcParams['agg.path.chunksize'] = 10000

from utils.data_io import load_result_excel, load_data_excel


# =====================================================================
# LOADER (GitHub)
# =====================================================================
@st.cache_data
def load_results():
    df1       = load_data_excel('T-Three.xlsx')
    df2       = load_data_excel('T-Four.xlsx')
    wilcox_df = load_result_excel('results_fig1.xlsx')

    df1['time'] = 'time1'
    df2['time'] = 'time2'
    df1['ID'] = df1.index
    df2['ID'] = df2.index

    long_dfs = pd.concat([df1, df2], ignore_index=True)
    metabolite_cols = long_dfs.columns.drop(['ID', 'time']).tolist()

    long_df = long_dfs.melt(
        id_vars=['ID', 'time'],
        value_vars=metabolite_cols,
        var_name='Metabolite',
        value_name='Value'
    )
    return long_df, wilcox_df


# =====================================================================
# VIEW 1: Individual line plot
# =====================================================================
def render_individual_line_plot(long_df):
    mpl.rcParams['svg.fonttype'] = 'none'

    plt.rcParams.update({
        'font.family': 'Arial',
        'font.size': 8,
        'axes.titlesize': 9,
        'axes.labelsize': 8,
        'xtick.labelsize': 7,
        'ytick.labelsize': 7,
        'legend.fontsize': 7,
        'axes.labelweight': 'bold',
        'axes.titleweight': 'bold',
        'figure.dpi': 300,
        'savefig.dpi': 600
    })

    stats_lookup = {
        'sTNF-R1':       {'Log2FC': '+0.24', 'p': '0.0015'},
        'BAFF/TNFSF13B': {'Log2FC': '+0.07', 'p': '0.0035'},
        'Lactic Acid':   {'Log2FC': '+1.41', 'p': '0.035'}
    }

    target_metabolites = list(stats_lookup.keys())
    plot_df = long_df[long_df['Metabolite'].isin(target_metabolites)].copy()

    fig, axes = plt.subplots(1, 3, figsize=(6, 2.5),
                             layout='constrained', sharex=False)
    axes = axes.flatten()

    for i, metabolite in enumerate(target_metabolites):
        ax = axes[i]
        sub_df = plot_df[plot_df['Metabolite'] == metabolite].copy()

        if metabolite != 'Lactic Acid':
            sub_df['Value'] = np.log2(sub_df['Value'])

        sns.lineplot(
            data=sub_df, x='time', y='Value', hue='ID',
            ax=ax, legend=False, palette='Blues_d', alpha=0.5, linewidth=1.2
        )
        sns.scatterplot(
            data=sub_df, x='time', y='Value',
            ax=ax, color='black', s=25, zorder=3
        )

        fc_val = stats_lookup[metabolite]['Log2FC']
        p_val  = stats_lookup[metabolite]['p']

        ax.set_title(f"Shift in {metabolite}\n($\\text{{Log}}_2\\text{{FC}}$ = {fc_val},\n p_adj = {p_val})", pad=6)
        ax.set_xlabel("Timepoint")
        ax.set_ylabel("Log2 Expression Value")
        ax.set_xticks([0, 1])
        ax.set_xticklabels(['Baseline', 'Post-Ex (10m)'])
        ax.tick_params(axis='both')
        ax.grid(axis='y', linestyle='--', alpha=0.2)

    st.pyplot(fig)
    plt.close(fig)


# =====================================================================
# VIEW 2: Volcano plot
# =====================================================================
def render_volcano(results_df):
    mpl.rcParams['svg.fonttype'] = 'none'

    plt.rcParams.update({
        'font.family': 'Arial',
        'font.size': 8,
        'axes.titlesize': 9,
        'axes.labelsize': 8,
        'xtick.labelsize': 7,
        'ytick.labelsize': 7,
        'legend.fontsize': 7,
        'axes.labelweight': 'bold',
        'axes.titleweight': 'bold',
        'figure.dpi': 300,
        'savefig.dpi': 600
    })

    pre_df = results_df[["Component", "p-value", "median_difference"]].copy()
    pre_df = pre_df.rename(columns={
        "Component": "Metabolite",
        "p-value": "p_value",
    })
    pre_df["p_value"] = pd.to_numeric(pre_df["p_value"], errors="coerce")
    pre_df["median_difference"] = pd.to_numeric(pre_df["median_difference"], errors="coerce")
    pre_df = pre_df.dropna(subset=["p_value", "median_difference"])
    pre_df["neg_log_p"] = -np.log10(pre_df["p_value"])

    fig, ax = plt.subplots(figsize=(5.5, 5.5), dpi=300)

    p_thresh  = -np.log10(0.05)
    p_adjust  = -np.log10(0.0012)
    r_thresh_neg = 0
    r_thresh_pos = 0

    colors = []
    for _, row in pre_df.iterrows():
        if row["neg_log_p"] >= p_thresh and row["median_difference"] <= r_thresh_neg:
            colors.append("blue")
        elif row["neg_log_p"] >= p_thresh and row["median_difference"] >= r_thresh_pos:
            colors.append("red")
        else:
            colors.append("#dcdcdc")

    ax.scatter(pre_df["median_difference"], pre_df["neg_log_p"],
               c=colors, s=20, alpha=0.85,
               edgecolors="black", linewidths=0.4, zorder=3)

    ax.axhline(p_thresh, color="red", linestyle=":", linewidth=1.2,
               zorder=1, xmax=0.88,
               label=f'p = < 0.05 (-log10 = {p_thresh:.2f})')
    ax.axvline(r_thresh_neg, color="gray", linestyle="--", linewidth=0.8, zorder=1)
    ax.axvline(r_thresh_pos, color="gray", linestyle="--", linewidth=0.8, zorder=1)
    ax.axhline(p_adjust, color="blue", linestyle=":", linewidth=1.2,
               zorder=1, xmax=0.88,
               label='p_adj = p < 0.001 (-log10 = 3.0)')
    ax.legend(loc='upper left')

    texts = []
    for _, row in pre_df.iterrows():
        if row["neg_log_p"] >= p_thresh and abs(row["median_difference"]) >= r_thresh_pos:
            texts.append(ax.text(row["median_difference"], row["neg_log_p"],
                                 row["Metabolite"], color="#111111"))

    if texts:
        from adjustText import adjust_text
        adjust_text(texts,
                    arrowprops=dict(arrowstyle="-", color="#555555",
                                    linewidth=0.6, shrinkA=5),
                    expand_points=(4, 4.5),
                    expand_text=(2.5, 3.5),
                    ax=ax)

    ax.set_xlim(-2.60, 2.60)
    ax.set_ylim(0, pre_df["neg_log_p"].max() + 0.7)
    ax.set_xlabel(r"$\log_{2}$Fold change", weight="bold", labelpad=10)
    ax.set_ylabel(r"$-\log_{10}$ ($p$-value)", weight="bold", labelpad=10)
    ax.set_title("Cytokine-Metabolic Alterations: Post-exercise",
                 weight="bold", pad=13, loc="center")

    sns.despine(trim=True)
    plt.tight_layout()
    st.pyplot(fig)
    plt.close(fig)


# =====================================================================
# VIEW 3: Wilcoxon results table
# =====================================================================
def render_wilcoxon_table(wilcox_df):
    df = wilcox_df.copy()

    if df.empty:
        st.info("No Wilcoxon results available.")
        return

    for col in ['p_value', 'p_value_raw', 'p_value_FDR',
                'p-value', 'FDR_adjusted_p', 'median_difference']:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors='coerce').round(4)

    render_searchable_table(
        df,
        search_col=('Protein' if 'Protein' in df.columns
                    else ('Metabolite' if 'Metabolite' in df.columns
                          else ('Component' if 'Component' in df.columns else None))),
        title='Wilcoxon / differential-abundance results',
    )


# =====================================================================
# MAIN RENDERER
# =====================================================================
def render_figure1():
    long_df, wilcox_df = load_results()

    selected_view = st.selectbox(
        'Select Section View:',
        [
            '🔥 Individual line plot',
            '🌋 Volcano plot',
            '🔍 Wilcoxon results table',
        ],
    )

    st.markdown('---')

    if selected_view == '🔥 Individual line plot':
        render_individual_line_plot(long_df)

    elif selected_view == '🌋 Volcano plot':
        render_volcano(wilcox_df)

    elif selected_view == '🔍 Wilcoxon results table':
        render_wilcoxon_table(wilcox_df)
