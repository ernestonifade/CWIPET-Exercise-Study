import os
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm
import streamlit as st
import warnings

warnings.filterwarnings('ignore')

from utils.data_io import render_searchable_table, load_result_excel, load_data_excel


# =====================================================================
# LOADER (GitHub)
# =====================================================================
@st.cache_data
def load_results():
    long_df  = load_data_excel('ancova_data.xlsx')
    post_hoc = load_result_excel('ancova_posthoc_results.xlsx')
    return long_df, post_hoc

load_fig2_results = load_results

# =====================================================================
# VIEW 1: Baseline-adjusted EMM heatmap
# =====================================================================
def render_emm_heatmap(long_df):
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
        'figure.dpi': 200,
        'savefig.dpi': 600,
    })

    target_metabolites = [
        'Decanoic acid',
        'Glycolic acid',
        '4-Aminobutanoic acid',
        'Indole-3-Propionic Acid',
    ]

    emm_results = {}
    p_values_dict = {}

    for metabolite in target_metabolites:
        metabolite_df = long_df[long_df['Metabolite'] == metabolite].copy()
        if metabolite_df.empty:
            continue

        wide_df = metabolite_df.pivot_table(
            index=['Subject_ID', 'Group'],
            columns='Time',
            values='Value',
        ).reset_index()

        wide_df = wide_df.rename(columns={
            'Post-exercise': 'Post_exercise',
            'Post-immersion': 'Post_immersion',
        })

        required = {'Post_exercise', 'Post_immersion', 'Group'}
        if not required.issubset(wide_df.columns):
            continue

        wide_df = wide_df.dropna(subset=['Post_exercise', 'Post_immersion', 'Group'])
        if len(wide_df) < 4:
            continue

        try:
            model = smf.ols('Post_immersion ~ C(Group) + Post_exercise', data=wide_df).fit()
            anova_table = anova_lm(model, typ=2)
            group_pval = float(anova_table.loc['C(Group)', 'PR(>F)'])
            p_values_dict[metabolite] = group_pval

            eval_df = pd.DataFrame({
                'Group': wide_df['Group'].unique(),
                'Post_exercise': wide_df['Post_exercise'].mean(),
            })
            eval_df['ANCOVA_Adjusted_Post'] = model.predict(eval_df)
            emm_results[metabolite] = eval_df.set_index('Group')['ANCOVA_Adjusted_Post']
        except Exception as e:
            print(f"Skipping {metabolite}: {type(e).__name__}: {e}")
            continue

    if not emm_results:
        st.warning("No EMM results could be computed — check column names and group labels.")
        return

    emm_matrix = pd.DataFrame(emm_results).T

    desired_order = ['22°C', 'Control', '8°C']
    existing_order = [g for g in desired_order if g in emm_matrix.columns]
    emm_matrix = emm_matrix[existing_order]

    y_labels = []
    for met in emm_matrix.index:
        pval = p_values_dict.get(met, 1.0)
        p_str = 'p<0.001' if pval < 0.001 else f'p={pval:.3f}'
        y_labels.append(f"{met} ({p_str})")

    fig, ax = plt.subplots(figsize=(3.4, 3.2))

    sns.heatmap(
        emm_matrix,
        annot=True,
        fmt=".1f",
        cmap="Blues_r",
        cbar=False,
        linewidths=0.5,
        ax=ax,
    )

    ax.set_yticklabels(y_labels, rotation=0, fontsize=7)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right', fontsize=7)

    ax.set_title('Baseline-Adjusted EMMs', fontsize=9, fontweight='bold', pad=8)
    ax.set_xlabel('CWI Groups', fontsize=8, labelpad=5, fontweight='bold')

    plt.subplots_adjust(left=0.42, right=0.95, top=0.85, bottom=0.25)

    st.pyplot(fig)
    plt.close(fig)


# =====================================================================
# VIEW 2: ANCOVA summary table
# =====================================================================
def render_ancova_table(long_df):
    target_metabolites = [
        'Decanoic acid',
        'Glycolic acid',
        '4-Aminobutanoic acid',
        'Indole-3-Propionic Acid',
    ]

    rows = []
    for metabolite in target_metabolites:
        metabolite_df = long_df[long_df['Metabolite'] == metabolite].copy()
        if metabolite_df.empty:
            continue

        wide_df = metabolite_df.pivot_table(
            index=['Subject_ID', 'Group'],
            columns='Time',
            values='Value',
        ).reset_index()

        wide_df = wide_df.rename(columns={
            'Post-exercise': 'Post_exercise',
            'Post-immersion': 'Post_immersion',
        })

        required = {'Post_exercise', 'Post_immersion', 'Group'}
        if not required.issubset(wide_df.columns):
            continue

        wide_df = wide_df.dropna(subset=['Post_exercise', 'Post_immersion', 'Group'])
        if len(wide_df) < 4:
            continue

        try:
            model = smf.ols('Post_immersion ~ C(Group) + Post_exercise', data=wide_df).fit()
            anova_table = anova_lm(model, typ=2)

            ss_group = anova_table.loc['C(Group)', 'sum_sq']
            ss_resid = anova_table.loc['Residual', 'sum_sq']
            eta_sq = ss_group / (ss_group + ss_resid) if (ss_group + ss_resid) > 0 else np.nan

            rows.append({
                'Metabolite': metabolite,
                'F-statistic': float(anova_table.loc['C(Group)', 'F']),
                'p-value': float(anova_table.loc['C(Group)', 'PR(>F)']),
                'Partial_Eta_Sq': float(eta_sq),
                'n': len(wide_df),
            })
        except Exception as e:
            print(f"Skipping {metabolite}: {type(e).__name__}: {e}")
            continue

    if not rows:
        st.info("No ANCOVA results could be computed.")
        return

    results_df = pd.DataFrame(rows).sort_values('p-value')

    st.subheader('ANCOVA Model Summary (Baseline-Adjusted)')
    st.dataframe(results_df, use_container_width=True, hide_index=True)


# =====================================================================
# VIEW 3: Post-hoc pairwise contrasts
# =====================================================================
def render_posthoc_table(post_hoc):
    if post_hoc is None or post_hoc.empty:
        st.info("No post-hoc results available.")
        return

    df = post_hoc.copy()

    # Normalize column names in case the Excel uses different casing
    col_map = {}
    for c in df.columns:
        cl = c.strip().lower()
        if cl in ('p_value', 'p-value', 'pval'):
            col_map[c] = 'p_value'
        elif cl in ('p_adjusted', 'p-adjusted', 'padj', 'fdr', 'p_adj'):
            col_map[c] = 'p_adjusted'
    df = df.rename(columns=col_map)

    # Round numerics
    for col in ['Mean_Difference', 'SE_Difference', 't_statistic', 'df']:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors='coerce').round(3)

    for col in ['p_value', 'p_adjusted']:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors='coerce').round(4)

    # Search box
    col1, col2 = st.columns([3, 1])
    with col1:
        search_query = st.text_input(
            '🔍 Search Metabolite / Group:',
            '',
            key='posthoc_search',
        ).strip()
    with col2:
        st.metric('Total comparisons', len(df))

    if search_query:
        mask = (
            df.apply(lambda r: r.astype(str).str.contains(search_query, case=False, na=False).any(), axis=1)
        )
        df = df[mask]

    st.subheader('Post-Hoc Pairwise Contrasts (ANCOVA)')
    st.dataframe(df.sort_values(by='p_value') if 'p_value' in df.columns else df,
                 use_container_width=True, hide_index=True)


# =====================================================================
# MAIN RENDERER
# =====================================================================
def render_figure2():
    long_df, post_hoc = load_results()

    selected_view = st.selectbox(
        'Select Section View:',
        [
            '🔥 Baseline-Adjusted EMMs Heatmap',
            '📄 ANCOVA Model Summary Table',
            '🔍 Post-Hoc Pairwise Contrasts',
        ],
    )

    st.markdown('---')

    if selected_view == '🔥 Baseline-Adjusted EMMs Heatmap':
        render_emm_heatmap(long_df)

    elif selected_view == '📄 ANCOVA Model Summary Table':
        render_ancova_table(long_df)

    elif selected_view == '🔍 Post-Hoc Pairwise Contrasts':
        render_posthoc_table(post_hoc)
