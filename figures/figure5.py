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
    long_df  = load_data_excel('ancova_data_temp.xlsx')
    ancova = load_result_excel('ancova_temp_results.xlsx')
    post_hoc = load_result_excel('ancova_temp_posthoc_results.xlsx')
    wilcox_df  = load_data_excel('temp_data.xlsx')
    return long_df, ancova, post_hoc, wilcox_df 


load_fig5_results = load_results


# =====================================================================
# HELPERS — ANCOVA omnibus (used by the volcano & the summary table)
# =====================================================================
TARGET_METABOLITES = [
    'Core Temp (°C)',
    'Mean Body Temp (°C)',
    'Mean Skin Temp (°C)',
    '1cm Muscle Temp (°C)',
    '2cm Muscle Temp (°C)',
    '3cm Muscle Temp (°C)',
]


def _fit_ancova_per_metabolite(long_df, metabolites=TARGET_METABOLITES):
    """Return (results_df, emm_dict, p_dict) from OLS-based ANCOVA."""
    rows = []
    emm_results = {}
    p_values_dict = {}

    for metabolite in metabolites:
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

            p_val = float(anova_table.loc['C(Group)', 'PR(>F)'])
            f_val = float(anova_table.loc['C(Group)', 'F'])
            ss_group = anova_table.loc['C(Group)', 'sum_sq']
            ss_resid = anova_table.loc['Residual', 'sum_sq']
            eta_sq = ss_group / (ss_group + ss_resid) if (ss_group + ss_resid) > 0 else np.nan

            p_values_dict[metabolite] = p_val

            eval_df = pd.DataFrame({
                'Group': wide_df['Group'].unique(),
                'Post_exercise': wide_df['Post_exercise'].mean(),
            })
            eval_df['ANCOVA_Adjusted_Post'] = model.predict(eval_df)
            emm_results[metabolite] = eval_df.set_index('Group')['ANCOVA_Adjusted_Post']

            rows.append({
                'Metabolite': metabolite,
                'F-statistic': f_val,
                'p-value': p_val,
                'Partial_Eta_Sq': eta_sq,
                'n': len(wide_df),
            })
        except Exception as e:
            print(f"Skipping {metabolite}: {type(e).__name__}: {e}")
            continue

    results_df = pd.DataFrame(rows) if rows else pd.DataFrame(
        columns=['Metabolite', 'F-statistic', 'p-value', 'Partial_Eta_Sq', 'n']
    )
    return results_df, emm_results, p_values_dict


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

    results_df, emm_results, p_values_dict = _fit_ancova_per_metabolite(long_df)

    if not emm_results:
        st.warning("No EMM results could be computed — check column names and group labels.")
        return

    emm_matrix = pd.DataFrame(emm_results).T

    desired_order = ['22C', 'Control', '8C']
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
# TEMPERATURE: Wilcoxon signed-rank + absolute-change heatmap
# =====================================================================
TARGET_TEMPS = [
    'Core Temp (°C)',
    'Mean Body Temp (°C)',
    'Mean Skin Temp (°C)',
    '1cm Muscle Temp (°C)',
    '2cm Muscle Temp (°C)',
    '3cm Muscle Temp (°C)',
]


def _fit_wilcoxon_temp(long_df, metabolites=TARGET_TEMPS):
    from scipy.stats import wilcoxon
    rows = []
    p_dict = {}
    group_matrix = {}

    for metabolite in metabolites:
        metabolite_df = long_df[long_df['Metabolite'] == metabolite].copy()
        if metabolite_df.empty:
            continue

        wide_df = metabolite_df.pivot_table(
            index=['Subject_ID', 'Group'],
            columns='Time',
            values='Value',
        ).reset_index()
        wide_df = wide_df.rename(columns={
            'Baseline': 'Baseline',
            'Post-exercise': 'Post_exercise',
        })

        required = {'Baseline', 'Post_exercise'}
        if not required.issubset(wide_df.columns):
            continue

        wide_df = wide_df.dropna(subset=['Baseline', 'Post_exercise'])
        if len(wide_df) < 6:
            continue

        wide_df['Delta'] = wide_df['Post_exercise'] - wide_df['Baseline']
        delta_all = wide_df['Delta']

        try:
            stat, p_val = wilcoxon(delta_all, zero_method='wilcox', alternative='two-sided')
        except Exception as e:
            print(f"Wilcoxon failed for {metabolite}: {type(e).__name__}: {e}")
            continue

        p_dict[metabolite] = float(p_val)

        # Mean signed delta per group — for the heatmap columns
        grp_means = wide_df.groupby('Group')['Delta'].mean()
        group_matrix[metabolite] = grp_means

        rows.append({
            'Metabolite': metabolite,
            'n': len(delta_all),
            'Mean_Delta': float(delta_all.mean()),
            'Median_Delta': float(delta_all.median()),
            'Wilcoxon_stat': float(stat),
            'p-value': float(p_val),
        })

    results_df = (
        pd.DataFrame(rows)
        if rows
        else pd.DataFrame(columns=['Metabolite', 'n', 'Mean_Delta',
                                    'Median_Delta', 'Wilcoxon_stat', 'p-value'])
    )

    if group_matrix:
        delta_matrix = pd.DataFrame(group_matrix).T  # rows=metabolite, cols=Group
    else:
        delta_matrix = pd.DataFrame()

    return results_df, delta_matrix, p_dict


# =====================================================================
# VIEW: Absolute-temperature-change heatmap (Wilcoxon significance)
# =====================================================================
def render_temp_heatmap(wilcox_df):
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

    results_df, delta_matrix, p_dict = _fit_wilcoxon_temp(wilcox_df)

    if delta_matrix.empty:
        st.warning("No temperature results — check TARGET_TEMPS names and Time labels.")
        return

    # Order rows and columns as desired
    ordered_rows = [m for m in TARGET_TEMPS if m in delta_matrix.index]
    delta_matrix = delta_matrix.loc[ordered_rows]

    desired_cols = ['22°C', 'Control', '8°C']   # or whatever your labels are
    existing_cols = [g for g in desired_cols if g in delta_matrix.columns]
    if existing_cols:
        delta_matrix = delta_matrix[existing_cols]

    # Y-labels with p-values
    y_labels = []
    for met in delta_matrix.index:
        pval = p_dict.get(met, 1.0)
        p_str = 'p<0.001' if pval < 0.001 else f'p={pval:.3f}'
        y_labels.append(f"{met} ({p_str})")

    delta_matrix.index.name = None

    # Symmetric scale to match the reference (-3 to +3)
    max_abs = float(np.nanmax(np.abs(delta_matrix.values))) if delta_matrix.size else 1.0
    vmax = max(3.0, max_abs)   # reference cbar goes to at least 3

    fig, ax = plt.subplots(figsize=(4.5, 3.4))

    sns.heatmap(
        delta_matrix,
        annot=False,               # no annotations (matches reference)
        cmap="coolwarm",
        center=0,
        vmin=-vmax, vmax=vmax,
        linewidths=0.5,
        linecolor='white',
        cbar_kws={'label': 'ABS ΔTemperature °C'},
        ax=ax,
    )

    ax.set_yticklabels(y_labels, rotation=0, fontsize=7)
    ax.set_xticklabels([])         # hide column labels
    ax.set_xlabel('Unassigned Groups', fontsize=8, labelpad=5, fontweight='bold')
    ax.set_ylabel('')
    ax.set_title('Post-Exercise ΔTemp', fontsize=9, fontweight='bold', pad=8)

    plt.subplots_adjust(left=0.45, right=0.92, top=0.88, bottom=0.22)

    st.pyplot(fig)
    plt.close(fig)


# =====================================================================
# VIEW 3: ANCOVA summary table
# =====================================================================
def render_ancova_table(long_df):
    results_df, _, _ = _fit_ancova_per_metabolite(long_df)

    if results_df.empty:
        st.info("No ANCOVA results could be computed.")
        return

    results_df = results_df.sort_values('p-value')

    st.subheader('ANCOVA Model Summary (Baseline-Adjusted)')
    st.dataframe(results_df, use_container_width=True, hide_index=True)


# =====================================================================
# VIEW 4: Post-hoc pairwise contrasts
# =====================================================================
def render_posthoc_table(post_hoc):
    if post_hoc is None or post_hoc.empty:
        st.info("No post-hoc results available.")
        return

    df = post_hoc.copy()

    col_map = {}
    for c in df.columns:
        cl = c.strip().lower()
        if cl in ('p_value', 'p-value', 'pval'):
            col_map[c] = 'p_value'
        elif cl in ('p_adjusted', 'p-adjusted', 'padj', 'fdr', 'p_adj'):
            col_map[c] = 'p_adjusted'
    df = df.rename(columns=col_map)

    for col in ['Mean_Difference', 'SE_Difference', 't_statistic', 'df']:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors='coerce').round(3)

    for col in ['p_value', 'p_adjusted']:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors='coerce').round(4)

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
        df = df[df.apply(
            lambda r: r.astype(str).str.contains(search_query, case=False, na=False).any(),
            axis=1,
        )]

    st.subheader('Post-Hoc Pairwise Contrasts (ANCOVA)')
    st.dataframe(
        df.sort_values(by='p_value') if 'p_value' in df.columns else df,
        use_container_width=True, hide_index=True,
    )


# =====================================================================
# MAIN RENDERER
# =====================================================================
def render_figure5():
    long_df, ancova, post_hoc, wilcox_df = load_results()

    selected_view = st.selectbox(
        'Select Section View:',
        [   '🔥 Post-exercise Absolute Temperature change Heatmap',
            '🔥 Post-immersion Adjusted EMMs Heatmap',
            '📄 ANCOVA Model Summary Table',
            '🔍 Post-Hoc Pairwise Contrasts',
        ],
    )

    st.markdown('---')

    if selected_view == '🔥 Post-exercise Absolute Temperature change Heatmap':
        render_temp_heatmap(wilcox_df)

    elif selected_view == '🔥 Post-immersion Adjusted EMMs Heatmap':
        render_emm_heatmap(long_df)

    elif selected_view == '📄 ANCOVA Model Summary Table':
        render_ancova_table(long_df)

    elif selected_view == '🔍 Post-Hoc Pairwise Contrasts':
        render_posthoc_table(post_hoc)
