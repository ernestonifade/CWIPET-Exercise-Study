import os
import streamlit as st
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

# --- MATPLOTLIB GLOBAL TYPOGRAPHY SETTINGS ---
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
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


@st.cache_data
def load_fig4_results():
    results_dir = 'results'

    def safe_read(filename):
        path = os.path.join(results_dir, filename)
        if os.path.exists(path):
            return pd.read_excel(path)
        return pd.DataFrame()

    data = {
        'post_exercise':  safe_read('fig4_cytokine_metabolite_delta_windows_partial_corr1.xlsx'),
        'post_immersion': safe_read('fig4_cytokine_metabolite_delta_windows_partial_corr.xlsx'),
        'baseline_cm': safe_read('exercise_corr_cm.xlsx'),
        'baseline_cm_temp': safe_read('exercise_corr_temp_cm.xlsx'),
        'baseline_cm_metrics': safe_read('exercise_corr_metrics_cm.xlsx'),
    }
    return data


def render_clustermap(df_source, title_text, xlabel, ylabel):
    if df_source.empty:
        st.warning("⚠️ No data available for this integration view.")
        return

    filtered = df_source[(df_source['p_val'] < 0.05) & (df_source['r'].abs() > 0.5)].copy()
    if filtered.empty:
        st.info("ℹ️ No feature pairs met the strict filtering criteria (FDR < 0.05 & |r| > 0.5).")
        return

    # pick a single window to avoid duplicate (A, B) pairs
    if 'TimeWindow' in filtered.columns and filtered['TimeWindow'].nunique() > 1:
        filtered = filtered[filtered['TimeWindow'] == filtered['TimeWindow'].iloc[0]]

    df_heatmap = filtered.pivot_table(index='Variable_A', columns='Variable_B', values='r').fillna(0.0)
    p_adj_pivot = filtered.pivot_table(index='Variable_A', columns='Variable_B', values='p_val').fillna(1.0)

    if df_heatmap.shape[0] < 2 or df_heatmap.shape[1] < 2:
        st.warning("⚠️ Insufficient clustered dimensions after applying filters.")
        return

    g = sns.clustermap(
        df_heatmap,
        cmap="RdBu_r",
        vmin=-1, vmax=1,
        linewidths=0.75,
        edgecolor="white",
        cbar_kws={"label": "Partial Correlation (r)", "orientation": "horizontal"},
        cbar=True,
        figsize=(6.5, 4),
        dendrogram_ratio=0.08,
        tree_kws={"linewidths": 1.5, "colors": "#424242"}
    )

    plt.setp(g.ax_heatmap.get_xticklabels(), rotation=45, ha="right")
    plt.setp(g.ax_heatmap.get_yticklabels(), rotation=0)

    g.ax_heatmap.xaxis.label.set_text(xlabel)
    g.ax_heatmap.xaxis.label.set_position((0.5, -0.1))
    g.ax_heatmap.yaxis.label.set_text(ylabel)

    g.ax_cbar.set_position([0.008, -0.02, 0.5, 0.03])
    plt.setp(g.ax_cbar.xaxis.label, fontsize=8, fontweight='bold')
    g.ax_cbar.tick_params(axis='x', labelsize=7)
    g.ax_cbar.xaxis.set_major_formatter(mticker.FormatStrFormatter('%.1f'))

    g.fig.suptitle(title_text, weight="bold", x=0.30, y=1.03)

    try:
        row_labels_ordered = [label.get_text() for label in g.ax_heatmap.get_yticklabels()]
        col_labels_ordered = [label.get_text() for label in g.ax_heatmap.get_xticklabels()]
        reordered_p_adj = p_adj_pivot.loc[row_labels_ordered, col_labels_ordered]

        for i in range(reordered_p_adj.shape[0]):
            for j in range(reordered_p_adj.shape[1]):
                p_val = reordered_p_adj.iloc[i, j]
                ann = ''
                if p_val < 0.001: ann = '***'
                elif p_val < 0.01: ann = '**'
                elif p_val < 0.05: ann = '*'
                if ann:
                    g.ax_heatmap.text(j + 0.5, i + 0.5, ann, ha='center', va='center', color='black', fontsize=7)
    except Exception:
        pass

    st.pyplot(g.fig)
    plt.close(g.fig)


def render_searchable_table(df_input, title_prefix, key_suffix=""):
    st.subheader(f"{title_prefix} - Partial Correlation Table")
    if df_input.empty:
        st.info("No records loaded.")
        return

    filtered_df = df_input[df_input['p_val'] < 0.05].copy()

    key = f"search_{title_prefix}_{key_suffix}".replace(" ", "_")

    col1, col2 = st.columns([3, 1])
    with col1:
        search_query = st.text_input(
            f"🔍 Search {title_prefix} Features:", "",
            key=key,
        )
    with col2:
        st.metric("Significant Pairs (p < 0.05)", len(filtered_df))

    if search_query:
        mask = (
            filtered_df['Variable_A'].str.contains(search_query, case=False, na=False)
            | filtered_df['Variable_B'].str.contains(search_query, case=False, na=False)
        )
        filtered_df = filtered_df[mask]

    display_cols = [
        c for c in ['Variable_A', 'Variable_B', 'n', 'df', 'r',
                   'CI_95%', 'p_val', 'p_adj', 'is_significant']
        if c in filtered_df.columns
    ]

    st.dataframe(
        filtered_df[display_cols].sort_values(by='p_val'),
        use_container_width=True,
        hide_index=True,
    )

def render_figure4():
    st.title("🧬 Figure 4: Multi-Modal Integration Dashboard")
    st.markdown(
        "Explore integrated cross-sectional partial correlations and longitudinal "
        "repeated-measures dynamics across **metabolite and cytokine** layers."
    )

    data = load_fig4_results()

    tab1, tab2, tab3, tab4, tab5, tab6, tab7 = st.tabs([
        "1️⃣ Metabolite vs Cytokine (Post-exercise Heatmap)",
        "2️⃣ Metabolite vs Cytokine (Post-immersion Heatmap)",
        "3️⃣ Post-exercise (Partial Correlation Table)",
        "4️⃣ Post-immersion (Partial Correlation Table)",
        "5️⃣ Baseline (Cytokine vs Metabolite Correlation Table)",
        "6️⃣ Baseline (Cytokine-Metabolite vs Body Temp Correlation Table)",
        "7️⃣ Baseline (Cytokine-Metabolite vs Body Metrics Correlation Table)",
    ])

    with tab1:
        render_clustermap(
            data['post_exercise'],
            'Partial Correlation: Metabolites vs. Cytokines',
            'Cytokines',
            'Metabolites',
        )

    with tab2:
        render_clustermap(
            data['post_immersion'],
            'Partial Correlation: Metabolites vs. Cytokines',
            'Cytokines',
            'Metabolites',
        )

    with tab3:
        render_searchable_table(data['post_exercise'], "Metabolites vs. Cytokines", key_suffix="post_exercise")

    with tab4:
        render_searchable_table(data['post_immersion'], "Metabolites vs. Cytokines", key_suffix="post_immersion")

    with tab5:
        render_searchable_table(data['baseline_cm'], "Metabolites vs. Cytokines", key_suffix="baseline_cm")

    with tab6:
        render_searchable_table(data['baseline_cm_temp'], "Metabolites-Cytokines vs. Body temp", key_suffix="baseline_cm_temp")

    with tab7:
        render_searchable_table(data['baseline_cm_metrics'], "Metabolites-Cytokines vs. Body metrics", key_suffix="baseline_cm_metrics")
