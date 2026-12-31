import io
import os
import sys
import uuid

current_dir = os.path.dirname(os.path.abspath(__file__))
if current_dir not in sys.path:
    sys.path.append(current_dir)

import openpyxl
import pandas as pd
import streamlit as st

# --- Figure imports (uncommented as you add them) ---
from figures.figure1 import load_results, render_figure1
from figures.figure2 import load_fig2_results, render_figure2
from figures.figure3 import load_fig3_results, render_figure3
from figures.figure4 import load_fig4_results, render_figure4
from figures.figure5 import load_fig5_results, render_figure5
from figures.figure6 import load_fig6_results, render_figure6


# --- 1. PAGE CONFIG ---
st.set_page_config(
    page_title="CWIPET Exercise Study Dashboard",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

# ... (keep your existing CSS blocks exactly as they are) ...

st.title("🧬 Cold-Water Immersion Exercise Study")
st.caption("Interactive Manuscript Dashboard & Statistical Summary")
st.markdown("---")


# --- 2. SIDEBAR NAVIGATION ---
st.sidebar.header("📌 Navigation")
selected_figure = st.sidebar.radio(
    "Select Figure:",
    [
        "Figure 1: Metabolite/Cytokine Alteration Post-exercise",
        "Figure 2: Metabolite/Cytokine Alteration Post-immersion",
        "Figure 3: Post-immersion PCA Analysis",
        "Figure 4: Metabolite/Cytokine Correlations",
        "Figure 5: Changes in Bodytemperatures",
        "Figure 6: Influence of Bodymetrics and Bodytemperatures",
    ],
    index=0,
)

st.sidebar.markdown("---")


# --- 3. RENDER THE SELECTED FIGURE ---
if selected_figure.startswith("Figure 1"):
    render_figure1()

elif selected_figure.startswith("Figure 2"):
    render_figure2()
    
elif selected_figure.startswith("Figure 3"):
    render_figure3()  # render_figure3() when ready

elif selected_figure.startswith("Figure 4"):
    render_figure4()  # render_figure4() when ready

elif selected_figure.startswith("Figure 5"):
    render_figure5() # render_figure5() when ready

elif selected_figure.startswith("Figure 6"):
    render_figure6()  # render_figure6() when ready

# --- 4. ONE-CLICK INSTANT EXPORT HANDLER ---
st.sidebar.header("📥 Export Statistical Reports")

if selected_figure == "Figure 1: Metabolite/Cytokine Alteration Post-exercise":
    ancova_df, posthoc_df, long_df, fig1_long_df = load_fig1_results()
    out_name = "Figure1_EV_Full_Stats_Report.xlsx"
    export_sheets_to_excel(
        out_name,
        {
            "RM_ANCOVA_Stats": ancova_df,
            "PostHoc_Contrasts": posthoc_df,
            "Raw_Data": long_df,
        },
    )

    with open(out_name, "rb") as f:
        st.sidebar.download_button(
            label="📥 Download Figure 1 Report (.xlsx)",
            data=f,
            file_name=out_name,
            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
            key=f"dl_fig1_{uuid.uuid4()}",
        )

elif selected_figure == "Figure 2: Metabolite/Cytokine Alteration Post-immersion":
    data = load_fig2_results()
    out_name = "Figure2_Metabolite_Cytokine_Corr_Report.xlsx"
    export_sheets_to_excel(
        out_name,
        {
            "Cyto_Metabolite_RM_Corr": data.get("cyto_rm"),
            "Cyto_Metabolite_Baseline": data.get("cyto_baseline"),
            "Cyto_Metabolite_Delta_Windows": data.get("cyto_delta"),
        },
    )

    with open(out_name, "rb") as f:
        st.sidebar.download_button(
            label="📥 Download Figure 2 Report (.xlsx)",
            data=f,
            file_name=out_name,
            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
            key=f"dl_fig2_{uuid.uuid4()}",
        )

elif selected_figure == "Figure 3: Post-immersion PCA Analysis":

    def find_pathway_file(candidates):
        for path in candidates:
            if os.path.exists(path):
                return path
        return None

    out_name = "Pathway enrichment correlating cytokines and metabolites.xlsx"
    prot_path = find_pathway_file([
        "data/enrichment_results_for_correlating_metabolites.csv",
        "../data/enrichment_results_for_correlating_metabolites.csv",
        "enrichment_results_for_correlating_metabolites.csv",
    ])
    cyt_path = find_pathway_file([
        "data/enrichment_results_for_correlating_cytokines.csv",
        "../data/enrichment_results_for_correlating_cytokines.csv",
        "enrichment_results_for_correlating_cytokines.csv",
    ])

    sheets_data = {}
    if prot_path and os.path.exists(prot_path):
        df_prot = pd.read_csv(prot_path)
        if not df_prot.empty:
            sheets_data["Metabolite_Pathways"] = df_prot

    if cyt_path and os.path.exists(cyt_path):
        df_cyt = pd.read_csv(cyt_path)
        if not df_cyt.empty:
            sheets_data["Cytokine_Pathways"] = df_cyt

    export_sheets_to_excel(out_name, sheets_data)

    with open(out_name, "rb") as f:
        st.sidebar.download_button(
            label="📥 Download Figure 3 Report (.xlsx)",
            data=f,
            file_name=out_name,
            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
            key=f"dl_fig3_{uuid.uuid4()}",
        )

elif selected_figure == "Figure 4: Metabolite/Cytokine Correlations":
    ancova_df, posthoc_df, long_df, fig4_long_df = load_fig4_results()
    out_name = "Figure4_Full_Stats_Report.xlsx"
    export_sheets_to_excel(
        out_name,
        {
            "RM_ANCOVA_Stats": ancova_df,
            "PostHoc_Contrasts": posthoc_df,
            "Raw_Data": long_df,
        },
    )

    with open(out_name, "rb") as f:
        st.sidebar.download_button(
            label="📥 Download Figure 4 Report (.xlsx)",
            data=f,
            file_name=out_name,
            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
            key=f"dl_fig4_{uuid.uuid4()}",
        )

elif selected_figure == "Figure 5: Changes in Bodytemperatures":
    data = load_fig5_results()
    out_name = "Figure5_Metabolite response to CWI given bodymetrics_Report.xlsx"
    export_sheets_to_excel(
        out_name,
        {
            "Metabolite response to CWI given bodymetrics": data.get(
                "Bodymetric_Met"
            ),
            "Metabolite response to CWI given bodytemp": data.get(
                "Bodytemp_Met"
            ),
        },
    )

    with open(out_name, "rb") as f:
        st.sidebar.download_button(
            label="📥 Download Figure 5 Report (.xlsx)",
            data=f,
            file_name=out_name,
            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
            key=f"dl_fig5_{uuid.uuid4()}",
        )

elif selected_figure == "Figure 6: Influence of Bodymetrics and Bodytemperatures":
    data = load_fig6_results()
    out_name = "Figure6_Cytokine response to CWI given bodymetrics and body temp_Report.xlsx"
    export_sheets_to_excel(
        out_name,
        {
            "Cytokine response to CWI given bodymetrics": data.get(
                "Bodymetric_Cyt"
            ),
            "Cytokine response to CWI given bodytemp": data.get("Bodytemp_Cyt"),
        },
    )

    with open(out_name, "rb") as f:
        st.sidebar.download_button(
            label="📥 Download Figure 6 Report (.xlsx)",
            data=f,
            file_name=out_name,
            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
            key=f"dl_fig6_{uuid.uuid4()}",
        )


# --- COMPLETE REPOSITORY DOWNLOAD ---
st.sidebar.markdown("---")
st.sidebar.markdown("### 🗂️ Complete Study Repository")

zip_buffer = io.BytesIO()
data_folder = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")

if os.path.exists(data_folder):
    import zipfile

    with zipfile.ZipFile(zip_buffer, "w", zipfile.ZIP_DEFLATED) as zip_file:
        for root, dirs, files in os.walk(data_folder):
            for file in files:
                if file.lower().endswith(
                    (".xlsx", ".xls", ".csv", ".txt", ".gmt", ".gmx")
                ):
                    file_path = os.path.join(root, file)
                    arcname = os.path.relpath(file_path, data_folder)
                    zip_file.write(file_path, arcname=arcname)

    zip_buffer.seek(0)

    st.sidebar.download_button(
        label="📥 Download All Raw Datasets & GMTs (.zip)",
        data=zip_buffer,
        file_name="CWIPET_Rest_Study_Complete_Data.zip",
        mime="application/zip",
        key=f"dl_all_repo_data_{uuid.uuid4()}",
    )
