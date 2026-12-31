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

# Helper function to write DataFrames safely using openpyxl
def export_sheets_to_excel(filename, sheets_dict):
    wb = openpyxl.Workbook()
    default_sheet = wb.active
    wb.remove(default_sheet)

    for sheet_name, df in sheets_dict.items():
        if df is not None and not df.empty:
            ws = wb.create_sheet(title=sheet_name)
            ws.append(list(df.columns))
            for row in df.itertuples(index=False, name=None):
                ws.append(list(row))

    if len(wb.worksheets) == 0:
        ws = wb.create_sheet(title="Info")
        ws.append(["Note"])
        ws.append(["No data available"])

    wb.save(filename)

# --- 4. ONE-CLICK INSTANT EXPORT HANDLER ---
st.sidebar.header("📥 Export Statistical Reports")

if selected_figure == "Figure 1: Metabolite/Cytokine Alteration Post-exercise":
    long_df, wilcox_df = load_fig1_results()
    out_name = "Figure1_Full_Stats_Report.xlsx"
    export_sheets_to_excel(
        out_name,
        {
            "Post_exercise_wilcox_Stats": ancova_df,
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
    long_df, post_hoc, ancova = load_fig2_results()
    out_name = "Figure2_Full_Stats_Report.xlsx"
    export_sheets_to_excel(
        out_name,
        {   "Post_immersion_ancova_Stats": ancova,
            "Post_immersion_contrast_Stats": post_hoc,
            "Raw_Data": long_df,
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

    pca_scores_df, perm_df = load_fig3_results()
    out_name = "Figure3_Full_Stats_Report.xlsx"
    export_sheets_to_excel(
        out_name,
        {   "Post_immersion_PCA_Stats": pca_scores_df,
            "Post_immersion_PERMANOVA_Stats": perm_df,
        },
    )

    with open(out_name, "rb") as f:
        st.sidebar.download_button(
            label="📥 Download Figure 3 Report (.xlsx)",
            data=f,
            file_name=out_name,
            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
            key=f"dl_fig2_{uuid.uuid4()}",
        )

elif selected_figure == "Figure 4: Metabolite/Cytokine Correlations":
    data = load_fig4_results()
    out_name = "Figure4_Full_Stats_Report.xlsx"
    export_sheets_to_excel(
        out_name,
            { "Cyto_Metabolite_Corr_post_exercise": data.get('post_exercise'),                  
              "Cyto_Metabolite_Corr_post_immersion": data.get('post_immersion'),
              "Cyto_Metabolite_Corr_baseline": data.get('baseline_cm'),
              "Cyto_Metabolite_Temp_Corr_baseline": data.get('baseline_cm_temp'),
              "Cyto_Metabolite_Metric_Corr_baseline": data.get('baseline_cm_metrics'),
        },
    )

    with open(out_name, "rb") as f:
        st.sidebar.download_button(
            label="📥 Download Figure 4 Report (.xlsx)",
            data=f,
            file_name=out_name,
            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
            key=f"dl_fig2_{uuid.uuid4()}",
        )

elif selected_figure == "Figure 5: Changes in Bodytemperatures":
    data = load_fig5_results()
    out_name = "Figure5_Full_Stats_Report.xlsx"
    export_sheets_to_excel(
        out_name,
        { 
            "Post_exercise_wilcox_Stats": data.get("wilcox_df"),   
            "Post_immersion_ancova_Stats": data.get("ancova"),
            "Post_immersion_contrast_Stats": data.get("post_hoc"),
            "Raw_Data": data.get("long_df"),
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
    out_name = "Figure6_Full_Stats_Report.xlsx"
    export_sheets_to_excel(
        out_name,
        {
           "Cytokine_Metabolite response to CWI given bodymetrics": data.get(
                "Bodymetric_Met"
            ),
            "Cytokine_Metabolite response to CWI given bodytemp": data.get("Bodytemp_Met"),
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
        file_name="CWIPET_Exercise_Study_Complete_Data.zip",
        mime="application/zip",
        key=f"dl_all_repo_data_{uuid.uuid4()}",
    )
