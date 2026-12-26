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
# from figures.fig2 import load_fig2_results, render_figure2
from figures.figure3 import load_fig3_results, render_figure3
from figures.figure4 import load_fig4_results, render_figure4
# from figures.fig5 import load_fig5_results, render_figure5
from figures.figure6 import load_fig6_results, render_figure6


# --- 1. PAGE CONFIG ---
st.set_page_config(
    page_title="CWIPET Rest Study Dashboard",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

# ... (keep your existing CSS blocks exactly as they are) ...

st.title("🧬 Cold-Water Immersion Rest Study")
st.caption("Interactive Manuscript Dashboard & Statistical Summary")
st.markdown("---")


# --- 2. SIDEBAR NAVIGATION ---
st.sidebar.header("📌 Navigation")
selected_figure = st.sidebar.radio(
    "Select Figure:",
    [
        "Figure 1: Metabolite and Cytokine responses to different degrees of CWI",
        "Figure 2: Metabolite and Cytokine correlations in response to CWI",
        "Figure 3: Pathway enrichment correlating cytokines and metabolites",
        "Figure 4: Metabolite and Cytokine Correlations",
        "Figure 5: Metabolite response to CWI given bodymetrics",
        "Figure 6: Cytokine response to CWI given bodymetrics and bodytemperatures",
    ],
    index=0,
)

st.sidebar.markdown("---")


# --- 3. RENDER THE SELECTED FIGURE ---
if selected_figure.startswith("Figure 1"):
    render_figure1()

elif selected_figure.startswith("Figure 2"):
    pass  # render_figure2() when ready

elif selected_figure.startswith("Figure 3"):
    render_figure3()  # render_figure3() when ready

elif selected_figure.startswith("Figure 4"):
    render_figure4()  # render_figure4() when ready

elif selected_figure.startswith("Figure 5"):
    pass  # render_figure5() when ready

elif selected_figure.startswith("Figure 6"):
    render_figure6()  # render_figure6() when ready


# --- 4. EXPORT HELPER (keep as-is) ---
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
