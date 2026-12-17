import io
import os
import sys
import uuid

# Ensure current working directory is explicitly on sys.path for cloud deployment
current_dir = os.path.dirname(os.path.abspath(__file__))
if current_dir not in sys.path:
    sys.path.append(current_dir)

import openpyxl
import pandas as pd
import streamlit as st
#from figures.figure1 import load_fig1_results, render_figure1
#from figures.figure2 import load_fig2_results, render_figure2
#from figures.figure3 import load_fig3_results, render_figure3
#from figures.figure4 import load_fig4_results, render_figure4
#from figures.figure5 import load_fig5_results, render_figure5
#from figures.figure6 import load_fig6_results, render_figure6
#from utils import render_searchable_table

# --- 1. STREAMLIT PAGE CONFIGURATION (WIDE & OPEN) ---
st.set_page_config(
    page_title="CWIPET Rest Study Dashboard",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

st.markdown(
    """
    <style>
    /* Force top-alignment and scale radio buttons for high visibility */
    .stRadio div[role="radiogroup"] {
        gap: 10px;
    }
    .stRadio div[role="radiogroup"] label {
        align-items: flex-start !important;
        cursor: pointer;
    }
    .stRadio div[role="radiogroup"] label div:first-child {
        margin-top: 3px;
    }
    /* Scale up the radio inputs to make them larger and easier to click */
    .stRadio div[role="radiogroup"] input[type="radio"] {
        transform: scale(1.0);
        accent-color: #1f77b4;
        margin-right: 6px;
    }
    </style>
    """,
    unsafe_allow_html=True,
)

st.markdown(
    """
<style>
    .block-container {
        padding-top: 1.5rem;
        padding-bottom: 2rem;
        max-width: 98%;
    }
    h1 {
        font-size: 1.8rem !important;
        margin-bottom: 0px !important;
    }
    p {
        font-size: 0.95rem;
    }
    .stDownloadButton button {
        background-color: #28a745 !important;
        color: white !important;
        font-weight: bold;
        width: 100%;
    }
</style>
""",
    unsafe_allow_html=True,
)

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
        "Figure 4: Body temperatures responses to different degrees of CWI",
        "Figure 5: Metabolite response to CWI given bodymetrics",
        "Figure 6: Cytokine response to CWI given bodymetrics and bodytemperatures",
    ],
    index=0,
)

st.sidebar.markdown("---")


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
