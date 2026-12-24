# utils/data_io.py
import io
import pandas as pd
import requests
import streamlit as st

GITHUB_RAW = "https://github.com/ernestonifade/CWIPET-Exercise-Study/main/results/"

@st.cache_data
def load_csv(name: str) -> pd.DataFrame:
    r = requests.get(GITHUB_RAW + name)
    r.raise_for_status()
    return pd.read_csv(io.StringIO(r.text))

@st.cache_data
def load_excel(name: str) -> pd.DataFrame:
    r = requests.get(GITHUB_RAW + name)
    r.raise_for_status()
    return pd.read_excel(io.BytesIO(r.content))
