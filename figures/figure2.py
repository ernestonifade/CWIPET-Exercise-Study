import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.api import anova_lm
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib as mpl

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
'figure.dpi': 200,   # for interactive display
'savefig.dpi': 600   # for publication output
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
    
    wide_df = metabolite_df.pivot_table(
        index=['Subject_ID', 'Group'], 
        columns='Time', 
        values='Value'
    ).reset_index()
    
    wide_df.columns = ['Subject_ID', 'Group', 'Post_exercise', 'Post_immersion']
    wide_df = wide_df.dropna()
    
    if len(wide_df) < 4:
        continue
    
    # Fit ANCOVA model
    model = smf.ols('Post_immersion ~ C(Group) + Post_exercise', data=wide_df).fit()
    
    # Extract Type II ANOVA F-test for the Group effect
    anova_table = anova_lm(model, typ=2)
    group_pval = anova_table.loc['C(Group)', 'PR(>F)']
    p_values_dict[metabolite] = group_pval
    
    # Predict EMMs
    eval_df = pd.DataFrame({
        'Group': wide_df['Group'].unique(),
        'Post_exercise': wide_df['Post_exercise'].mean()
    })
    eval_df['ANCOVA_Adjusted_Post'] = model.predict(eval_df)
    
    emm_results[metabolite] = eval_df.set_index('Group')['ANCOVA_Adjusted_Post']

# 1. Build the matrix FIRST
emm_matrix = pd.DataFrame(emm_results).T

# 2. Reorder columns SECOND
desired_order = ['22°C', 'Control', '8°C']
existing_order = [g for g in desired_order if g in emm_matrix.columns]
emm_matrix = emm_matrix[existing_order]

# Create formatted y-tick labels incorporating the p-value inline
y_labels = []
for met in emm_matrix.index:
    pval = p_values_dict.get(met, 1.0)
    if pval < 0.001:
        p_str = "p<0.001"
    else:
        p_str = f"p={pval:.3f}"
    y_labels.append(f"{met} ({p_str})")

# Enforce strict 3x3 square layout for panel integration
fig, ax = plt.subplots(figsize=(3.4, 3.2))

sns.heatmap(
    emm_matrix, 
    annot=True, 
    fmt=".1f",            # 1 decimal place to fit tight cells
    cmap="Blues_r", 
    #center=0,             
    #vmin=-6, vmax=6,       
    cbar=False,           # Turn off colorbar to save space in a small 3x3 panel
    linewidths=0.5,
    ax=ax
)

ax.set_yticklabels(y_labels, rotation=0, fontsize=7)
ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right', fontsize=7)

plt.title('Baseline-Adjusted EMMs', fontsize=9, fontweight='bold', pad=8)
plt.xlabel('CWI Groups', fontsize=8, labelpad=5, fontweight='bold')

plt.subplots_adjust(left=0.42, right=0.95, top=0.85, bottom=0.25)

save_path = r'C:/Users/onifa/Downloads/temp Post_immersion_group.svg'
plt.savefig(save_path, format='svg', bbox_inches='tight')

plt.show()
