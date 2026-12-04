#!/groups/gli9/course_bios40132/GSE208533/pyDESeq2_env/bin/python3.10

import os,sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats


mpl.rcParams['pdf.fonttype'] = 42
mpl.rcParams['ps.fonttype'] = 42
mpl.rcParams['font.family'] = 'Arial'

mapping = {
    'control.rep1':'SRR18486159',
    'control.rep2':'SRR18486158',
    'control.rep3':'SRR18486169',
    'KO.rep1':'SRR18486168',
    'KO.rep2':'SRR18486167',
    'KO.rep3':'SRR18486166'
}

counts_df = pd.read_csv('final_featureCounts.txt',sep='\t',index_col=0).T
metadata = pd.DataFrame(index=list(mapping.values()),data={'condition':[item.split('.')[0] for item in mapping.keys()]})
genes_to_keep = counts_df.columns[counts_df.sum(axis=0) >= 10]
counts_df = counts_df[genes_to_keep]

inference = DefaultInference()
dds = DeseqDataSet(
    counts=counts_df,
    metadata=metadata,
    design="~condition",
    refit_cooks=True,
    inference=inference,
    n_cpus=8
)

# '''
# AnnData object with n_obs × n_vars = 6 × 22868
#     obs: 'condition'
#     obsm: 'design_matrix'
# '''

dds.deseq2()
# dds.obs.to_csv('obs.txt',sep='\t')
# dds.var.to_csv('var.txt',sep='\t')
# normed_counts = pd.DataFrame(data=np.log2(dds.layers['normed_counts']+1),index=dds.obs_names,columns=dds.var_names)
ds = DeseqStats(dds,contrast=['condition','KO','control'],inference=inference)
ds.summary()
df = ds.results_df
df['ensg'] = [item.split('.')[0] for item in df.index]
df['duplicated'] = df.duplicated(subset='ensg')
gp = pd.read_csv('gProfiler_hsapiens_2026-10-08_19-43-25.csv',sep=',',index_col=0)['name'].to_dict()
df['gene_symbol'] = df['ensg'].map(gp).fillna(value='unknown_gene')
df.to_csv('DEG.txt',sep='\t')
# ds.plot_MA(s=20)
# plt.savefig('ma_plot.pdf',bbox_inches='tight')
# plt.close()
# ds.lfc_shrink(coeff="condition[T.control]")
# ds.results_df.to_csv('DEG_shrunk.txt',sep='\t')

# gene symbol
df = pd.read_csv('DEG.txt',sep='\t',index_col=0)
from adjustText import adjust_text
from matplotlib.patches import ArrowStyle
genes_to_highlight = ['ACE2','TMPRSS2','DPP4','TMPRSS4','NRP1']
up_cutoff = 1
down_cutoff = -1
xlims = None
ylims = None
outdir = '.'
df = df.loc[:,['log2FoldChange','padj','gene_symbol']]
df['minus_log10_adjp'] = np.negative(np.log10(df['padj'].values))
df.drop_duplicates(subset=['gene_symbol'],inplace=True)
problematics = list(set(genes_to_highlight).difference(set(df['gene_symbol'].values)))
print('{} are not in DEG results'.format(problematics))
node_x = []
node_y = []
node_text = []
node_color = []
for row in df.itertuples():
    node_x.append(float(row.log2FoldChange))
    node_y.append(float(row.minus_log10_adjp))
    node_text.append(row.gene_symbol)
    if float(row.log2FoldChange) > up_cutoff:
        node_color.append('#F22727')
    elif float(row.log2FoldChange) < down_cutoff:
        node_color.append('#41D2F2')
    else:
        node_color.append('#CFCFD0')
fig,ax = plt.subplots()
ax.scatter(node_x,node_y,s=2,c=node_color)  
ax.spines['left'].set_position('zero')
ax.spines['right'].set_visible(False)
ax.spines['top'].set_visible(False)
ax.set_xlabel('logfold')
ax.set_ylabel('-log10(adjp)')
ax.axhline(y=1.301,color='k',linestyle='--',linewidth=0.5)
if xlims is not None:
    ax.set_xlim(xlims)
if ylims is not None:
    ax.set_ylim(ylims)
geneset = set(genes_to_highlight)
texts = [ax.text(node_x[i],node_y[i],node_text[i],ha='center',va='center',fontsize=5) for i in range(len(node_text)) if node_text[i] in geneset]
adjust_text(texts,arrowprops=dict(arrowstyle='->',color='k'))
plt.savefig('volcano_plot_DEG_static.pdf',bbox_inches='tight')
plt.close()


