#!/groups/gli9/course_bios40132/GSE208533/pyDESeq2_env/bin/python3.10

import os,sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
import subprocess

mpl.rcParams['pdf.fonttype'] = 42
mpl.rcParams['ps.fonttype'] = 42
mpl.rcParams['font.family'] = 'Arial'

# gene count
samples = [
    'SRR18486159',
    'SRR18486158',
    'SRR18486169',
    'SRR18486168',
    'SRR18486167',
    'SRR18486166'
]

df_list = []
for s in samples:
    df = pd.read_csv(os.path.join('./star_output/{}_trimmed_ReadsPerGene.out.tab'.format(s)),sep='\t',skiprows=4,header=None)
    df.columns = ['gene','unstranded','forward','reverse']
    df.set_index(keys='gene',inplace=True)
    df_list.append(df['reverse'])
final = pd.concat(df_list,axis=1)
final.columns = samples
final.to_csv('final_star_gene_counts.txt',sep='\t')

# featureCount
df_list = []
for s in samples:
    df = pd.read_csv(os.path.join('./star_output/{}_trimmed_featureCounts.txt'.format(s)),sep='\t',skiprows=1)
    df.set_index(keys='Geneid',inplace=True)
    df_list.append(np.ceil(df.iloc[:,-1]))
final = pd.concat(df_list,axis=1)
final.columns = samples
final.to_csv('final_featureCounts.txt',sep='\t')

# alignment metrics
data = []
for s in samples:
    with open(os.path.join('./star_output/{}_trimmed_Log.final.out'.format(s)),'r') as f:
        dic = {}
        for line in f:
            line = line.rstrip('\n')
            if '|' in line:
                metric, value = line.rstrip().lstrip().split('|')
                metric, value = metric.rstrip().lstrip(), value.rstrip().lstrip()
                dic[metric] = value
        data.append(pd.Series(dic))
final = pd.concat(data,axis=1)
final.columns = samples
final = final.iloc[3:,:]
final.to_csv('star_alignment_metrics.txt',sep='\t')

# reported gene count
mapping = {
    'control.rep1':'SRR18486159',
    'control.rep2':'SRR18486158',
    'control.rep3':'SRR18486169',
    'KO.rep1':'SRR18486168',
    'KO.rep2':'SRR18486167',
    'KO.rep3':'SRR18486166'
}

old_dir = os.getcwd()
os.chdir('./GSE208533_RAW')
all_txt = subprocess.run("for f in *.csv; do echo $f; done",shell=True,stdout=subprocess.PIPE,universal_newlines=True).stdout.split('\n')[:-1]
os.chdir(old_dir)
columns = []
dfs = []
for txt in all_txt:
    df = pd.read_csv(os.path.join('./GSE208533_RAW/{}'.format(txt)),sep=',',index_col=0)
    dfs.append(df)
    columns.append(mapping[txt.split('.counts.csv')[0].split('_')[-1]])
final = pd.concat(dfs,axis=1)
final.columns = columns
final.to_csv('original_counts.txt',sep='\t')


# TPM
def count_to_tpm(count,ensg2length):
    value = count.values  # n_gene * n_sample
    gene_length = np.array([ensg2length[item] for item in count.index]).reshape(-1,1) / 1e3 # n_gene * 1 in kb
    rate = value / gene_length  # n_gene * n_sample
    tpm_values = rate / sum(rate) * 1e6  # n_gene * n_sample
    tpm = pd.DataFrame(index=count.index,columns=count.columns,data=tpm_values)
    return tpm

result = pd.read_csv('./star_output/SRR18486168_trimmed_featureCounts.txt',sep='\t',skiprows=1)
result.set_index(keys='Geneid',inplace=True)
ensg2length = result['Length'].to_dict()

count = pd.read_csv('final_featureCounts.txt',sep='\t',index_col=0)
tpm = count_to_tpm(count,ensg2length)
tpm.to_csv('final_tpm.txt',sep='\t')
tpm = pd.DataFrame(index=tpm.index,data=np.log2(tpm.values+1),columns=tpm.columns)
tpm.to_csv('final_tpm_log1.txt',sep='\t')

from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import matplotlib.patches as mpatches
tpm = pd.read_csv('final_tpm.txt',sep='\t',index_col=0)
data = tpm.T.values
scaler = StandardScaler()
data = scaler.fit_transform(data)
pca = PCA()
pca_data = pca.fit_transform(data)
color = []
rev_mapping = {v:k for k,v in mapping.items()}
annotations = []
for item in tpm.columns:
    item = rev_mapping[item]
    annotations.append(item)
    if 'control' in item:
        color.append('#1F77B4')
    else:
        color.append('#F0E442')
fig,ax = plt.subplots()
ax.scatter(x=pca_data[:,0],y=pca_data[:,1],c=color)
for xi,yi,label in zip(pca_data[:,0],pca_data[:,1],annotations):
    ax.text(xi,yi,label,ha='center',va='bottom')
ax.legend(handles=[mpatches.Patch(color=i) for i in ['#1F77B4','#F0E442']],labels=['control','KO'])
ax.set_xlabel('PC1 (Explained Variance: {}%)'.format(round(pca.explained_variance_ratio_[0]*100,2)))
ax.set_ylabel('PC2 (Explained Variance: {}%)'.format(round(pca.explained_variance_ratio_[1]*100,2)))
plt.savefig('pca_plot.pdf',bbox_inches='tight')
plt.close()

# heatmap
tpm = pd.read_csv('final_tpm.txt',sep='\t',index_col=0)
deg = pd.read_csv('DEG.txt',sep='\t',index_col=0)
deg = deg.loc[deg['gene_symbol']!='unknown_gene',:]
ensgv2id = deg['gene_symbol'].to_dict()
selected_ensg = deg.sort_values(by='padj').index[:200]
df = tpm.loc[selected_ensg,:]
mi_array = [df.columns,
            [rev_mapping[item].split('.')[0] for item in df.columns]]
mi = pd.MultiIndex.from_arrays(mi_array)
df.columns = mi
df.index.name = None
df.index = [ensgv2id[item] for item in df.index]
df.to_csv('heatmap.txt',sep='\t')

# GSEA
import gseapy as gp
# names = gp.get_library_name()
# with open('supported_libraries.txt','w') as f:
#     for name in names:
#         f.write('{}\n'.format(name))
dbs = ['KEGG_2021_Human','GO_Biological_Process_2023','GO_Cellular_Component_2023','GO_Molecular_Function_2023','CellMarker_2024','MSigDB_Computational','MSigDB_Hallmark_2020']
df = pd.read_csv('DEG.txt',sep='\t',index_col=0)
df = df.loc[df['gene_symbol']!='unknown_gene',:]
df = df.sort_values(by='stat',ascending=False)
df = pd.DataFrame({0:df['gene_symbol'].tolist(),1:df['stat'].values}).set_index(keys=0)
pre_res = gp.prerank(rnk=df, 
                     gene_sets=dbs,
                     permutation_num=100,
                     outdir='.',
                     min_size=5,
                     max_size=1000,
                     seed=6,
                     no_plot=True,
                     verbose=True)
final = pd.read_csv('gseapy.gene_set.prerank.report.csv',sep=',')
for db in dbs:
    final_sub = final.loc[final['Term'].str.startswith(db),:]
    final_sub.sort_values(by='NES',ascending=False,inplace=True)
    terms = final_sub['Term'].iloc[:3].tolist() + final_sub['Term'].iloc[-3:].tolist()
    pre_res.plot(terms=terms,show_ranking=True,ofname=os.path.join('plot_{}.pdf'.format(db)))