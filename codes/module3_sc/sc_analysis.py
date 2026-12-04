#!/groups/gli9/canine_visium_ht/py37_new_linux_env/bin/python3.7

import os,sys
import pandas as pd
import numpy as np
import scanpy as sc
import anndata as ad
from scipy.sparse import csr_matrix


# GSM4594095, OD0.4-OD3.2
df = pd.read_csv('./GSE151940_RAW/GSM4594095_mRNA_M14_200.csv',sep=',',header=None)
gene = pd.read_csv('./GSE151940_RAW/GSM4594095_mRNA_M14_gene_names.csv',sep=',',header=None,index_col=0)
gene = [item.split('_BSUBT')[0] for item in gene.index]
df.columns = gene
cell = ['cell_{}'.format(i+1) for i in range(df.shape[0])]
df.index = cell
adata = ad.AnnData(X=csr_matrix(df.values),obs=pd.DataFrame(index=df.index),var=pd.DataFrame(index=df.columns))
anno = pd.read_csv('./GSE151940_RAW/GSM4594095_mRNA_M14_ODannotation.csv',sep=',',header=None,index_col=0)
mapping = {'cell_{}'.format(i+1):item for i,item in enumerate(anno.index)}
adata.obs['OD_annotation'] = adata.obs.index.map(mapping)
adata.write('GSM4594095.h5ad')

# GSM4594096, OD6.0
df = pd.read_csv('./GSE151940_RAW/GSM4594096_mRNA_M15_200.csv',sep=',',header=None)
gene = pd.read_csv('./GSE151940_RAW/GSM4594096_mRNA_M15_gene_names.csv',sep=',',header=None,index_col=0)
gene = [item.split('_BSUBT')[0] for item in gene.index]
df.columns = gene
cell = ['cell_{}'.format(i+1) for i in range(df.shape[0])]
df.index = cell
adata = ad.AnnData(X=csr_matrix(df.values),obs=pd.DataFrame(index=df.index),var=pd.DataFrame(index=df.columns))
anno = pd.read_csv('./GSE151940_RAW/GSM4594096_mRNA_M15_ODannotation.csv',sep=',',header=None,index_col=0)
mapping = {'cell_{}'.format(i+1):item for i,item in enumerate(anno.index)}
adata.obs['OD_annotation'] = adata.obs.index.map(mapping)
adata.write('GSM4594096.h5ad')


