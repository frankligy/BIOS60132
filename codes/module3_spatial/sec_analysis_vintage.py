

# initiate an interactive session
# qrsh -q long -pe smp 1 -N test

# use the pre-installed python environment
# /groups/gli9/course_bios40132/spatial/py37_new_linux_env/bin/python3.7

# import libraries
import os,sys; import pandas as pd; import numpy as np; import scanpy as sc; import squidpy as sq; from sctriangulate import *; from sctriangulate.preprocessing import *; from sctriangulate.colors import *; from sctriangulate.spatial import *

# spot
int_dir = '/groups/gli9/course_bios40132/spatial/mouse_brain/binned_outputs/square_008um'
adata = read_spatial_data(mode_count='mtx',mode_spatial='visium',
                          mtx_folder='{}/filtered_feature_bc_matrix'.format(int_dir),
                          spatial_library_id='H1-JDQ83M6-A1',
                          spatial_folder='{}/spatial'.format(int_dir),
                          gene_is_index=True,
                          feature='features.tsv.gz',feature_col=1,
                          barcode='barcodes.tsv.gz',barcode_col='index',
                          matrix='matrix.mtx.gz')
print(adata)
adata.write('adata.h5ad')


# QC and run the scRNA recipe
adata = sc.read('adata.h5ad')
adata = adata[adata.obs['in_tissue']==1,:]
adata.var_names_make_unique()
sc.pp.subsample(adata,fraction=0.1)
adata.var['mt'] = adata.var_names.str.startswith('mt-') 
sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)
for key in ['n_genes_by_counts','total_counts','pct_counts_mt']:
    sc.pl.violin(adata,key,jitter=0.4)
    plt.savefig('qc_violin_{}.pdf'.format(key),bbox_inches='tight')
    plt.close()
sc.pl.scatter(adata,x='n_genes_by_counts',y='total_counts',color='pct_counts_mt'); plt.savefig('qc_scatter.pdf',bbox_inches='tight'); plt.close()
sc.pp.filter_cells(adata, min_genes=30); sc.pp.filter_cells(adata, min_counts=100); adata = adata[adata.obs.pct_counts_mt<20, :]
scanpy_recipe(adata,is_log=False,resolutions=[0.4],modality='rna',pca_n_comps=50,n_top_genes=3000)

# visualization
col = 'sctri_rna_leiden_0.4'
adata = sc.read('adata_after_scanpy_recipe_rna_0.4_umap_True.h5ad')
umap_dual_view_save(adata,cols=[col])
adata.obsm['X_umap_original'] = adata.obsm['X_umap'].copy(); adata.obsm['X_umap'] = adata.obsm['spatial'].copy(); umap_dual_view_save(adata,cols=[col])

# marker genes
sc.tl.rank_genes_groups(adata,groupby=col); de_gene = pd.DataFrame.from_records(adata.uns['rank_genes_groups']['names']); de_gene.to_csv('de_gene.txt',sep='\t',index=None)

cluster_to_celltype = {
    '0': 'Excitatory neurons',
    '1': 'Oligodendrocytes',
    '2': 'Vascular endothelial/mural cells',
    '3': 'Inhibitory interneurons',
    '4': 'Striatal spiny projection neurons',
    '5': 'Microglia',
    '6': 'Hemoglobin-high / blood-associated',
    '7': 'choroid plexus epithelium'
}
adata.obs['annotation'] = adata.obs[col].map(cluster_to_celltype)

markers = [
    "Slc17a7",  # excitatory neurons
    "Gad1",     # inhibitory neurons
    "Sst",      # SST inhibitory subtype
    "Ppp1r1b",  # striatal spiny projection neurons
    "Plp1",     # oligodendrocytes
    "Cldn5",    # endothelial cells
    "Rgs5",     # pericytes/mural cells
    "P2ry12",   # microglia
    "Hba-a1",   # erythrocytes/blood-associated
    "Ttr",      # choroid plexus epithelium
]
sq.pl.spatial_scatter(adata,color=['annotation']+markers,size=4,img_alpha=0.1,cmap=bg_greyed_cmap('viridis'),vmin=1e-5); plt.savefig('annotation_spatial.png',bbox_inches='tight'); plt.close()



# spatial analysis
sq.gr.spatial_neighbors(adata,coord_type='generic')
sq.gr.nhood_enrichment(adata, cluster_key="annotation")
sq.pl.nhood_enrichment(adata, cluster_key="annotation"); plt.savefig('spatial_enrichment.pdf',bbox_inches='tight'); plt.close()

sq.gr.spatial_autocorr(adata,mode="moran",genes=markers,n_perms=100,n_jobs=1)
adata.uns['moranI'].to_csv('spatial_gene.txt',sep='\t')

sq.gr.ripley(adata,cluster_key='annotation',mode='L')
df = adata.uns['{}_ripley_L'.format('annotation')]['L_stat']
df.to_csv('ripley_L.txt',sep='\t')
sq.pl.ripley(adata, cluster_key="annotation", mode='L'); plt.savefig('ripley_L.png',bbox_inches='tight'); plt.close()



