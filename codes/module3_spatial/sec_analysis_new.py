#!/groups/gli9/canine_visium_ht/spatialdata_env/bin/python3.12

import os,sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
import scanpy as sc
import spatialdata as sd
import spatialdata_io as sdio
import spatialdata_plot

mpl.rcParams['pdf.fonttype'] = 42
mpl.rcParams['ps.fonttype'] = 42
mpl.rcParams['font.family'] = 'Arial'


# IO
'''
Images
    xarray.DataArray
        .values (dask.Array)
        .dims
        .coords (a dict keyed by dim name)
        .attrs (a dict)
Shapes
    geopandas.GeoDataFrame, only column is geometry with shapley.geometry.PolyGon
Tables
    AnnData
Points
    dask.DataFrames
Labels
    xarray.DataArray
'''

# sdata = sdio.visium_hd(path='/groups/gli9/canine_visium_ht/demo/outs',
#                        load_segmentations_only=True,
#                        load_nucleus_segmentations=True)

# sdata = sdio.visium_hd(path='/groups/gli9/canine_visium_ht/demo/outs',
#                        load_segmentations_only=False,
#                        load_nucleus_segmentations=False,
#                        annotate_table_by_labels=True)


