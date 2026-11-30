from pathlib import Path
import os
import gc
import json
import warnings

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import median_abs_deviation

import anndata as ad
import scanpy as sc
import matplotlib.pyplot as plt

#import cupy as cp
import torch

#import rapids_singlecell as rsc
import scvi


def integration_projection(adata_ref, INPUT_PATH, OUTPUT_PATH, INPUT_REGION, result_name,if_write_adata, if_write_meta, if_write_probs):
    
    adata_sc = sc.read_h5ad(INPUT_PATH)
    
    adata_sc.obs['sClass_Sample'] = 'single-cell'
    adata_ref.obs['sClass_Sample'] = 'spatial'

    adata_ref_copy = adata_ref[adata_ref.obs.division== INPUT_REGION].copy()
    adata_ref.layers["counts"] = adata_ref.X.copy()

    adata_ref_copy.layers["counts"] = adata_ref_copy.X.copy()
    sc.pp.normalize_total(adata_ref_copy, target_sum=1e4)
    sc.pp.log1p(adata_ref_copy)
        
        # Build a cell-neighbor graph and find clusters
    sc.pp.highly_variable_genes(adata_ref_copy, n_top_genes=3000, flavor="seurat")
    sc.pp.pca(adata_ref_copy, n_comps=30, mask_var="highly_variable")
    sc.pp.neighbors(adata_ref_copy, n_neighbors=15, n_pcs=30)
    sc.tl.leiden(adata_ref_copy, resolution=2, flavor="igraph", directed=False, key_added='clusters')
        
        # View and save the result
    sc.tl.umap(adata_ref_copy)
    sc.pl.umap(adata_ref_copy)


    adata_ref.obs['clusters'] = adata_ref.obs['division'].values
    adata_ref.obs['clusters'] = adata_ref.obs['clusters'].astype('str')
    adata_ref.obs.loc[adata_ref.obs['division'] == INPUT_REGION, 'clusters'] = adata_ref_copy.obs['clusters']



    genes = adata_ref.var_names.intersection(adata_sc.var_names)
    sp = adata_ref[:, genes].copy()
    singlec = adata_sc[:, genes].copy()
    
    # Keep only the metadata used for training. scRNA region labels are hidden.
    sp.obs = pd.DataFrame({
        "region_label": adata_ref.obs["clusters"].astype(str).to_numpy(),
        "structure": adata_ref.obs["structure"].astype(str).to_numpy(),
        "substructure": adata_ref.obs["substructure"].astype(str).to_numpy(),
        "sClass_Sample": adata_ref.obs["sClass_Sample"].astype(str).to_numpy()
    }, index=adata_ref.obs_names)
    
    singlec.obs = pd.DataFrame({
        "sClass_Sample":'single-cell',
        "region_label": "Unknown",
        "structure": "Unknown",
        "substructure": "Unknown",
    }, index=singlec.obs_names)


    joint = ad.concat(
    [sp, singlec],
    join="inner",
    keys=["spatial", "single-cell"],
    index_unique="-",
)


    scvi.settings.seed = 42
    scvi.model.SCVI.setup_anndata(joint, layer="counts", batch_key="sClass_Sample")
    scvi_model = scvi.model.SCVI(
        joint,
        n_latent=30,
        n_layers=2,
        n_hidden=128,
        dropout_rate=0.1,
        gene_likelihood="nb",
        dispersion="gene",
    )
    
    scvi_model.train(
        max_epochs=100,
        batch_size=256,
        early_stopping=True,
        check_val_every_n_epoch=1,
        early_stopping_warmup_epochs=50,
        plan_kwargs={
            "lr": 1e-3,
            "n_epochs_kl_warmup": 50,
        },
    )


    SCVI_LATENT_KEY = "X_scVI"
    joint.obsm[SCVI_LATENT_KEY] = scvi_model.get_latent_representation()
    
    sc.pp.neighbors(joint, use_rep=SCVI_LATENT_KEY)
    sc.tl.umap(joint, min_dist=0.3)
    
    colors_maj = {'spatial':'#d3d3d3',
    'single-cell':'#246603'}

    if True:
        sc.pl.umap(
            joint,
            color=['sClass_Sample'], palette=colors_maj,
            frameon=False,
            ncols=1, size = 10, save = '_projection_scvi.png'
        )
    if True:
        from scib_batch_metrics import benchmark_integration

        scores, details = benchmark_integration(
            joint,
            batch_key="sClass_Sample",             # Your actual batch ID column
            embedding_keys=["X_scVI"],     # Your integrated embedding
            max_cells=30000,               # None to use all cells
            n_jobs=8,
            output_dir="scib_batch_results",
        )
        scores



    scanvi_model = scvi.model.SCANVI.from_scvi_model(
        scvi_model,
        labels_key="region_label",
        unlabeled_category="Unknown",
        linear_classifier=False,
    )
    
    scanvi_model.train(
        max_epochs=30,
        batch_size=256,
        n_samples_per_label=300,
        early_stopping=True,
        check_val_every_n_epoch=1,
        early_stopping_warmup_epochs=20,
        plan_kwargs={
            "lr": 3e-4,
            "classification_ratio": 50,
            "n_epochs_kl_warmup": 20,
        },
    )

    is_rna = joint.obs["sClass_Sample"].to_numpy() == "single-cell"
    adata_sc.obs["region_scanvi"] = np.asarray(scanvi_model.predict(joint))[is_rna]
    adata_sc.obsm["X_scanvi"] = scanvi_model.get_latent_representation()[is_rna]
    
    adata_sc.obs["region_scanvi"].value_counts().head(15)
    probs = scanvi_model.predict(joint,soft=True)[is_rna]


    if if_write_meta==True:
        adata_sc.obs.to_csv(f'{OUTPUT_PATH}/meta_{result_name}.csv')
    if if_write_adata==True:
        adata_sc.write_h5ad(f'{OUTPUT_PATH}/{result_name}.h5ad')
    if if_write_probs==True:
        probs.to_csv(f'{OUTPUT_PATH}/probabilities_{result_name}.csv')

    return adata_sc
