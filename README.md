# sClass

Single-cell and single-nucleus RNA sequencing enable detailed analysis of cellular diversity and experimental changes in cell composition and gene expression, but tissue dissociation removes anatomical context. Whole-brain spatial transcriptomic atlases offer an opportunity to recover regional information from independently collected sequencing datasets. Here, we present a workflow for anatomical annotation of neuronal transcriptomes using a mouse MERFISH reference and evaluate it in hypothalamic, midbrain and thalamic datasets. The workflow combines scVI integration with scANVI label transfer to assign regional and subregional identities. Inclusion of surrounding structures enables identification of likely off-target populations originating from adjacent regions while retaining anatomically mixed categories.

![Placeholder for the basic usage workflow or example classification output](images/Spatial_classifier_schema.png)

<!--
Author checklist:
- Replace the classifier name, descriptions, commands, flags, paths, and tables.
- Document actual input requirements and output filenames.
- Delete optional subsections that do not apply to the implementation.
- Replace the two PNGs in assets/images/ while keeping their filenames,
  or update the image links below if you rename them.
- Remove this checklist and the visible Blueprint note when ready to publish.
-->
## Basic usage

Basic full workflow consists of downloading reference files, subsetting them to the region of interest with surrounding structures and running integration with label transferring on input + reference datasets. If reference was already downloaded or/and subsetted, shorter subroutines can be ran

### 1. Installation

Installtaion requires clonning of the repository and installation of projection environment

```bash
git clone https://github.com/BMG-IDB-Lab/spatial-classifier
cd spatial-classifier
conda create -f environments/projection_environment.yml
conda activate projection_environment
```

### 2. Prepare the inputs

Input preparation can be done through the launch of full workflow or through running specific scripts for each of those steps.

If you decide to run those scripts separately, do the following:

```bash
python3 src/downloader.py -o OUTPUT_DIR
python3 src/reference_subsetting.py --region REGION_OF_INTEREST -i REFERENCE_DIR -o --OUTPUT_DIR
```

### 3. Run the classifier
There are two basic ways to run the classifier:
1. As a full workflow:

```bash
python sClass.py \
  --INPUT_DIR "$QUERY_H5AD" \
  --OUTPUT_DIR "$RESULTS_DIR" \
  --REF_DIR "$REFERENCE_DIR" \
  --INPUT_REGION "$REGION_ID" \
  --RUN_NAME "$RUN_NAME" \
  --write_meta
```

| Required argument | What to supply |
| --- | --- |
| `--INPUT_DIR` | Absolute path to the query **file**, including its `.h5ad` extension. |
| `--OUTPUT_DIR` | Absolute path to the directory for projection results. |
| `--REF_DIR` | Absolute path to the directory where the downloader stores reference files or where an earlier download is located. |
| `--INPUT_REGION` | Brain region of origin for the query. The reference preparation function interprets this string. |
| `--RUN_NAME` | A name identifying this run, such as `mouse_01`. |

2. As subprocess without downloading and reference subsetting steps:

```bash
python main.py \
  --INPUT_DIR "$QUERY_H5AD" \
  --OUTPUT_DIR "$RESULTS_DIR" \
  --REF_DIR "$REFERENCE_DIR" \
  --INPUT_REGION "$REGION_ID" \
  --RUN_NAME "$RUN_NAME" \
  --already_downloaded \
  --write_adata --write_meta --write_probs
```

### Choose what to save

Supply each write flag by name alone. The projection function controls filenames and metadata column names under `--OUTPUT_DIR`.

| Flag | Default | Effect during classification |
| --- | --- | --- |
| `--write_adata` | Off after the parser fix below | Requests the classified query AnnData object. |
| `--write_meta` | Off | Requests metadata with the classification results for each query cell. |
| `--write_probs` | Off | Requests class probabilities for each query cell. |
| `--write_reference` | Always on | Passes `True` to `create_meta_and_adata` for reference writing. The flag has `action="store_true"` and `default=True`, so omitting it also passes `True`. |

### 4. Inspect the results

Basic run will produce spatially annotated dataset, prediction table for cells as metadata and summary with integration metrics.

| Output | Contents |
| --- | --- |
| `spatially_annotated.h5ad` | Spatially annotated adata object with two new columns 'Spatial_clust', 'Spatial_region', conataining two levels of spatial annotatio. |
| `cells_annotated.csv` | Metadata from adata object  |
| `summary.csv` | scIB metrics for integration and summary for cell projection |


