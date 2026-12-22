# Osteosarcoma cell type annotation

## Description

The goal of this module is to annotate osteosarcoma samples across ScPCA projects, including `SCPCP000017`, `SCPCP000018`, and `SCPCP000023`. 

As described in [this GitHub Discussion](https://github.com/AlexsLemonade/OpenScPCA-analysis/discussions/1410), this module uses the [`OsteoCAR`](https://figshare.com/articles/dataset/OsteoCAR_A_multi-species_single-cell_atlas_of_primary_and_metastatic_osteosarcoma/31029559) reference to annotate samples by:

* Annotating samples with `SingleR`
* Annotating samples with `scANVI`
* Reconciling these annotations with consensus cell type annotations to derive a final set of annotations across osteosarcoma samples

## Usage

The module can be run with the `run-analysis.sh` script:


```sh
# run full analysis
./run-analysis.sh

# run full analysis with the xenograft references
sample_type=xeno ./run-analysis.sh

# run with test data
testing=1 ./run-analysis.sh
```
The `sample_type` variable sets which `OsteoCAR` references are used, either `patient` (default) or `xeno`.
Only the references for that sample type are downloaded and processed.
To run the analysis for both sample types, run the script once for each.

When `sample_type=patient`, `run-analysis.sh` then annotates every processed `SCE` object in `SCPCP000017`, `SCPCP000018`, and `SCPCP000023` with the trained `SingleR` model.
When `sample_type=xeno`, the references are downloaded and converted, but the model is not trained and no samples are annotated, because the xenograft reference only has a single `Tumor` label.

The `testing` variable runs the module in testing mode, which is used when running the module in GitHub Actions.
In testing mode, the primary and metastasis `OsteoCAR` references are subset to 100 cells per `Ann_Level2` cell type right after they are read in, so that all cell types are still present for building the `SingleR` reference while using less memory.
Loading the full reference files still requires a large amount of memory (the metastasis reference alone uses ~19 GB once read into R).
Run the module without `testing` to build the references with the full data.




## Input files

This module requires the processed `SCE` objects for projects `SCPCP0000{17,18,23}`.

These files can be obtained with the following code run from the root of the `OpenScPCA-analysis` repository.
You must be logged into your AWS account to download these files.

```sh
# Download processed SCE objects
./download-data.py --projects SCPCP000017,SCPCP000018,SCPCP000023 --format SCE
```
`run-analysis.sh` also uses one processed `SCE` object from `SCPCP000017` to define the gene symbols in ScPCA data.

## Output files

`run-analysis.sh` creates the following files in the `references` directory, where `<sample_type>` is `patient` (default) or `xeno`:

* `<sample_type>_harmonized_aggr_ref.rds`: an aggregated reference for annotating samples with `SingleR`, created from the primary and metastasis `OsteoCAR` references for that sample type.
  Labels are harmonized across both references, using `Ann_Level1` labels for Tumor and Mesenchymal cells and `Ann_Level2` labels for all other cell types.
  Cells are aggregated by cell type label and sample, so each label has profiles from each sample.
  When using this reference with `SingleR`, use the `label` column as the reference labels.
  The `sample_id` column holds the sample of each profile, and the aggr_group column holds its aggregation group (`<label>|<sample>`).

**Note:** in the xenograft references, all cells are labeled `Tumor` in `Ann_Level1`, so `xeno_harmonized_aggr_ref.rds` has a single `Tumor` label and should not be used on its own for cell typing with `SingleR`.

`run-analysis.sh` creates the following files in the `scratch` directory:

* `<sample_type>_singler-model_osteocar.rds`: a `SingleR` model trained on `<sample_type>_harmonized_aggr_ref.rds`.
  The model expects query `SCE` objects (the ScPCA SCEs to annotate) with gene symbols as row names, so they must be converted with `rOpenScPCA::sce_to_symbols(reference = "10x2020")` before classification.

`run-analysis.sh` creates the following files in `results/<project_id>/<sample_id>/`:

* `<library_id>_singler-annotations.tsv`: a table of `SingleR` annotations with one row per cell, containing the `barcodes`, `labels`, `delta.next`, and `pruned.labels` columns.
* `<library_id>_singler-results.rds`: the full `SingleR` result `DataFrame`, including the scores for each reference label.

Annotations are only created when running with `sample_type=patient`.


## Software requirements

This module will use both `renv` and `conda` to manage `R` and `Python` software environments, respectively.

The `conda` environment is forthcoming. 

To set up the `renv` environment, launch `R` from the module directory and run:

```sh
renv::restore()
```

## Computational resources

Running the full analysis (`run-analysis.sh`) requires a large amount of memory.
If you are running the analysis in the module's Docker container, allocate at least 48 GB of memory to Docker.

To change Docker's memory limit in Docker Desktop, go to **Settings → Resources → Memory** and click **Apply & restart**.