This directory contains exploratory notebooks which are not run by `../run-analysis.sh`.

* `01-check-SCPCP000023.Rmd` compares samples in `SCPCP000023` to the `OsteoCar` reference to determine which samples are represented in both
* `02-compare-references.Rmd` compares profiles from `OsteoCar` references to one another to begin understanding their contents and relationship, for the goal of identifying which to use
* `03a-compare-patient-references-ann-level2.Rmd` compares some cursory results across several types of reference constructions by running `SingleR` on two patient samples which also appear in `OsteoCar`, focusing on the `Ann_Level2` labels
  * This notebook uses functions provided in `exploratory-utils.Rmd`
* `03b-compare-patient-references-combined-ann-levels.Rmd` performs a similar analysis as `03a-compare-patient-references-ann-level2.Rmd`, except using the `Ann_Level1` donations for Tumor and Mesenchymal cell types but the `Ann_Level2` labels for the other categories
  * This notebook uses functions provided in `exploratory-utils.Rmd`
* `04-explore-reference.Rmd` evaluates the harmonized, aggregated reference created by `scripts/create-reference.R`, which combines the primary and metastasis OsteoCAR references using `Ann_Level1` labels for Tumor and Mesenchymal cell types and `Ann_Level2` labels for the other categories.
  * The notebook checks the reference structure, labels, and expression values, and uses a heatmap with known marker genes to confirm that each cell type shows the expected marker expression
* `05-evaluate-singler-osteocar-samples.Rmd` evaluates the `SingleR` model trained on the reference aggregated by cell type label, with and without `fine-tuning`, on four `SCPCP000023` samples that are also in `OsteoCar`, comparing the labels with the authors' annotations
  * This notebook uses functions provided in `exploratory-utils.Rmd` and `singler-evaluation-utils.R`
* `06-evaluate-singler-not-osteocar.Rmd` evaluates the same model as `05-evaluate-singler-osteocar-samples.Rmd` on four samples from `SCPCP000017` and `SCPCP000018` that are not in `OsteoCar`, using marker genes and the expected composition of each sample
  * This notebook uses functions provided in `singler-evaluation-utils.R`
* `07-evaluate-singler-sample-aggregated-reference.Rmd` repeats the evaluation in `05-evaluate-singler-osteocar-samples.Rmd` with a reference aggregated by sample and cell type label, which is built in the notebook
  * This notebook uses functions provided in `exploratory-utils.Rmd` and `singler-evaluation-utils.R`
* `08-evaluate-singler-subtype-aggregated-reference.Rmd` repeats the evaluation in `05-evaluate-singler-osteocar-samples.Rmd` with a reference where `Tumor` and `Mesenchymal` cells are aggregated by their `Ann_Level2` subtypes
  * This notebook uses functions provided in `exploratory-utils.Rmd` and `singler-evaluation-utils.R`
* `09-compare-singler-references.Rmd` compares the results of notebooks `05`, `07` and `08`, and the methods `SingleR` can use to find marker genes (`de.method`), to choose the settings used to annotate all samples
  * The selected settings are the defaults in the module scripts: reference aggregated by sample and cell type label, `de.method = "classic"` and no `fine-tuning`
  * This notebook uses functions provided in `singler-evaluation-utils.R`
  
## **Creating the input files for notebooks 05-09**

Notebooks `05` to `08` evaluate models trained with `de.method = "wilcox"`, and `05`, `06` and `08` use references that are not created by `../run-analysis.sh`. To create them, run the following commands from the module folder, after `run-analysis.sh` has downloaded and converted the `OsteoCar` references:

```bash
# Reference aggregated by cell type label, used in 05, 06 and 09
Rscript scripts/02-create-reference.R \
  --prim_sce_file references/patient_prim_sce.rds \
  --mets_sce_file references/patient_mets_sce.rds \
  --aggregation label \
  --output_ref_file scratch/patient_label-aggregated-ref_osteocar.rds

# Model trained on that reference, used in 05 and 06
Rscript scripts/03-train-singler-model.R \
  --ref_file scratch/patient_label-aggregated-ref_osteocar.rds \
  --sce_file ../../data/current/SCPCP000017/SCPCS000246/SCPCL000338_processed.rds \
  --de_method wilcox \
  --singler_model_file scratch/patient_label-aggregated-singler-model_osteocar.rds

# Reference aggregated by Tumor and Mesenchymal subtypes, used in 08 and 09
Rscript scripts/02-create-reference.R \
  --prim_sce_file references/patient_prim_sce.rds \
  --mets_sce_file references/patient_mets_sce.rds \
  --aggregation subtype \
  --output_ref_file scratch/patient_subtype-aggregated-ref_osteocar.rds
```

`09-compare-singler-references.Rmd` reads the agreement tables saved by `05`, `07` and `08`, so it should be rendered last.
 
