# International Plant & Animal Genome Conference PAG 32 (2025)

## Contact us

Corresponding author:

* Renato Augusto Correa dos Santos ([renatoacsantos@gmail.com](mailto:renatoacsantos@gmail.com))

## The poster

![PAG 2025](https://github.com/user-attachments/assets/86234d23-fb89-406c-a7df-ecf4924e3db5)

## Methods

### Generation of co-expression networks

The quantification of transcript expression (representative transcript of Maize genome v5) was described previously, in two events our group attended in 2024:
* [Institute of Plant Breeding, Genetics & Genomics (IPBGG) 2024 retreat](https://github.com/SantosRAC/maize_microbiome_transcriptomics/wiki/IPBGG-2024-retreat)
* [Plant Center 2024 retreat](https://github.com/SantosRAC/maize_microbiome_transcriptomics/wiki/Plant-Center-2024-retreat)

The generation of co-expression networks using corALS described here (co-expression networks were generated with a subset of genes, based on expression level and variance) and exploratory analysis of expression matrix and network modules are described in the following notebooks:
* [co_expression_networks_day_periods](https://github.com/SantosRAC/maize_microbiome_transcriptomics/blob/main/poster_presentation_notebooks/pag_2025/co_expression_networks_day_periods.ipynb)
* [co_exp_day_periods_workflow](https://github.com/SantosRAC/maize_microbiome_transcriptomics/blob/main/poster_presentation_notebooks/pag_2025/co_exp_day_periods_workflow.Rmd)


### Generation of co-occurrence networks

Operational Taxonomic Units (OTUs) and counts table were originally generated in a study ([Wallace et al. 2018](https://apsjournals.apsnet.org/doi/10.1094/PBIOMES-02-18-0008-R)) from [Wallace Lab](https://wallacelab.uga.edu/).

Filtering OTUs (abundance and variance):
* [filter_original_otu_counts_day_periods_with_paired_rnaseq](https://github.com/SantosRAC/maize_microbiome_transcriptomics/blob/main/poster_presentation_notebooks/pag_2025/filter_original_otu_counts_day_periods_with_paired_rnaseq.ipynb)

Note that the same R notebook describes the generation of CPM matrix. It was not used to compute associations, but was still uploaded to CoNekT Grasses Microbiome.

Generation of co-occurrence networks with Spiec-Easi / graphical model (R notebook):
* [co_occurrence_networks_wallace_etal_2018](https://github.com/SantosRAC/maize_microbiome_transcriptomics/blob/main/poster_presentation_notebooks/pag_2025/co_occurrence_networks_wallace_etal_2018.Rmd)

### Generation of cross-correlation networks


### Development of CoNekT Grasses Microbiome





