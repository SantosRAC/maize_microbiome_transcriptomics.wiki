# International Plant & Animal Genome Conference PAG 32 (2025)

## Contact us

Corresponding author:

* Renato Augusto Correa dos Santos ([renatoacsantos@gmail.com](mailto:renatoacsantos@gmail.com))

PS: if you are interested in knowing more about other things I have done during my internship at the University of Georgia, here is a list of conferences I attended and other useful links:

* [Renato Santos UGA Postdoc Internship 2024-2025 - main wiki page](https://github.com/SantosRAC/maize_microbiome_transcriptomics/wiki)

## The poster

![PAG 2025](https://github.com/user-attachments/assets/86234d23-fb89-406c-a7df-ecf4924e3db5)

## Methods

### Generation and Analysis of co-expression networks

The quantification of transcript expression (representative transcript of Maize genome v5) was described previously, in two events our group attended in 2024:
* [Institute of Plant Breeding, Genetics & Genomics (IPBGG) 2024 retreat](https://github.com/SantosRAC/maize_microbiome_transcriptomics/wiki/IPBGG-2024-retreat)
* [Plant Center 2024 retreat](https://github.com/SantosRAC/maize_microbiome_transcriptomics/wiki/Plant-Center-2024-retreat)

The generation of co-expression networks using corALS described here (co-expression networks were generated with a subset of genes, based on expression level and variance) and exploratory analysis of expression matrix and network modules are described in the following notebooks:
* [co_expression_networks_day_periods](https://github.com/SantosRAC/maize_microbiome_transcriptomics/blob/main/poster_presentation_notebooks/pag_2025/co_expression_networks_day_periods.ipynb)
* [co_exp_day_periods_workflow](https://github.com/SantosRAC/maize_microbiome_transcriptomics/blob/main/poster_presentation_notebooks/pag_2025/co_exp_day_periods_workflow.Rmd)

The expression analysis of selected circadian genes are carried out here:
* [plots_circadian_genes](https://github.com/SantosRAC/maize_microbiome_transcriptomics/blob/main/poster_presentation_notebooks/pag_2025/plots_circadian_genes.ipynb)

An updated version with Violin plots (for a talk after PAG):
* [plots_circadian_genes](https://github.com/SantosRAC/maize_microbiome_transcriptomics/blob/main/pfg_seminar/plots_circadian_genes.ipynb)

### Generation and Analysis of co-occurrence networks

Operational Taxonomic Units (OTUs) and counts table were originally generated in a study ([Wallace et al. 2018](https://apsjournals.apsnet.org/doi/10.1094/PBIOMES-02-18-0008-R)) from [Wallace Lab](https://wallacelab.uga.edu/).

Filtering OTUs (abundance and variance):
* [filter_original_otu_counts_day_periods_with_paired_rnaseq](https://github.com/SantosRAC/maize_microbiome_transcriptomics/blob/main/poster_presentation_notebooks/pag_2025/filter_original_otu_counts_day_periods_with_paired_rnaseq.ipynb)

Note that the same R notebook describes the generation of CPM matrix. It was not used to compute associations, but was still uploaded to CoNekT Grasses Microbiome.

Generation of co-occurrence networks with Spiec-Easi / graphical model (R notebook):
* [co_occurrence_networks_wallace_etal_2018](https://github.com/SantosRAC/maize_microbiome_transcriptomics/blob/main/poster_presentation_notebooks/pag_2025/co_occurrence_networks_wallace_etal_2018.Rmd)

### Generation and Analysis of cross-correlation networks

Generation of cross-correlation results are described here (using SparXCC):
* [sparxcc_pag2025](https://github.com/SantosRAC/maize_microbiome_transcriptomics/blob/main/poster_presentation_notebooks/pag_2025/sparxcc_pag2025.Rmd)
Clustering the bi-partite networks (OTU-gene) with Beckett method:
* [clustering_sparxcc_bipartite_networks](https://github.com/SantosRAC/maize_microbiome_transcriptomics/blob/main/poster_presentation_notebooks/pag_2025/clustering_sparxcc_bipartite_networks.Rmd)
Plotting distribution of m values for day and night samples and computing clusters:
* [cross_correlation_analyses](https://github.com/SantosRAC/maize_microbiome_transcriptomics/blob/main/poster_presentation_notebooks/pag_2025/cross_correlation_analyses.ipynb)

### Development of CoNekT Grasses Microbiome

The development repository for CoNekT Grasses Microbiome can be accessed here:
* [conekt_grasses_microbiome on GitHub](https://github.com/SantosRAC/conekt_grasses_microbiome)

CoNekT Grasses Microbiome, and other platforms being developed by our research group, including CoNekT Grasses and PaGeD, derive from CoNekT, described in 2018 by [Proost and Mutwil](https://academic.oup.com/nar/article/46/W1/W133/4990637). Their code can be accessed on [this GitHub repository](https://github.com/sepro/CoNekT).

