# Scripts & Data of "Genomic repetition in climate adaptation across different crop species"
Contact: oliver.selmoni@gmail.com

This repository includes scripts and data to reproduce the analysis of the **"Genomic repetition in climate adaptation across different crop species"** study.

## Data

This folder includes the data used in the analysis.

- **ATHALIANA**: This folder includes the input and intermediary files to characterize the A. thaliana orthologs of the candidate adaptive orthogroups identified in the parallel GEA study. 
    - This folder includes subfolders called **"RAW"**: including raw and primary data used for this anaylsis. Inside this folder are some files that were accessed from external sources, specifically:
        - *1001genomes_snp-short-indel_only_ACGTN_v3.1.vcf.snpeff.gz*: this is a vcf describing genetic diversity of the A. thaliana 1001 genome project, available at: [https://1001genomes.org/data/GMI-MPI/releases/v3.1/1001genomes_snpeff_v3.1/](https://1001genomes.org/data/GMI-MPI/releases/v3.1/1001genomes_snpeff_v3.1/)
        - *Arabidopsis_thaliana.TAIR10.62.gff3*: this is the annotation file associated with the A. thaliana assembly TAIR110, release 62 on ensemble: [https://ftp.ebi.ac.uk/ensemblgenomes/pub/release-62/plants/gff3/arabidopsis_thaliana/](https://ftp.ebi.ac.uk/ensemblgenomes/pub/release-62/plants/gff3/arabidopsis_thaliana/)
        - the *pheno_database* folder: including phenotypic data from the Arapheno database, downloadable at:  [https://arapheno.1001genomes.org/](https://arapheno.1001genomes.org/)

- **ENV**: This folder includes the raw and processed data to characterize the environmental variation across the sampling locations. Given the size, the primary data is not shared but can be found at the links indicated below. 
    - *CONSENSUS_LC* folder: 1-km land cover data from EarthEnv, downloaded for classes 7 and 9 (cropland and urban) [from http://www.earthenv.org/landcover](http://www.earthenv.org/landcover)
    - *ERA5_bioclim* folder: bioclimatic variables from the "Global bioclimatic indicators from 1979 to 2018 derived from reanalysis" product of the Copernicus Climate Data Store: [https://doi.org/10.24381/cds.bce175f0](https://doi.org/10.24381/cds.bce175f0)
    - *GMRT* folder: a global topography layer available from the Global Multi Resolution Topography, v. 4.4 at maximal resolution (3913 m/node ), available at: [https://www.gmrt.org/](https://www.gmrt.org/)
    - *SoilGrids* folder: SoilGrids global layers aggregated at 1km resolution, available at: [https://files.isric.org/soilgrids/latest/data_aggregated/1000m/](https://files.isric.org/soilgrids/latest/data_aggregated/1000m/)
    - The *_Processed and ForPlotting folders are produced by the scripts of the 8_GETENV folder (see below). 

- **GEA_INPUT**: This folder includes preliminary and input files (mainly in rdata objects with .rda extension) prepared for the GEA analysis. 

- **GEA_OUTPUT**: This folder includes intermediary and output files (mainly in rdata objects with .rda extension) of the GEA analysis. 

- **GENE_ANNOTATION**: This folder includes summary tables of annotations of genes and orthogroups assignments for the different crop types (mainly in rdata objects with .rda extension). 
    
- **META**: This folder includes cleaned up and standardized metadata for samples of all datasets (including sampled id, sampling coordinates and year of sampling). 

- **META_RAW**: This folder includes a collection of metadata for every crop type included in the study.

- **RAW**: This folder includes the raw genomic data accessed from the original publication of every dataset. In general, every dataset includes two files, a SNP matrix (vcf, bcf or similar formats) and a reference genome (fasta format) with its annotation table. Below are shown the links on where to access these data:
    - **barley**
        - SNP matrix: *variomeSNPs_final815samples_filteredSNPs.bcf* from [https://doi.org/10.5281/zenodo.6382439](https://doi.org/10.5281/zenodo.6382439)
        - Reference: *barley_morex_pseudomolecules.fasta* from [https://doi.ipk-gatersleben.de/DOI/57ce5c4c-3584-48fe-a33f-2544a06e555f/a27d49c1-10a3-42ce-9d43-25cea920a5f4/2](https://doi.ipk-gatersleben.de/DOI/57ce5c4c-3584-48fe-a33f-2544a06e555f/a27d49c1-10a3-42ce-9d43-25cea920a5f4/2)

    - **common bean landaces**
        - SNP matrix: *628sample.Chr.X.recode.vcf* from [https://doi.org/10.5281/zenodo.3236786](https://doi.org/10.5281/zenodo.3236786)
        - Reference: *GCF_000499845.1_PhaVulg1_0_genomic.fna* from [https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000499845.1/](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000499845.1/)

    - **common bean wild relatives**
        - SNP matrix: *GBS_WildBean.hmp.txt* from [https://doi.org/10.5061/dryad.9k862c8](https://doi.org/10.5061/dryad.9k862c8)
        - Reference: *GCF_000499845.1_PhaVulg1_0_genomic.fna* from [https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000499845.1/](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000499845.1/)
        
    - **maize landraces**
        - SNP matrix: *genotype_file_for_152671_SNPs.txt* from [https://doi.org/10.6084/m9.figshare.26491612](https://doi.org/10.6084/m9.figshare.26491612)
        - Reference: *GCF_902167145.1_Zm-B73-REFERENCE-NAM-5.0_genomic.fna* from [https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_902167145.1/](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_902167145.1/)

    - **maize wild relatives**
        - SNP matrix: *merge.filter_X.vcf.gz* from [https://ftp2.cngb.org/pub/CNSA/data3/CNP0001565/zeamap/02_Variants/PAN_Zea_Variants/Zea-vardb/](https://ftp2.cngb.org/pub/CNSA/data3/CNP0001565/zeamap/02_Variants/PAN_Zea_Variants/Zea-vardb/)
        - Reference: *GCF_000005005.2_B73_RefGen_v4_genomic.fna* from [https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000005005.2/](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000005005.2/)
        
    - **rice landraces**
        - SNP matrix: *NB-core_v4.map/ped.gz* from [https://42basepairs.com/browse/s3/3kricegenome/reduced?file=NB-core_v4.map.gz](https://42basepairs.com/browse/s3/3kricegenome/reduced?file=NB-core_v4.map.gz)
        - Reference: *GCF_001433935.1_IRGSP-1.0_genomic.fna* from [https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_001433935.1/](hhttps://www.ncbi.nlm.nih.gov/datasets/genome/GCF_001433935.1/)
       
    - **rice wild relatives**
        - SNP matrix: *OrRuf_hmpData.tar* from [https://doi.org/10.6084/m9.figshare.21916038](https://doi.org/10.6084/m9.figshare.21916038)
        - Reference: *GCF_001433935.1_IRGSP-1.0_genomic.fna* from [https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_001433935.1/](hhttps://www.ncbi.nlm.nih.gov/datasets/genome/GCF_001433935.1/)
       
    - **sorghum landraces**
        - SNP matrix: *sb_snpsDryad_sept2013_filter.cX.imp.hmp.txt* from [https://doi.org/10.5061/dryad.jc3ht](https://doi.org/10.5061/dryad.jc3ht)
        - Reference: *sbi1.fasta* from [https://data.jgi.doe.gov/search?datasets=Phytozome-79](https://data.jgi.doe.gov/search?datasets=Phytozome-79)
       
    - **soybean**
        - SNP matrix: *X_AnLab_1.5K.vcf_.gz* from [https://agdatacommons.nal.usda.gov/articles/dataset/Data_from_Development_of_a_versatile_resource_from_1500_diverse_genomes_for_post-genomics_research/24853704](https://agdatacommons.nal.usda.gov/articles/dataset/Data_from_Development_of_a_versatile_resource_from_1500_diverse_genomes_for_post-genomics_research/24853704)
        - Reference: *Gmax_275_v2.0.fa* from [https://data.jgi.doe.gov/search?datasets=Phytozome-275]https://data.jgi.doe.gov/search?datasets=Phytozome-275)
       
    - **tepary bean**
        - SNP matrix: *TASSEL_all.vcf* from [https://doi.org/10.6084/m9.figshare.22557487](https://doi.org/10.6084/m9.figshare.22557487)
        - Reference: *Pacu.CVR.asm.hm.fa* from [https://doi.org/10.5061/dryad.6q573n5w2](https://doi.org/10.5061/dryad.6q573n5w2)

    - **tomato**
        - SNP matrix: *Spim_gea_genotypes.bcf.gz* from [https://doi.org/10.5061/dryad.8gtht76k4](https://doi.org/10.5061/dryad.8gtht76k4)
        - Reference: *GCF_000188115.4_SL3.0_genomic.fna* from [https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000188115.3/](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000188115.3/)


- **REF_TO_VCF**: This folder includes a set of csv files (one per crop type) indicating how chromosomes names match between reference and SNP matrix. 

- **SNP_ANNOTATION**: This folder includes a set of R data objects (.rda) with SNP annotations for every crop type. 


## FIGURES

This folder includes the figures produced for the anaylsis. Figures with extensions .png and .pdf were directly produced by R scripts (see below), whereas .svg figures were assembled with an image editing software (Inkscape). 

## SCRIPTS

This folder includes all the scripts used in the analysis. The folders are sorted numerically in the order that they were exectued. 

- **1_PROCESS_META**: These scripts process the raw metadata from every original publication into polished and standardized metadata, where every sample is precisely georeferenced. 

- **2_GET_GENES_REGIONS**: These scripts process the annotation table of every reference genome to identify the position of every annotated gene. 

- **3_GET_GENES_VCF**: These scripts superpose genotype matrix with information about gene position to map SNPs to genes and extract them. 

- **4_FILTER_LD**: The *4_FILTER_LD.sh* script runs soft LD pruning on the genes genotype matrices, the *counts_snps_and_ind.R* script computes summary statistics of the final genotype matrix of every dataset.

- **5_CHECK_SNPS**: The R script in this folder runs a sanity check to make sure that individual SNPs in the genotype matrix correspond to nucleotides on the reference genome. 

- **6_MATCH_GEN_GEO**: The *AAA_master.R* is a wrapper script that loads geographic and genomic data for every dataset (using the datasets-specific scripts), and then computes standard filters for allele freuqency and missingness, and finally computes a PCA of the genotype matrix and visualizes the distribution across the geographical space. The *ZZ_summarize_filtering_stats.R* summarizes the filtering statistics. 

- **7_ANNOTATE_SNP_GENES**: The dataset specific R scripts are used to map SNP to protein identifiers. The *orthofinder.sh* script runs orthofinder to identify orthologous genes based on protein sequence of every dataset, and its output is then processed by the *load_orthofinder_results.R* script. 

- **8_GETENV**: All the scripts in this folder focus on preparing environmental data for the GEA. The *Pre_process_rasters.R* script prepares the raster for extractio. Environmental values for every geographic coordinate is done by the *Extract_point_env.R* script. For coordinates missing some environmental variables (SoilGrids), the imputation is made using the *Impute_env.R*. The *env_plots.R* script summarizes environmental variation with some plots. 

- **9_GET_K_AND_IMPUTE**: The script in this folder evaluates the number of ancestral populations (K) in every dataset, and then imputes missing genotypes taking ancestry into account. 

- **10_GEA**: This is the central folder including GEA scripts. For both LFMM and the Kendall Tau approach (A and B), there are four scripts to (1) Run the GEA & WZA, (2) Run Picmin on WZA output, (3) Run a set of null GEA-Picmin runs under permutation, (4) Summarize the analysis output. Then there are a set of scripts to (C) summarize WZA results, (D) visualize GEA, (E) consolidate the list of candidate genes between the two methods, (F) build the consolidated plot of genomic repetitions. The *picmin.R* script is an R implementation of Picmin. The *WZA* includes the WZA python script. 

- **11_AT_GWAS**: This folder includes the scripts summarizing the A. thaliana orthologs of the top candidate orthogroups found in the GEA. The *1_extract_AT_SNP_topgenes.R* script retrieves the A. thaliana SNPs matching with the orthologs of interest. The *2_phenotype_metadata.R* prepare the metadata about the A. thaliana phenotypes. The *3_araGWAS.R* processes the GWAS results for the orthoogs of interest. The results of the GWAS are then summarized using the *4_Summarize_AZ_annotation_pheno.R* script, and plotted using the *Plot_AT_gwas.R* script. The *5_go_analysis.R* scripts prepares data for the go analysis with Panther and processes the output, which is then visualized using the *7_plot_GO_PHENO.R* script. The *FILTER_AT_VCF.sh* is used to divide the A. thaliana genotype matrix by chromosome before running the R scripts. 




