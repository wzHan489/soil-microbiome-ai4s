# Data provenance

The four `.RData` files in `data/raw/` are the soil 16S rRNA gene amplicon tables distributed with the official `microeco` package and used in its official tutorial.

- Original study: An J, Liu C, Wang Q, Yao M, Rui J, Zhang S, Li X. **Soil bacterial community structure in Chinese wetlands.** *Geoderma* 337 (2019): 290–299.
- DOI: <https://doi.org/10.1016/j.geoderma.2018.09.035>
- Official tutorial: <https://chiliubio.github.io/microeco_tutorial/>
- Tutorial repository: <https://github.com/ChiLiubio/microeco_tutorial>
- Data snapshot commit used for this project: `2df9bbccb70694230d83fbfbb9447a466beee13d`
- Files:
  - `otu_table_16S.RData`: 13,628 OTUs × 90 samples
  - `sample_info_16S.RData`: 90 samples with `SampleID`, `Group`, `Type`, and `Saline`
  - `taxonomy_table_16S.RData`: Kingdom through Species assignments
  - `env_data_16S.RData`: 200 rows; the analysis uses the 90 rows matching the amplicon samples

The study compares inland wetlands (IW, non-saline), coastal wetlands (CW, saline), and Tibetan Plateau wetlands (TW, saline). Because salinity is perfectly aligned with these three habitat groups in this dataset, salinity and habitat cannot be separated as independent causal factors.
