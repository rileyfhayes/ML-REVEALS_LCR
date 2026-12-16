# XGBoost model for pollen-based inference of fractional land cover, and comparison to process-based REVEALS model

This repo contains the code supporting Hayes et al. (submitted), "An explainable machine learning model for pollen-based reconstruction of ancient land cover: advantages and limitations compared to process-based techniques".

Scripts supporting the main analyses, included in the directory './Scripts/' are intended to be run in sequence, according to the number at the beginning of each file name. Scripts used to generate figures may be found in the directory './Scripts/Figure generation/'.

The directory './Data/' contains data necessary to run the analyses, with the exception of the cover data used to calculate fractional land cover in the buffer area around each surface pollen assemblage. These are omitted due to large size of the files, but may be obtained from the original sources below. The additional processing of CGLS-LC100 and SCANFIv2 data described in the manuscript can be performed using the scripts found in the directories './Data/LCR_calibration/Copernicus Global Dynamic Land Cover/' and './Data/SCANFIv2/', respectively. Subdirectories for specific land cover products within './Data/LCR_calibration/' contain text files describing where specific land cover data files should be stored.

Land cover data:
* CGLS-LC100: https://doi.org/10.2909/c6377c6e-76cc-4d03-8330-628a03693042
* SCANFIv2: https://doi.org/10.23687/07653869-f303-46c2-a04e-9ab479b73cbf
* TreeMap: https://www.fs.usda.gov/rds/archive/catalog/RDS-2025-0031
* US Forest Atlas FIA Forest Type Groups All Alaska: https://data-usfs.hub.arcgis.com/datasets/us-forest-atlas-fia-forest-type-* groups-all-alaska-image-service/about