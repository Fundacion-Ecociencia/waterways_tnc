# Amazonian Waterway Suitability Assessment

## Description
This repository consolidates workflows, datasets, and analytical components designed to deliver a comprehensive navigability suitability assessment for Ecuadorian Amazonian rivers. The solution integrates discharge, stage, slope, sinuosity, and complementary metrics to characterize river transport feasibility.

## Structure
The repository is organized into four primary blocks:

### `inputs`
Stores raw and processed input data, including discharge and water level data, cross-sectional profiles, and river geometries. Serves as the reference repository feeding the analytical processes. You can download input files using this [link](https://ecocienciaorg-my.sharepoint.com/:f:/g/personal/rodrigotorres_ecociencia_org/Etf5snufwKtOuKIkhbsK-L0BNfaLE0nb8h48vUXXlDWMBA?e=4bT9jO)

### `output`
Stores the analysis outputs: the corrected DEM and the geopackage with the navigability index data. You can download output files using this [link](https://ecocienciaorg-my.sharepoint.com/:f:/g/personal/rodrigotorres_ecociencia_org/Etf5snufwKtOuKIkhbsK-L0BNfaLE0nb8h48vUXXlDWMBA?e=4bT9jO)

### `workspace`
Contains intermediate products generated during the analysis. You can download workspace files using this [link](https://ecocienciaorg-my.sharepoint.com/:f:/g/personal/rodrigotorres_ecociencia_org/Etf5snufwKtOuKIkhbsK-L0BNfaLE0nb8h48vUXXlDWMBA?e=4bT9jO)


### `Scripts`
Sequence of scripts that orchestrate the main pipeline:
- `01_prepare_dem.R`: generates and conditions the basin’s digital elevation model.
- `02_compute_slope.R`: calculates longitudinal slopes and local gradients.
- `03_compute_manning.R`: estimates hydraulic parameters using the Manning equation.
- `04_generate_profiles.R`: builds cross-sectional profiles and reach lengths.
- `05_generate_rating_curve.R`: produces stage–discharge rating curves for target sections.
- `06_compute_index.R`: integrates the indicators into a navigability suitability index.

## Team
Contributors and contact information:

- Juseth Chancay — [@jusethCS](https://github.com/jusethCS)
- Lorena Caiza — [@LoreCaizaMorales](https://github.com/LoreCaizaMorales)
- Rodrigo Torres — [@rodrigotorresuio](https://github.com/rodrigotorresuio)
- Sandra Terán

## Inspiration
The navigability suitability analysis is inspired by the methodology presented by Caprace et al. (2013) and Rigo et al. (2021).

> Caprace, J.-D., Utne, O., & Cedeño Coronel, J. R. (2013). A navigability metric for Amazon rivers in the framework of a sustainable ship transportation development. Safety and energy efficiency in river transportation for a sustainable development of the peruvian Amazon region. First International Conference., 1(1). 

> Rigo, P., Sánchez, R., & Weikert, F. (2021). Marco para una clasificación de vías navegables interiores en América del Sur (Primera Edición, Vol. 1-1). Comisión Económica para América Latina y el Caribe (CEPAL). 