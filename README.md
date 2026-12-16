# Mapping intra- and inter-annual dynamics of open water and flooded vegetation at Lake Chilwa, Malawi, using Landsat and MODIS time-series fusion and participatory mapping

## Abstract

Inland wetlands are among Earth's most threatened ecosystems, yet tracking their rapid hydro-ecological shifts remains a persistent remote sensing challenge. Across sub-Saharan Africa, where wetlands sustain rural populations and vital fisheries, optical water indices systematically miss water beneath emergent reeds ("flooded vegetation"). Cloud cover and sensor failures interrupt the optical record, and limited access leaves ground-truth data scarce. In Malawi's Lake Chilwa, a shallow, closed-basin Ramsar site supplying 20% of the national fish catch, this observational limitation undermines fisheries governance and contributes to conflict during lake recessions. This study addressed the limitation by integrating multi-sensor spatiotemporal time-series fusion with participatory mapping from migrant fishers to reconstruct Lake Chilwa's inundation dynamics (1984–2025). The Highly Scalable Temporal Adaptive Reflectance Fusion Model reconstructed the 2012 Landsat 7 imagery, addressing the data gap from sensor failure. A random forest classifier, incorporating spectral mixture analysis and trained on 291 reference points, delineated open water, flooded vegetation, dry vegetation, and bare soil. The classifier achieved an overall accuracy of 91.4% and a producer's accuracy of 94.9% for flooded vegetation. The Modified Normalised Difference Water Index, which maps water where it exceeds zero, reached a producer's accuracy of only 27.8% for that class. In yearly Landsat composites from 1984 to 2025, four water indices recovered at most 76% of total inundated area. Open- water extent underestimated total inundated area by a mean of 18% in those years and by 21%–35% in the six 2012 class maps, both probably lower bounds. Landsat and MODIS observations were assimilated by Kalman filtering into an open-water time series at 16-day steps. Open water averaged 1,163 km² over 42 years but fell to 52 km² in November 2018, the lowest extent observed in the record and concealed by annual means. Wetland monitoring in closed basins should therefore report flooded vegetation alongside open water at sub-annual intervals.

## Methods

![](https://raw.githubusercontent.com/seamusrobertmurphy/map-templates/refs/heads/main/assets/outputs/03-locator-map.png)

*Figure 1. Lake Chilwa basin and its location in Malawi.*

![](03.outputs/PNG/climate-year-lines.png)

*Figure 2. Basin-mean monthly precipitation in each year, 1984 to 2024.*

*Table 1. Temporal coverage of each data stream.*\
*MODIS, Moderate Resolution Imaging Spectroradiometer.*

| <img align="left" width="291" height="1" src="03.outputs/PNG/readme-table-width.png">Data stream | <img align="left" width="1142" height="1" src="03.outputs/PNG/readme-table-width.png">Coverage | <img align="left" width="967" height="1" src="03.outputs/PNG/readme-table-width.png">Gaps |
|--------------------------------------------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| Landsat 4, 5, 7, 8, and 9 | 1984 to 2025; water index time series from all five, annual geomedians from Landsat 5, 7, 8, and 9 | Landsat 7 alone in 2012; no geomedian for 1988, and 1985, 1987, and 1992 incomplete |
| MODIS surface reflectance | Feb 2000 to 2024, combined with Landsat at 16-day steps; January to September 2012 in HISTARFM | 500 m grid cannot resolve the vegetated class |
| Ground truth points | 2011 to 2012; 291 points on six Landsat 7 dates, 20 Feb to 26 Sep 2012 | No image date from June to August 2012 |

![](03.outputs/PNG/sits_endmembers.png)

*Figure 3. Endmember spectra of the four classes.*\
*Lines, median reflectance at the 291 training points; bands, interquartile range.*

*Table 2. Water indices computed from Landsat.*\
*NDWI, Normalised Difference Water Index; MNDWI, Modified Normalised Difference Water Index; AWEIsh, Automated Water Extraction Index, shadow form; WRI, Water Ratio Index; NDPI, Normalised Difference Pond Index; NIR, near infrared; SWIR1 and SWIR2, first and second shortwave infrared.*

| <img align="left" width="178" height="1" src="03.outputs/PNG/readme-table-width.png">Index | <img align="left" width="1630" height="1" src="03.outputs/PNG/readme-table-width.png">Formula | <img align="left" width="593" height="1" src="03.outputs/PNG/readme-table-width.png">Source |
|:-------------------|:-------------------------------------------------------------------------------------------------------------|:----------------------------------------|
| NDWI | (Green - NIR) / (Green + NIR) | McFeeters (1996) |
| MNDWI | (Green - SWIR1) / (Green + SWIR1) | Xu (2006) |
| AWEIsh | Blue + 2.5 x Green - 1.5 x (NIR + SWIR1) - 0.25 x SWIR2 | Feyisa et al. (2014) |
| WRI | (Green + Red) / (NIR + SWIR1) | Shen and Li (2010) |
| NDPI | (SWIR1 - Green) / (SWIR1 + Green) | Lacaux et al. (2007) |

## Results

*Table 3. Validation of each fitted step.*\
*RMSE, root mean square error; cross-v., cross-validation; MODIS, Moderate Resolution Imaging Spectroradiometer; HISTARFM, Highly Scalable Temporal Adaptive Reflectance Fusion Model.*

| <img align="left" width="394" height="1" src="03.outputs/PNG/readme-table-width.png">Step | <img align="left" width="771" height="1" src="03.outputs/PNG/readme-table-width.png">Test | <img align="left" width="154" height="1" src="03.outputs/PNG/readme-table-width.png">n | <img align="left" width="189" height="1" src="03.outputs/PNG/readme-table-width.png">Unit | <img align="left" width="223" height="1" src="03.outputs/PNG/readme-table-width.png">RMSE cross-v. | <img align="left" width="257" height="1" src="03.outputs/PNG/readme-table-width.png">RMSE full model | <img align="left" width="171" height="1" src="03.outputs/PNG/readme-table-width.png">RMSE ratio | <img align="left" width="240" height="1" src="03.outputs/PNG/readme-table-width.png">Theil's U bias |
|:-------------------|:----------------------------------|-----:|:------------|------:|------:|------:|------:|
| HISTARFM | Monthly Landsat view withheld | 7,914,986 | reflectance | 0.0215 |  |  | 0.005 |
| Harmonic MNDWI fit | Whole date withheld | 3,051,669 | MNDWI | 0.0996 | 0.0853 | 1.167 | 0.000 |
| Random forest | Each area as test fold | 291 | probability | 0.201 | 0.187 | 1.079 | 0.001 |
| Random forest | Each date as test fold | 291 | probability | 0.186 | 0.188 | 0.990 | 0.001 |
| Landsat fill | Clear dates under real cloud masks | 3,760 | km² | 24.4 |  |  | 0.009 |
| Landsat fill | Clear view by another satellite within 8 days | 93 | km² | 26.1 |  |  | 0.068 |
| MODIS calibration | One step left out | 226 | km² | 34.6 | 34.1 | 1.017 | 0.000 |
| Water index time series | Late dry-season views removed | 35 | km² | 166.2 | 24.6 | 6.769 | 0.233 |

*Table 4. 2012 class map areas.*\
*Share, flooded vegetation as a percentage of open water and flooded vegetation together.*

| <img align="left" width="472" height="1" src="03.outputs/PNG/readme-table-width.png">Date | <img align="left" width="630" height="1" src="03.outputs/PNG/readme-table-width.png">Open water (km²) | <img align="left" width="944" height="1" src="03.outputs/PNG/readme-table-width.png">Flooded vegetation (km²) | <img align="left" width="354" height="1" src="03.outputs/PNG/readme-table-width.png">Share (%) |
|:----------------|------:|------:|------:|
| 20 February | 1,067 | 574 | 35 |
| 22 February | 1,069 | 570 | 35 |
| 29 March | 1,074 | 517 | 33 |
| 19 April | 1,100 | 458 | 29 |
| 20 May | 1,089 | 416 | 28 |
| 26 September | 996 | 268 | 21 |

![](03.outputs/PNG/sits_2012_class_maps.png)

*Figure 4. 2012 class maps on the HISTARFM images.*\
*HISTARFM, Highly Scalable Temporal Adaptive Reflectance Fusion Model.*

*Table 5. Confusion matrices of the random forest at the 291 training points.*\
*Rows, reference class; columns, mapped class; PA, producer's accuracy; UA, user's accuracy.*

| <img align="left" width="257" height="1" src="03.outputs/PNG/readme-table-width.png">Test fold | <img align="left" width="514" height="1" src="03.outputs/PNG/readme-table-width.png">Reference | <img align="left" width="286" height="1" src="03.outputs/PNG/readme-table-width.png">Open water | <img align="left" width="514" height="1" src="03.outputs/PNG/readme-table-width.png">Flooded vegetation | <img align="left" width="400" height="1" src="03.outputs/PNG/readme-table-width.png">Dry vegetation | <img align="left" width="257" height="1" src="03.outputs/PNG/readme-table-width.png">Bare soil | <img align="left" width="171" height="1" src="03.outputs/PNG/readme-table-width.png">PA (%) |
|:----------------------|:---------------------------------------|--------------:|-----------------------:|-----------------------:|-------------:|-------------:|
| Each area | Open water | 82 | 2 | 1 | 0 | 96.5 |
|  | Flooded vegetation | 3 | 75 | 0 | 1 | 94.9 |
|  | Dry vegetation | 0 | 4 | 66 | 8 | 84.6 |
|  | Bare soil | 0 | 0 | 6 | 43 | 87.8 |
|  | UA (%) | 96.5 | 92.6 | 90.4 | 82.7 |  |
| Each date | Open water | 81 | 3 | 1 | 0 | 95.3 |
|  | Flooded vegetation | 3 | 72 | 2 | 2 | 91.1 |
|  | Dry vegetation | 0 | 4 | 67 | 7 | 85.9 |
|  | Bare soil | 0 | 1 | 5 | 43 | 87.8 |
|  | UA (%) | 96.4 | 90.0 | 89.3 | 82.7 |  |

![](03.outputs/PNG/sits_2012_entropy_maps.png)

*Figure 5. Entropy of the 2012 class maps.*\
*Entropy, 0.0019 when all 500 trees agreed and 1 for an even split among four classes.*

*Table 6. Yearly inundated area of the lake zone from spectral mixture analysis and four water indices, 1984 to 2025.*\
*Threshold, index value above which a pixel was read as water; OW and FV points, share of the open water and flooded vegetation training points read as water; 16-day record, annual mean of the water index time series; Share, percentage of mixture total inundated area; r, Pearson correlation with mixture open water over 38 years; NDWI, Normalised Difference Water Index; MNDWI, Modified Normalised Difference Water Index; AWEIsh, Automated Water Extraction Index, shadow form; WRI, Water Ratio Index; \* *p* ≤ 0.05, \*\* *p* ≤ 0.01, \*\*\* *p* ≤ 0.001, \*\*\*\* *p* ≤ 0.0001.*

| <img align="left" width="524" height="1" src="03.outputs/PNG/readme-table-width.png">Record | <img align="left" width="182" height="1" src="03.outputs/PNG/readme-table-width.png">Threshold | <img align="left" width="262" height="1" src="03.outputs/PNG/readme-table-width.png">OW points (%) | <img align="left" width="262" height="1" src="03.outputs/PNG/readme-table-width.png">FV points (%) | <img align="left" width="202" height="1" src="03.outputs/PNG/readme-table-width.png">Mean (km²) | <img align="left" width="161" height="1" src="03.outputs/PNG/readme-table-width.png">SD (km²) | <img align="left" width="242" height="1" src="03.outputs/PNG/readme-table-width.png">Lowest (km²) | <img align="left" width="262" height="1" src="03.outputs/PNG/readme-table-width.png">Highest (km²) | <img align="left" width="182" height="1" src="03.outputs/PNG/readme-table-width.png">Share (%) | <img align="left" width="121" height="1" src="03.outputs/PNG/readme-table-width.png">*r* |
|:---------------------------|------:|------:|------:|------:|------:|:-------------|:-------------|------:|------:|
| Mixture open water |  |  |  | 1,247 | 234 | 769 (2018) | 1,916 (2023) | 82 |  |
| Mixture flooded vegetation |  |  |  | 280 | 152 | 27 (2024) | 667 (1986) | 18 | -0.197 |
| Mixture total inundated |  |  |  | 1,527 | 252 | 944 (2018) | 1,996 (1991) | 100 | 0.808**** |
| NDWI | 0 | 37.6 | 0.0 | 877 | 437 | 0 (1995) | 1,607 (2024) | 57 | 0.792**** |
| MNDWI | 0 | 98.8 | 27.8 | 1,166 | 243 | 693 (2018) | 1,934 (2023) | 76 | 0.955**** |
| AWEIsh | 0 | 96.5 | 3.8 | 1,105 | 297 | 28 (1995) | 1,872 (2023) | 72 | 0.906**** |
| WRI | 1 | 92.9 | 2.5 | 1,092 | 304 | 9 (1995) | 1,875 (2023) | 72 | 0.904**** |
| MNDWI, 16-day record | 0 | 98.8 | 27.8 | 1,155 | 237 | 621 (2018) | 1,848 (2024) | 76 | 0.959**** |

![](03.outputs/PNG/yearly-record-bars.png)

*Figure 6. Lake Chilwa yearly open water and flooded vegetation, 1984 to 2025.*\
*Tick, MNDWI water area of the same composite; MNDWI, Modified Normalised Difference Water Index.*

![](03.outputs/PNG/record-figure.png)

*Figure 7. Lake Chilwa open water at 16-day steps, 1984 to 2025.*\
*Band, 95% credible interval.*

![](03.outputs/PNG/record-year-lines.png)

*Figure 8. Lake Chilwa open water through each year, 1984 to 2025.*
