# Mapping intra- and inter-annual dynamics of open water and flooded vegetation at Lake Chilwa, Malawi, using Landsat and MODIS time-series fusion and participatory mapping

## Abstract

Inland wetlands are among Earth's most threatened ecosystems, yet tracking their rapid hydro-ecological shifts remains a persistent remote sensing challenge. Across sub-Saharan Africa, where wetlands sustain rural populations and vital fisheries, optical water indices systematically miss water beneath emergent reeds ("flooded vegetation"). Cloud cover and sensor failures interrupt the optical record, and limited access leaves ground-truth data scarce. In Malawi's Lake Chilwa, a shallow, closed-basin Ramsar site supplying 20% of the national fish catch, this observational limitation undermines fisheries governance and contributes to conflict during lake recessions. This study addressed the limitation by integrating multi-sensor spatiotemporal time-series fusion with participatory mapping from migrant fishers to reconstruct Lake Chilwa's inundation dynamics (1984–2025). Landsat and MODIS observations were assimilated by Kalman filtering into a 16-day open-water record. The Highly Scalable Temporal Adaptive Reflectance Fusion Model reconstructed the 2012 Landsat 7 imagery, addressing the data gap from sensor failure. A random forest classifier, incorporating spectral mixture analysis and trained on 153 reference points, delineated open water, flooded vegetation, dry vegetation, and bare soil. The classifier achieved an overall accuracy of 98.0% and a producer's accuracy of 100% for flooded vegetation. The Modified Normalised Difference Water Index, which maps water where it exceeds zero, reached a producer's accuracy of only 17% for that class. Open water averaged 1,163 km² over 42 years but fell to 52 km² in November 2018, the lowest extent observed in the record and concealed by annual means. Open-water extent underestimated total inundated area by a mean of 44% in annual spectral mixture analysis (1984–2024) and by 23%–32% in the six 2012 class maps, both probably lower bounds. Wetland monitoring in closed basins should therefore report flooded vegetation alongside open water at sub-annual intervals.

## Methods

![](https://raw.githubusercontent.com/seamusrobertmurphy/map-templates/refs/heads/main/assets/outputs/03-locator-map.png)

*Figure 1. Lake Chilwa basin and its location in Malawi.*

![](03.outputs/PNG/climate-year-lines.png)

*Figure 2. Basin-mean monthly precipitation in each year, 1984 to 2024.*

*Table 1. Temporal coverage of each data stream.*\
*MODIS, Moderate Resolution Imaging Spectroradiometer.*

| Data stream | Coverage | Gaps |
| --- | --- | --- |
| Landsat 4, 5, 7, 8, and 9 | 1984 to 2025; 16-day record from all five, annual composites from Landsat 5 and 8 | Landsat 7 alone from 18 Oct 2011 to 25 Mar 2013; annual composites absent for 1985, 1988, 2002 and 2012 |
| MODIS surface reflectance | Feb 2000 to 2024, combined with Landsat at 16-day steps | 500 m grid cannot resolve the vegetated class |
| Ground truth points | 2011 to 2012; 153 points on six Landsat 7 dates, 20 Feb to 26 Sep 2012 | No image date from June to August 2012 |
| Participatory and interview record | 2011 to March 2014 | Continuous |
| Climate reanalysis and satellite | 1984 to 2024, 492 monthly steps | Continuous |

![](03.outputs/PNG/fig07_sma_endmembers.png)

*Figure 3. Endmember spectra and open-water fraction in 2023 and 2018.*

*Table 2. Water indices computed from Landsat.*\
*NDWI, Normalised Difference Water Index; MNDWI, Modified Normalised Difference Water Index; AWEIsh, Automated Water Extraction Index, shadow form; WRI, Water Ratio Index; NDPI, Normalised Difference Pond Index; NIR, near infrared; SWIR1 and SWIR2, first and second shortwave infrared.*

| Index | Formula | Source |
| :--- | :--- | :--- |
| NDWI | (Green - NIR) / (Green + NIR) | McFeeters (1996) |
| MNDWI | (Green - SWIR1) / (Green + SWIR1) | Xu (2006) |
| AWEIsh | Blue + 2.5 x Green - 1.5 x (NIR + SWIR1) - 0.25 x SWIR2 | Feyisa et al. (2014) |
| WRI | (Green + Red) / (NIR + SWIR1) | Shen and Li (2010) |
| NDPI | (SWIR1 - Green) / (SWIR1 + Green) | Lacaux et al. (2007) |

## Results

*Table 3. Held-out validation of each fitted step.*\
*RMSE, root mean square error; cross-v., cross-validation; MODIS, Moderate Resolution Imaging Spectroradiometer; HISTARFM, Highly Scalable Temporal Adaptive Reflectance Fusion Model.*

| Step | Held-out test | n | Unit | RMSE cross-v. | RMSE full model | RMSE ratio | Theil's U bias |
| :--- | :--- | ---: | :--- | ---: | ---: | ---: | ---: |
| Landsat fill | Clear dates under real cloud masks | 3,760 | km² | 24.4 |  |  | 0.009 |
| Landsat fill | Clear view by another satellite within 8 days | 93 | km² | 26.1 |  |  | 0.068 |
| MODIS calibration | One step left out | 226 | km² | 34.6 | 34.1 | 1.017 | 0.000 |
| Sixteen-day record | Late dry-season views removed | 35 | km² | 166.2 | 24.6 | 6.769 | 0.233 |
| Harmonic MNDWI fit | Whole date withheld | 3,051,669 | MNDWI | 0.0996 | 0.0853 | 1.167 | 0.000 |
| HISTARFM | Monthly Landsat view withheld | 7,914,986 | reflectance | 0.0215 |  |  | 0.005 |
| Random forest | Each area left out | 153 | probability | 0.130 | 0.087 | 1.490 | 0.014 |
| Random forest | Each date left out | 153 | probability | 0.096 | 0.073 | 1.312 | 0.001 |

![](03.outputs/PNG/record-figure.png)

*Figure 4. Lake Chilwa open water at 16-day steps, 1984 to 2025.*\
*Band, 95% credible interval.*

![](03.outputs/PNG/record-year-lines.png)

*Figure 5. Lake Chilwa open water through each year, 1984 to 2025.*

![](03.outputs/PNG/fig04_inundation_hydrograph.png)

*Figure 6. Lake Chilwa inundation fractions and Landsat scenes, 1984 to 2024.*

*Table 4. Random forest accuracy by input set, each area left out in turn.*\
*OA, overall accuracy; CI, confidence interval; κ, Cohen's kappa; FV, flooded vegetation; PA, producer's accuracy; UA, user's accuracy; RMSE, root mean square error of the class probabilities.*

| Input set | Inputs | OA (%) | 95% CI | κ | FV PA (%) | FV UA (%) | RMSE | RMSE ratio | Theil's U bias |
| :--- | ---: | ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Bands + indices + fractions | 11 | 98.0 | [94.4 ± 99.6] | 0.97 | 100.0 | 97.6 | 0.130 | 1.490 | 0.014 |
| Bands + fractions | 8 | 98.0 | [94.4 ± 99.6] | 0.97 | 97.6 | 97.6 | 0.140 | 1.511 | 0.013 |
| Bands + indices | 9 | 96.7 | [92.5 ± 98.9] | 0.96 | 100.0 | 93.2 | 0.132 | 1.692 | 0.019 |
| Bands | 6 | 94.8 | [90.0 ± 97.7] | 0.93 | 95.1 | 97.5 | 0.154 | 1.609 | 0.012 |
| Indices + fractions | 5 | 93.5 | [88.3 ± 96.8] | 0.91 | 97.6 | 90.9 | 0.168 | 1.188 | 0.008 |
| Indices | 3 | 91.5 | [85.9 ± 95.4] | 0.89 | 97.6 | 90.9 | 0.175 | 1.281 | 0.008 |
| Fractions | 2 | 70.6 | [62.7 ± 77.7] | 0.61 | 92.7 | 79.2 | 0.320 | 1.098 | 0.007 |
| MNDWI alone | 1 | 68.0 | [60.0 ± 75.3] | 0.57 | 82.9 | 75.6 | 0.352 | 1.101 | 0.008 |

*Table 5. Correlation among the water indices, 1984 to 2024.*\
*r, Pearson correlation of basin-mean annual values.*

|  | NDWI | MNDWI | AWEIsh | WRI | NDPI |
| :--- | ---: | ---: | ---: | ---: | ---: |
| NDWI | 1.00 | 0.42 | 0.74 | 0.71 | -0.42 |
| MNDWI | 0.42 | 1.00 | 0.55 | 0.82 | -1.00 |
| AWEIsh | 0.74 | 0.55 | 1.00 | 0.64 | -0.55 |
| WRI | 0.71 | 0.82 | 0.64 | 1.00 | -0.82 |
| NDPI | -0.42 | -1.00 | -0.55 | -0.82 | 1.00 |

*Table 6. Confusion matrices of the random forest at the 153 training points.*\
*Rows, reference class; columns, mapped class; PA, producer's accuracy; UA, user's accuracy.*

| Left out | Reference | Open water | Flooded vegetation | Dry vegetation | Bare soil | PA (%) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| Each area | Open water | 40 | 0 | 0 | 0 | 100.0 |
|  | Flooded vegetation | 0 | 41 | 0 | 0 | 100.0 |
|  | Dry vegetation | 0 | 0 | 35 | 2 | 94.6 |
|  | Bare soil | 0 | 1 | 0 | 34 | 97.1 |
|  | UA (%) | 100.0 | 97.6 | 100.0 | 94.4 |  |
| Each date | Open water | 40 | 0 | 0 | 0 | 100.0 |
|  | Flooded vegetation | 0 | 40 | 1 | 0 | 97.6 |
|  | Dry vegetation | 0 | 0 | 36 | 1 | 97.3 |
|  | Bare soil | 0 | 0 | 0 | 35 | 100.0 |
|  | UA (%) | 100.0 | 100.0 | 97.3 | 97.2 |  |

*Table 7. 2012 class map areas against the 16-day record.*\
*OW, open water; FV, flooded vegetation; CI, credible interval.*

| Date | Map OW (km²) | Map FV (km²) | FV share (%) | Record OW (km²) | Record 95% CI |
| :--- | ---: | ---: | ---: | ---: | :--- |
| 20 February | 1,090 | 492 | 31 | 1,091 | [1,045 ± 1,136] |
| 22 February | 1,087 | 501 | 32 | 1,091 | [1,045 ± 1,136] |
| 29 March | 1,090 | 441 | 29 | 1,096 | [1,056 ± 1,135] |
| 19 April | 1,109 | 400 | 27 | 1,104 | [1,069 ± 1,140] |
| 20 May | 1,091 | 395 | 27 | 1,100 | [1,066 ± 1,135] |
| 26 September | 1,057 | 314 | 23 | 980 | [945 ± 1,015] |

![](03.outputs/PNG/histarfm_2012_class_maps.png)

*Figure 7. 2012 class maps on the HISTARFM images.*\
*HISTARFM, Highly Scalable Temporal Adaptive Reflectance Fusion Model.*

![](03.outputs/PNG/histarfm_2012_entropy_maps.png)

*Figure 8. Entropy of the 2012 class maps.*\
*Entropy, 0 when all 500 trees agreed and 1.39 for an even split among four classes.*
