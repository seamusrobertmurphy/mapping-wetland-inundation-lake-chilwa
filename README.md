# Mapping intra- and inter-annual dynamics of open water and flooded vegetation at Lake Chilwa, Malawi, using Landsat and MODIS time-series fusion and participatory mapping

## Abstract

Inland wetlands are among Earth's most threatened ecosystems, yet tracking their rapid hydro-ecological shifts remains a persistent remote sensing challenge. Across sub-Saharan Africa, where wetlands sustain rural populations and vital fisheries, optical water indices systematically miss water beneath emergent reeds ("flooded vegetation"). Cloud cover, sensor failures, and limited access also leave ground-truth validation scarce. In Malawi's Lake Chilwa, a shallow, closed-basin Ramsar site supplying 20% of the national fish catch, this observational limitation undermines fisheries governance and contributes to conflict during lake recessions. This study addressed the limitation by integrating multi-sensor spatiotemporal time-series fusion with participatory mapping from migrant fishers to reconstruct Lake Chilwa's inundation dynamics (1984–2024). Landsat and MODIS observations were assimilated by Kalman filtering into a 16-day open-water record. The Highly Scalable Temporal Adaptive Reflectance Fusion Model reconstructed the 2012 Landsat 7 pixels missing because of scan-line corrector failure and cloud. A random forest classifier, incorporating spectral mixture analysis and trained on 153 reference points, delineated open water, flooded vegetation, dry vegetation, and bare soil. The classifier achieved an overall accuracy of 98.0% and a producer's accuracy of 100% for flooded vegetation. The Modified Normalised Difference Water Index, which maps water where it exceeds zero, reached a producer's accuracy of only 17% for that class. Open water averaged 1,153 km² over 41 years but fell to 48 km² in November 2018, the lowest extent observed in the record and concealed by annual means. Open-water extent underestimated total inundated area by a mean of 44% in annual spectral mixture analysis (1984–2024) and by 23%–32% in the six 2012 class maps, both lower bounds. Wetland monitoring in closed basins should therefore report flooded vegetation alongside open water at sub-annual intervals.

**Field data collection summary.**

| Component | n | Description |
|:---|---:|:---|
| Key informant interviews | 45 | Village leaders, camp chairmen, BVC members, Fisheries officers |
| Focus group discussions | 18 | Seine-net, gill-net, processors, boat owners, traders, cooperative leaders |
| Districts | 3 | Zomba, Phalombe, Machinga |
| Georeferenced sites | 23 | Fishing camps, landing sites, processing areas |
| Beach Village Committees | 53 | Aligned to Group Village Headmen |
| Fisheries Associations | 6 | Aligned to Traditional Authorities |

**Table 1.** Temporal coverage of each data stream, with the gaps that limited cross-sensor comparison. From 18 October 2011 to 25 March 2013 Landsat 7 was the only Landsat satellite imaging the basin, and the sixteen-day record filled that interval mainly with MODIS calibrated to Landsat.

| Data stream | Coverage | Gaps |
|----|----|----|
| Landsat 4, 5, 7, 8 and 9 | 1984 to 2024; 16-day record from all five, annual composites from Landsat 5 and 8 | Landsat 7 alone from 18 Oct 2011 to 25 Mar 2013; annual composites absent for 1985, 1988, 2002 and 2012 |
| MODIS surface reflectance | Feb 2000 to 2024, combined with Landsat at 16-day steps | 500 m grid cannot resolve the vegetated class |
| Sentinel-1 C-band | 2015 to 2024, monthly composites | 2016 absent; 2014 scenes too few to composite |
| ALOS PALSAR L-band | 2007 to 2010, 2015 to 2024 | 2011 to 2014 absent between the two missions |
| Envisat ASAR | 16 Nov 2011 to 15 Mar 2012, 7 usable dates on 2 tracks | Mission ended 8 Apr 2012 |
| Ground truth points | 2011 to 2012; 153 points on six Landsat 7 dates, 20 Feb to 26 Sep 2012 | No image date from June to August 2012 |
| Participatory and interview record | September 2012 to March 2014 | Continuous |
| Climate reanalysis and satellite | 1984 to 2024, 492 monthly steps | Continuous; TerraClimate and SPEI end December 2024 |

![](https://raw.githubusercontent.com/seamusrobertmurphy/map-templates/refs/heads/main/assets/outputs/03-locator-map.png)

*Locator map: site area at 1:4,000,000 and 1:150,000 scales*

![](03.outputs/PNG/SNAP-processing.png)

![](03.outputs/PNG/RADAR-render.png)

![](03.outputs/PNG/fig03_sensor_availability.png)

*Optical and radar scene availability over the Lake Chilwa basin, 1984 to 2024. Landsat carries the record from 1984; Sentinel-1 C-band adds dense coverage from 2015, lifting annual scene counts from roughly 15 in the Landsat-only era to about 145 in the last decade.*

| Index | Formula | Lake Chilwa Application |
|:---|:---|:---|
| NDWI<br>(McFeeters, 1996) | (Green - NIR) / (Green + NIR) | The original water index, sensitive to deep open water but prone to false negatives in turbid, shallow, or vegetated conditions because suspended sediment and vegetation raise NIR reflectance; the baseline against which the others are compared. |
| MNDWI<br>(Xu, 2006) | (Green - SWIR1) / (Green + SWIR1) | Substitutes SWIR for NIR, improving discrimination of water from built-up and bare-soil surfaces; the strongest single optical index for turbid water, though it fails beneath emergent vegetation and requires adaptive thresholding in saline systems. |
| AWEIsh<br>(Feyisa et al., 2014) | Blue + 2.5 x Green - 1.5 x (NIR + SWIR1) - 0.25 x SWIR2 | A five-band combination optimised for shadow suppression and complex-landscape discrimination; outperforms simpler indices where topographic or shadow effects confound classification but offers no clear advantage in shallow vegetated wetlands. |
| WRI<br>(Shen and Li, 2010) | (Green + Red) / (NIR + SWIR1) | A ratio index that suppresses cloud and shadow noise effectively; competitive in bare-soil landscapes but vulnerable to inflation from suspended sediment in the red band, and untested in endorheic systems. |
| NDPI<br>(Lacaux et al., 2007) | (SWIR1 - Green) / (SWIR1 + Green) | Designed for temporary pond detection in semi-arid Africa using SPOT-5 data; the algebraic inverse of MNDWI, sensitive to the water-vegetation boundary where other indices fail, most appropriate for Lake Chilwa’s seasonal vegetated margins but weaker in deep or turbid water. |

![](03.outputs/PNG/fig07_sma_endmembers.png)

*Image-derived spectral endmembers and the fractions they resolve. (a) Median surface-reflectance spectrum of each of the four endmembers, drawn from spectrally pure pixels of the 2020 dry-season Landsat composite. (b, c) Sub-pixel open-water fraction for a wet year, 2023, and a recession year, 2018, within the self-derived basin boundary.*

![](03.outputs/PNG/training_points_chilwa_2012_sitemap.png)

*Ground truth points by class and image date, Lake Chilwa, 2012. UTM, Universal Transverse Mercator.*

![](03.outputs/PNG/record-figure.png)

*Lake Chilwa open water at sixteen-day steps, 1984 to 2024. The band is the ninety-five per cent credible interval, and its width is as much the result as the line: narrow where the dense coarse stream observes every step, wide through the 1980s and 1990s where Landsat alone supplies about four usable observations a year.*

![](03.outputs/PNG/fig04_inundation_hydrograph.png)

**Figure 1.** Reconstructed inundation of the Lake Chilwa basin, 1984 to 2024. (a) Basin-mean open-water and emergent, flooded-vegetation fractions from spectral mixture analysis, with the record mean, the principal recession troughs, and the 2023 to 2024 refill marked. (b) Usable Landsat scenes per year, the sampling density behind each annual estimate.

![](03.outputs/PNG/fig05_index_performance.png)

**Figure 2.** Spectral-index behaviour, 1984 to 2024. (a) Standardised annual anomalies of the five water indices against the spectral-mixture open-water record. (b) Pearson correlation of each index with that record; WRI and MNDWI track inundation most closely, and NDPI is the inverse of MNDWI.

**Table 2.** Pairwise Pearson correlation among the five water indices, basin-mean annual values, 1984 to 2024. NDPI is the exact inverse of MNDWI.

|        |  NDWI | MNDWI | AWEIsh |   WRI |  NDPI |
|:-------|------:|------:|-------:|------:|------:|
| NDWI   |  1.00 |  0.31 |   0.75 |  0.66 | -0.31 |
| MNDWI  |  0.31 |  1.00 |   0.54 |  0.76 | -1.00 |
| AWEIsh |  0.75 |  0.54 |   1.00 |  0.59 | -0.54 |
| WRI    |  0.66 |  0.76 |   0.59 |  1.00 | -0.76 |
| NDPI   | -0.31 | -1.00 |  -0.54 | -0.76 |  1.00 |

![](03.outputs/PNG/fig06_sar_seasonality.png)

**Figure 3.** SAR dynamics of the Lake Chilwa basin. (a) Sentinel-1 monthly climatology of VV and VH backscatter and the derived water fraction, 2015 to 2024. (b) Sentinel-1 monthly water fraction through the record, showing the 2023 to 2024 step-up. (c) ALOS PALSAR L-band annual HH and HV backscatter and their difference, the double-bounce term sensitive to flooded vegetation.

![](03.outputs/PNG/socio-hydrological-causal-loop.png)

*The Lake Chilwa water-society coupling: a signed causal-loop structure. Lake level is driven exogenously by climate; society couples to the system through the fishery it exploits and through anticipatory out-migration that leads the satellite record by about three months. The proposed model formalises these signed links.*
