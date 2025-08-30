Rangel et al.  | “Individual metabolism drives alterations in net ecosystem calcification under ocean acidification and warming”

Link: “https://github.com/racine-rangel/Sitka-NEC”

Authors: Racine E. Rangel, Kristy J. Kroeker, M.E.S. Bracken, Luke P. Miller, and Cascade J. B. Sorte

Contact: Racine E. Rangel (raciner@uci.edu | racine.rangel@gmail.com)

Info: This repository contains the code and datasets used in the above listed manuscript. We conducted a 6-month long factorial field manipulation of pH and temperature in 14 tide pools in Sitka, Alaska, USA from March 2019 - September 2019. We measured effects of the pH and temperature manipulations on ecosystem-level function. We identified two pathways that led to shifts in ecosystem function: 1) Individual mussel (M. trossulus) metabolism, and 2) Population-level (mussel abundance) that influenced the ecosystem function of net ecosystem calcification (NEC). 


Funding:

Contents: 2 R scripts
Data: 7 data files


Data Files: Columns | Descriptions:

MusselAbundance_Complete.csv - All temperature (°C)
SampleID | Water sample ID, Date | Date of sample, Month | When sampling took place, Year | When sampling took place, DayNight | If sample was taken during day or nighttime, OnOff | If treatments were on or off, Timepoint_Water | # during each sampling event when water was collected, Completed | If there were 3 timepoints or not, MissingT | What timepoints is missing if incomplete, Pool | Tidepool #, Treatment | Manipulation treatment, Heat | If pool had a heat treatment, CO2 | If pool had a pH treatment, SA | surface area of the tidepools (m2), Volume | volume of pools (m3), DeltaVolume | Change in volume after each water sampling, Time.water.collected | Time water collected, Temp | YSI Temperature °C, HannapH_raw | Raw Hanna pH (mv), Salinity | in ppt, DO | Dissolved Oxygen (mg/L), Light | Light in pools, HannapH | Total scale pH, Raw.TA | Raw uncorrected TA, CorrectedTA | Offsett TA (molkg-1), CorrectedNN | Corrected Nutrients, CorrectedNitrite , CalculatedNitrate , Phosphate, NH4 | Ammonium, Date_Time | Date and time when water sample collected, TADeltaTime | Change in TA over sampling timepoints, DeltaTime | Change in time between sampling timepoints, DeltaNN | Change in nutrients, DeltaNH4 | Change in Ammonium, DeltaPO | Change in phosphate, DeltapH | Change in pH, DeltaTA_N_Norm, | Change in salinity normalized TA, NEC.mmol.m2.hr | net ecosystem calcification, Timepoint | Month timepoint, minTemp | minimum pool temperature °C, MaxTemp | Maximum pool temperature, RangeTemp | Range of pool temperatures, MedianTemp | Median pool temperature, AvgTemp | Average pool temperatures, DailyAvgTemp | Daily average pool temperatures, VarTemp | Variance of pool temperatures, SDTemp, Standard deviation of pool temperatures, Low90 | 90th percentile minimum temperatures, Low95 | 95th percentile of minimum temperatures, Low99 | 99th percentile of minimum temperatures, Low10 | 10th percentile minimum temperatures, DailyMaxTemp | Daily average pool temperatures, Low90daymax, 90th percentile daily average maximum of pool temperatures, Daily95MaxTemp | Daily average 95th percentile maximum pool temperatures, Low99daymax | 99th percentile of daily maximum pool temperatures, DailyminTemp | Daily minimum pool temperatures, DailyRangeTemp | Daily range of pool temperatures, Percent | percent cover of mussels (%)

MusselMR_Complete.csv
Same headers as MusselAbundance_Complete.csv + MO2 | Mytilus trossulus mass-specific oxygen consumption (mgO2gL)

MusselWater_Complete.csv - Used to make Supplementary Figure 4
Same headers as MusselAbundance_Complete.csv - Percent. Added to this sheet: CO2sea | CO2 concentration (mmol/kg), pCO2 | CO2 partial pressure (uatm), DIC | Dissolved Inorganic Carbon (mmol/kg) | OmegaAragonite | Saturation state of aragonite in pools, OmegaCalcite | Saturation state of calcite in pools. 

Community_Long_MonthMusselsTogetherNEC.csv - Used to make Supplementary Figure 2
Month | Month of community survey, Date | Date of survey, Pool | Pool number surveyed, Species | Species ID, Percent | Percent cover of species (%), Treatment | Manipulation treatment

Community_Meta_MonthMusselsTogetherNEC.csv - Used to make Figure 1B
Species | Species ID, Month | Month of community survey, total_percent_cover | total amount of cover in each pool for specific species, num_pools | number of pools per treatment averaged, sd_percent_cover | standard deviation of species percent cover, avg_percent_cover | average percent cover for each species, Treatment | Manipulation treatment

FullTempDetidedDaytime_ALL_Treatment.csv & FullTempDetidedDaytime_ALL_Treatment.csv - PCA
month | Month | PoolName | Pool | minTemp | MaxTemp | RangeTemp | MedianTemp | AvgTemp | DailyAvgTemp | VarTemp | SDTemp | Low90 | Low95 | Low99 | Low10 | DailyMaxTemp | Low99maxTemp | DailyminTemp | DailyRangeTemp | DayNight | Treatment



