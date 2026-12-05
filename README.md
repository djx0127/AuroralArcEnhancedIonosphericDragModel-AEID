# AuroralArcEnhancedIonosphericDragModel-AEID

## Overview

Through the analysis of 14 years of orbital data from 8 satellite formations, this work provides evidence from a dynamics perspective for the extreme auroral-arc charging phenomena observed by satellites including DMSP. A mathematical Auroral-Arc Enhanced Ionospheric Drag (AEID) Model is established to describe the ionospheric drag enhancement.

## Model in Brief

The AEID model attributes the observed drag enhancement to an auroral-arc enhanced ion-drag term acting on the satellite. The ionospheric state (electron and ion temperature, ion and electron density) is taken from IRI-2020 along the reconstructed orbit, and the neutral density is taken from NRLMSISE-00. The retarding force is the sum of an ion drag term, controlled by the satellite potential relative to the ambient plasma, and the neutral drag term. The satellite potential consists of a quiet-time, latitude-dependent term and an auroral-arc increment whose amplitude is modulated by the F10.7 flux and the local ion density through a sigmoid response; a Gaussian in magnetic local time and a sigmoid in magnetic latitude localize the arc increment in the auroral region. Four charging parameters are calibrated by the model optimization scripts described below.

## Repository Structure

```
AEID-Model/
│
├── README.md
├── LICENSE.txt
│
├── DataProcessing/                        
│   ├── DataProcessSTEP1_DataPreparing_Revise.m        # TLE -> orbital decay -> LLA
│   ├── DataProcessSTEP2_SatIRI_DataGenerate_Revise.m  # IRI-2020 + NRLMSISE-00
│   ├── DataProcessSTEP3_LLA2MLAT_Revise.m             # LLA -> MLAT/MLT
│   │
│   ├── TLEDataHandle_SGP4ver.m            
│   ├── TLEelments_Mutation.m             
│   ├── DeletePhaseMutations.m             
│   ├── AllDataCollection_ElemCalc_Final.m 
│   ├── AnalyticalSolution_J2pertur.m      
│   │
│   ├── OrbitPropagation_J2.m              
│   ├── element2eci.m                     
│   ├── eci2ecef_dj.m                      
│   ├── IAUdata.m                          
│   ├── RotX.m, RotY.m, RotZ.m, dRotZ.m  
│   ├── JDAY.m                            
│   └── Kp_to_Ap.m                         
│
├── DataAnalysis/                          
│   ├── CorrelationAnalysis_F107_Allcollection.m  # Drag vs. F10.7
│   ├── CorrelationAnalysis_DstFocus_Allcollection.m  # Drag vs. Dst
│   ├── SingleSat_SRPAnalysis.m            # Solar radiation pressure assessment
│   │
│   ├── SunVectorinECI.m                  
│   ├── TimeNForce_Reranking.m             
│   └── GetDstValue.m                      
│
├── ModelOptimization/                     
│   ├── ParamsOptimizationMainwithLOO.m    # Leave-one-out GA optimization
│   ├── ParamsOptimizationMain_FinalModel.m # Final parameters and metrics
│   ├── ParamsEvaluationAnalysisMain.m     # Parameter sensitivity analysis
│   │
│   ├── ComputeOptimization_Theta_Gradient_Revise.m  
│   └── GetDstValue.m                      
│
└── Dataset/
    ├── TLEData/                           
    │   └── YG-* 01A/B/C.txt
    ├── DstData/
    │   └── DstData_2011to2024.mat
    └── RegressionDataRevise2/             
        ├── YG*_RegressionData.mat        
        ├── YG*_IRIData.mat                
        └── YG*_TLE-IRIData.mat           
```

## Requirements

- MATLAB R2021a or later
- Aerospace Toolbox 
- Statistics and Machine Learning Toolbox
- Signal Processing Toolbox 
- Parallel Computing Toolbox
- Windows, macOS or Linux

## External Dependencies

The four models below are **not** redistributed in this repository. Install each of them and add it to the MATLAB path before running the code.

### AACGM-v2 — geomagnetic coordinates
- Description: Altitude Adjusted Corrected Geomagnetic Coordinates
- Purpose: conversion from geographic latitude/longitude (LLA) to magnetic latitude (MLAT) and magnetic local time (MLT)

### IRI-2020 — ionosphere
- Description: International Reference Ionosphere 2020
- Purpose: electron density, electron/ion temperature and ion composition along the orbit, together with the F10.7 and Kp indices



### SGP4 (SGP4_2.1.1) — orbit propagation
- Description: SGP4 model for near-Earth satellites, implementation by Meysam Mahooti (version 2.1.1)
- Purpose: SGP4 initialization of the TLE at the epoch and recovery of the mean semi-major axis; the mean elements, not the osculating ones, are used for the orbital decay analysis

### NRLMSISE-00 — neutral atmosphere
- Description: NRL Mass Spectrometer and Incoherent Scatter Radar Exosphere model, 2000 version
- Purpose: neutral mass density at the satellite altitude, used for the neutral drag term

## Usage

The workflow is divided into three main stages

### 1. Data processing
```matlab
cd DataProcessing
DataProcessSTEP1_DataPreparing_Revise   % TLE -> maneuver removal -> da/dt -> LLA
DataProcessSTEP2_SatIRI_DataGenerate_Revise   % IRI-2020 + NRLMSISE-00 -> YG*_IRIData.mat
DataProcessSTEP3_LLA2MLAT_Revise        % LLA -> MLAT/MLT -> YG*_TLE-IRIData.mat
```
This pipeline:
- reads the TLE files in `Dataset/TLEData/` and recovers the mean semi-major axis with SGP4;
- removes the maneuver-contaminated segments listed in `DeletePhaseMutations.m`;
- computes the orbital decay rate and the equivalent tangential acceleration;
- interpolates the orbital elements between TLE epochs with the analytic J2 solution and converts them to latitude/longitude/altitude;
- attaches the IRI-2020 ionospheric parameters and the NRLMSISE-00 neutral density;
- converts the geographic coordinates to MLAT/MLT with AACGM-v2.

### 2. Data analysis
```matlab
cd DataAnalysis
CorrelationAnalysis_F107_Allcollection   % drag vs. F10.7 over the full solar cycle
CorrelationAnalysis_DstFocus_Allcollection   % drag vs. Dst
SingleSat_SRPAnalysis                    % solar radiation pressure magnitude check
```

### 3. Model optimization
```matlab
cd ModelOptimization
ParamsOptimizationMainwithLOO            % leave-one-out calibration with a genetic algorithm
ParamsOptimizationMain_FinalModel        % final parameters, DTW/RMSE metrics and figures
ParamsEvaluationAnalysisMain             % sensitivity of the calibrated parameters
```

## Dataset Description

### 1. Raw TLE Data
Source: CelesTrak (https://celestrak.org/). The `Dataset/TLEData/` folder contains the TLE files of the eight formations, three satellites each.

### 2. TLE-IRI Dataset
MATLAB `.mat` format, `Dataset/RegressionDataRevise2/YG*_TLE-IRIData.mat`. Each file contains the structures `Data_A`, `Data_B` and `Data_C`, which include:
- orbit states in TLE intervals and sub-intervals;
- ionospheric parameters in the sub-intervals from the IRI-2020 model;
- neutral density from NRLMSISE-00;
- MLAT/MLT of every sub-interval point.

## Citation

If you use this repository, please cite:

Ding J., et al. 2026. Auroral-arc Enhanced Ionospheric Drag Model via Satellite Orbit Decay Analysis across a Full Solar Cycle. *Space Weather*, under review.

## External Tool Citations

If you use this repository, please also cite the external models it relies on.

### AACGM-v2
Shepherd, S. G. (2014). Altitude-adjusted corrected geomagnetic coordinates: Definition and functional approximations. *Journal of Geophysical Research: Space Physics*, 119(9), 7501–7521.

### IRI-2020
Bilitza, D., et al. (2022). The International Reference Ionosphere model: A review and description of an ionospheric benchmark. *Reviews of Geophysics*, 60, e2022RG000792. https://doi.org/10.1029/2022RG000792

## Contact

For questions or collaborations, please contact the author Jixin Ding (djx0127@buaa.edu.cn; djx0127@163.com).
