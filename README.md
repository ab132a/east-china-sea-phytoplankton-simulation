# Multi-Group Phytoplankton Community Simulation System — Northern East China Sea

Research software for simulating seasonal succession of phytoplankton community structure in the surface layer of the northern East China Sea (124.5–127.0°E, 31.5–32.5°N).

## Model
- Zero-dimensional ecological box model (10 m box depth), 6-minute time steps, 10-year climatological spin-up
- Five phytoplankton groups: diatoms, dinoflagellates, Synechococcus, Prochlorococcus, cryptophytes
- Micro- and mesozooplankton grazing; DIN, DIP, DSi, PON, POP, and BSi pools
- Forcing: WOA23 climatology, ERA5 radiation, CMEMS mixed-layer depth and satellite chlorophyll

## System
Browser front end + Python back end: environmental input, parameter configuration, ecological process control, diagnostics, plotting, sensitivity analysis, and results export. Core model code in MATLAB/Python with NetCDF data pipelines.

## This repository
Niche response-curve analysis for the five groups (temperature, light, nutrients) with plotting code and figures, plus first-round seasonal simulation output being validated against field observations.
