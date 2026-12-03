# Temperature-Dependent Coupled Electro-Thermal Battery Model for Electric Vehicles

MATLAB/Simulink code of the MSc thesis **"Temperature-Dependent Coupled Electro-Thermal Equivalent Circuit Model for Li-Ion Batteries in Electric Vehicle Applications"** (MS in Electrical and Power Engineering, ADA University – The George Washington University, 2026).

**Author:** Firangiz Humbatova
**Supervisor:** Dr. Burcu Ramazanli

## Overview

The repository contains the complete workflow used in the thesis:

- **Parameter identification** of a second-order RC (2RC) equivalent circuit model from HPPC tests at 25, 10, 0, −10 and −20 °C, with an own per-pulse fit (OCV fixed, 60 s relaxation window) and lookup tables over 21 SOC points.
- **Arrhenius analysis** of the resistances and extension of the tables to −30…50 °C.
- **Thermal parameters:** thermal resistance identified from the cooling curves in the rest periods of the dataset.
- **Bidirectionally coupled Simulink model:** the circuit generates heat, a lumped thermal model computes the cell temperature, and the temperature updates the circuit parameters at every time step.
- **Validation** on UDDS, HWFET, LA92 and US06 drive cycles, including a comparison with an uncoupled model.
- **SOC estimation** with an extended Kalman filter (EKF) using four temperature inputs.

## Main results

| Quantity | Result |
|---|---|
| Terminal-voltage RMSE, UDDS, 25 °C to 0 °C | 11–24 mV (0.30–0.65 %) |
| Cell-temperature RMSE, UDDS, all temperatures | < 0.5 °C |
| Coupled vs. uncoupled, cell temperature (4 cycles × 5 temperatures) | coupled more accurate in 20 / 20 cases |
| EKF SOC RMSE, model temperature vs. measured temperature | within 0.4 percentage points |

## Requirements

- MATLAB with Simulink, Simscape Battery and Powertrain Blockset (Equivalent Circuit Battery block)
- The public **Panasonic 18650PF Li-ion Battery Data** set (not included in this repository): P. Kollmeyer, Mendeley Data, 2018, doi: [10.17632/wykht8y7tg.1](https://doi.org/10.17632/wykht8y7tg.1)

## Folder structure

```
Master Thesis/
├── Panasonic 18650PF Data/          ← dataset, downloaded separately (not in this repository)
└── <this repository>/
    ├── Codes/                       ← all MATLAB scripts and thesis_paths.m
    ├── Model/                       ← Battery_equivalent_Circuit.slx
    └── Results/                     ← .mat and .xlsx results of the thesis (included)
```

All folders are defined in `Codes/thesis_paths.m`, relative to the location of the scripts. By default, the dataset is expected in a folder named `Panasonic 18650PF Data` next to the repository folder. If you store the data elsewhere, change only the line `P.data = …` in `thesis_paths.m`. The `Results` folder is created automatically if it does not exist.

## Precomputed results

The `Results/` folder already contains the files used in the thesis, so the results can be inspected without running any script or downloading the dataset:

| File | Content |
|---|---|
| `battery_parameters.xlsx` | All pulse fits and the identified OCV, R0, R1, C1, τ1, R2, C2, τ2 tables |
| `hppc_ecm_multiT.mat` | Parameter tables (21 SOC × 5 temperatures) in the `ecm(2)` object |
| `hppc_ecm_arrhenius.mat` | Tables extended to −30…50 °C (used by the Simulink model) |
| `thermal_params.mat` | R_th, C_th, step size and thermal gains g1, g2 |
| `udds_validation_summary.xlsx` / `udds_validation_results.mat` | Validation of the coupled model on UDDS |
| `coupling_all_summary.xlsx` / `coupling_all_results.mat` | Coupled vs. uncoupled model, four drive cycles × five temperatures |
| `ekf_summary.xlsx` / `ekf_results.mat` | SOC estimation errors of the four EKF versions |

With these files, the later steps can also be run directly: for example, step 6 needs only `hppc_ecm_arrhenius.mat` and `thermal_params.mat` (plus the drive-cycle data). Running a step again overwrites its files in `Results/`.

## Scripts and run order

Run MATLAB with `Codes/` as the current folder and execute the scripts in the order of their step numbers. Each step saves the files that the next step needs in `Results/`.

| Step | Script | Purpose | Output files |
|---|---|---|---|
| – | `thesis_paths.m` | Defines all folders (data, model, results) | – |
| – | `OCV_check.m` | Diagnostic: coverage of the HPPC logs, SOC from the amp-hour counter vs. logged current | figures only |
| 2 | `step2_multiT_HPPC_final_customized_fit.m` | Merges HPPC and dis5_10p logs, computes SOC and OCV, fits every pulse with the 2RC model, builds the tables and the `ecm(2)` object, checks R0 against ΔV/I | `hppc_ecm_multiT.mat`, `battery_parameters.xlsx` |
| 3 | `step3_arrhenius_fit.m` | Arrhenius fit of R0, R1, R2 at every SOC breakpoint | `arrhenius_results.xlsx` |
| 4 | `step4_arrhenius_check_tables.m` | Extends the tables to −30…50 °C (17 temperatures) | `hppc_ecm_arrhenius.mat` |
| 5 | `step5_Thermalgains_Rth_from_pauses.m` | Thermal resistance from the cooling curves; thermal gains g1, g2 | `thermal_params.mat` |
| 6 | `step6_udds_validation_alltemp.m` | Coupled model on UDDS at five temperatures; voltage and temperature errors | `udds_validation_results.mat`, `udds_validation_summary.xlsx` |
| 6b | `step6b_drive_cycle_and_uncoupling_comparison.m` | Coupled vs. uncoupled model on UDDS, HWFET, LA92 and US06 at five temperatures, with a resistance scaling test; saves after every run and can resume | `coupling_all_results.mat`, `coupling_all_summary.xlsx` |
| 7 | `step7_ekf_soc_estimation.m` | EKF SOC estimation with four temperature inputs (fixed 25 °C, chamber, measured, model) | `ekf_results.mat`, `ekf_summary.xlsx` |

Steps 4–7 load everything they need from `Results/`, so MATLAB can be restarted between steps.

## Simulink model

`Model/Battery_equivalent_Circuit.slx` contains the Equivalent Circuit Battery block and the thermal loop:

- **Solver:** fixed-step, ode4 (Runge–Kutta), step size 0.1 s. The thermal gains g1 and g2 are computed for this step size, so a variable-step solver must not be used.
- **Thermal loop:** Ploss_Delay (Unit Delay) → Gain g2 → Sum → dT_Delay (Unit Delay) → Gain g1; the cell temperature is T_amb + ΔT. The Gain blocks must contain the variable names `g1` and `g2`.
- The scripts load the values from `thermal_params.mat` and set the ambient temperature (`T_amb`) and the initial temperature rise (`dT_Delay`) for each test automatically.

## Citation

If you use this code, please cite the thesis and the dataset:

```
F. Humbatova, "Temperature-Dependent Coupled Electro-Thermal Equivalent Circuit Model
for Li-Ion Batteries in Electric Vehicle Applications," MSc thesis,
ADA University – The George Washington University, 2026.

P. Kollmeyer, "Panasonic 18650PF Li-ion Battery Data," Mendeley Data, V1, 2018,
doi: 10.17632/wykht8y7tg.1.
```

The dataset is not redistributed here; please download it from the original source and follow its license terms.
