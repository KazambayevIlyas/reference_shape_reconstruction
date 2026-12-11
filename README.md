# Reference-shape reconstruction of open-channel velocity: code and data

**Version 1.1.2**

Data, code and results for the article *Hybrid Sensor Fusion Framework for Continuous Velocity Field Reconstruction in Open Trapezoidal Channels Using Doppler Flowmeters and Reference-Derived Reconstruction Coefficients* (MDPI *Sensors*).

Four POTOK-100F Doppler flowmeters (D1–D4) recorded velocity every 10 min in a concrete trapezoidal irrigation channel in Zhambyl Region, Kazakhstan (bottom width 47.6 m). Reference velocities were measured with a GMCM-1 current meter on 7 April 2025 (calibration) and 12 June 2025 (validation).

Version 1.1 adds:
- a database-level audit based on a redacted MySQL snapshot;
- a robustness check with the MAD filtering stage disabled.

Version 1.1.1 adds sample counts and uncertainty information to Figures 13 and 14: GMCM-1 permissible-error bars, the minimum–maximum of the validation records, and exact bootstrap 95% confidence intervals (MAPE and RMSE in Figure 14; mean two-fold error in Figure 13b).

Version 1.1.2 redraws Figure 5 from the record after correction of the D4 database field-mapping error (stage S2) and removal of values outside the instrument range (stage S3), on a linear velocity axis, and presents the field-mapping error separately (Appendix B of the article): Figure B1 (`FigB1_field_mapping`) and Table B1 (`tables/tableB1_field_mapping.csv`).

All numerical results of version 1.0 are unchanged.

## Method in brief

1. **Cleaning** of the archive (27,296 records, 3 April 2025 – 20 March 2026) in five stages:
   - S1a: system downtime;
   - S1b: frozen database transmissions;
   - S2: D4 velocity/flow field swap, 11 April – 2 May 2025 (velocity restored);
   - S3: instrument range, 0.02–2 m/s;
   - S4: moving-median MAD filter, 25 samples, 3 × 1.4826 MAD.
2. **Synchronisation check:** pairwise cross-correlation, lags of ±12 samples.
3. **Reference shape:** depth-averaged velocities of the eight GMCM-1 verticals of 7 April 2025, interpolated by PCHIP to the sensor positions and normalised to shape factors s_i.
4. **Reconstruction:** v̂_i(t) = s_i · mean_j v_j(t), a rank-one transfer of the reference shape.
5. **Independent validation** against the 12 June 2025 GMCM-1 measurements at D1–D4, with no fitted parameters. The scripts also compute:
   - baselines (single and per-sensor proportional corrections);
   - two-fold spatial test (PCHIP and linear interpolation);
   - uncertainty budget;
   - sensitivity analysis (18 variants);
   - bootstrap intervals;
   - indicative discharge.

## Contents

```
data/
  original_water_dataset.csv     raw telemetry archive used in the article (primary analysis)
  cleaned_dataset.csv            archive after stages S1a-S4 (NaN = removed; nothing interpolated)
  gmcm1_survey_2025-04-07.csv    GMCM-1 point velocities, 8 verticals x 5 relative heights above the bed (z/h)
  gmcm1_survey_2025-06-12.csv    GMCM-1 point velocities on the verticals at D1-D4 and their mean
  Talas_20261208_public.sql      redacted MySQL snapshot exported on 8 December 2026 (55,616 records)
  field_mapping_zero_based.csv   historical mapping of database columns by record identifier
  sql_reconstructed_dataset.csv  dataset rebuilt from the SQL snapshot by run_all.py
python/
  reference_shape_reconstruction.py, requirements.txt
matlab/
  reference_shape_reconstruction.m
run_all.py                       rebuilds the SQL dataset and runs the four scenarios (Python)
run_all_matlab.m                 runs the four scenarios in MATLAB (after run_all.py --prepare-only)
run_windows.bat                  one-click run on Windows
expected_output/
  CSV_MAD/                       primary analysis: summary.txt, tables/, figures/ (PNG 600 dpi, 3D animation)
  CSV_NO_MAD/, SQL_MAD/, SQL_NO_MAD/   summary.txt and tables/ of the other scenarios
  comparison_metrics.csv         validation metrics of the four scenarios
  sensitivity_72.csv             18 sensitivity variants x 4 scenarios
  row_audit.csv, missing_ids.csv per-record agreement between the SQL snapshot and the CSV
  input_SHA256.txt               checksums of the two input files
LICENSE
```

## Scenarios

| Scenario | Source | MAD stage S4 | Validation records | MAPE before → after, % |
|---|---|---|---|---|
| CSV_MAD (primary) | original CSV | on | 12 | 17.34 → 7.33 |
| CSV_NO_MAD | original CSV | off | 13 | 17.21 → 7.19 |
| SQL_MAD | SQL snapshot | on | 12 | 17.34 → 7.33 |
| SQL_NO_MAD | SQL snapshot | off | 13 | 17.21 → 7.19 |

The SQL reconstruction uses the following assumptions. They reproduce the analytical CSV but are not proof of the original controller configuration or timestamp convention:
- the CSV record identifiers are matched;
- a uniform UTC+5 time conversion is applied;
- historical column mappings are applied by identifier;
- a range-based correction is applied to 49 D4 depth/temperature pairs.

For all records used in calibration and validation (April–June 2025), every analysed field agrees exactly between the snapshot and the CSV. The remaining differences concern the unused `velocityavg` field and records from January 2026 onward.

## Running

Python 3.10 or newer:

```bash
pip install -r python/requirements.txt
python run_all.py                    # all four scenarios, with figures -> Results/
python run_all.py --tables-only      # numbers and tables only (fast)
python run_all.py --animation        # also the 3D animation
python python/reference_shape_reconstruction.py   # primary analysis only
```

On Windows, double-click `run_windows.bat`.

MATLAB R2020b or newer, no toolboxes:

```matlab
% after: python run_all.py --prepare-only
run_all_matlab                                   % four scenarios -> Results_MATLAB/
cd matlab; reference_shape_reconstruction        % primary analysis only
```

The Python and MATLAB versions give identical numbers. Each run should reproduce `expected_output/`.

## Data description (`original_water_dataset.csv`)

| Column | Content |
|---|---|
| `water_id` | record number |
| `time` | local time (UTC+5) through November 2025; for later records the offset to the database differs (see `expected_output/row_audit.csv`) |
| `velocity1`–`velocity4` | velocity of D1–D4, m/s |
| `flow1`–`flow4` | discharge of D1–D4 computed by the database, m³/h |
| `depth1`–`depth4` | water depth above each sensor, mm |
| `temp1`–`temp4` | water temperature, °C |
| `flowavg` | total discharge, m³/h |
| `velocityavg` | not used |

Known database errors in this file:
- From 11 April to 2 May 2025 (`water_id` 1037–3402), the D4 velocity is stored in `flow4` and the D4 discharge in `velocity4`.
- Some records repeat the previous record exactly.
- The discharge conversion factor of the database changed during the record.

The code identifies and treats all three.

## About the 3D animation

The animation shows u(y, z, t) = (mean of the four Doppler velocities at time t) × s(y) × φ(z/h). The transverse shape s(y) and the vertical shape φ(z/h) both come from the 7 April survey.

It is a visualisation of the reconstruction, not a measured or simulated (CFD) three-dimensional field.

## Limitations

Validation is limited to one trapezoidal channel, one hydrological season and four sensor–reference pairs. The shape factors are site-specific.

## License

The code is released under the MIT License (see `LICENSE`). Please cite the article when using the data.
