# Project Methodology

## 1. Study area and period

Kolkata (22.57 N, 88.36 E), India. The supplied data summary reports a ceilometer record from 2021-07 to 2026-04, covering 1,779 usable days. AWS and KCO radiation observations are collocated with the site.

## 2. Ceilometer processing

1. Read the native NetCDF L3 profiles (nominal 30-second observations; the methodology note describes 5,400 timestamps × 450 range bins at 15 m/bin).
2. Convert UTC timestamps to Indian Standard Time (IST) and clip records to the IST calendar day (00:00–24:00).
3. Apply cloud Layer 1 masking (Vaisala cloud-base flag, layer index 0) to the backscatter matrix.
4. Average cloud-free backscatter into 10-minute windows (144 windows/day).
5. Apply the Brooks (2003) Haar Wavelet Covariance Transform (WCT), using scales reported as 3–20 bins, to identify the H3 sharp-gradient peak.
6. Apply point-difference despiking. The methodology note describes a jump greater than 400 m between consecutive windows that returns within two windows as a spike; flagged retrievals are removed. Remaining gaps are not interpolated.

The integrated processing script is the executable reference for current implementation details. Check its parameters before interpreting the prose as a complete specification.

## 3. AWS processing

- Convert the instrument missing-data sentinel (-999) to NaN.
- Retain average temperature (Tavg) and relative humidity (RH) for the plot outputs; additional AWS fields can be retained in per-day outputs for traceability.
- Do not temporally interpolate missing observations.

## 4. KCO radiation processing

Seven channels are used: Cosine_zenith, Downwelling/Direct/Diffuse/Upwelling shortwave, and Downwelling/Upwelling longwave.

The separate radiation QC utility documents the following operations:

1. For each day and shortwave channel, calculate the median offset during 00:00–05:59 and 18:00–23:59, then subtract that offset from the 24-hour series.
2. Apply a 61-minute centred IQR filter (k = 3; minimum IQR 1.0 for downwelling and 0.3 for upwelling longwave) to flag longwave outliers as missing.
3. Calculate a separate 5-minute centred rolling-mean series in `_smooth` columns.
4. Preserve negative values according to the instrument sign convention; only the documented night-offset correction is applied.

## 5. Synchronisation

- `window_end_IST` is the primary 10-minute coordinate.
- Higher-frequency AWS/KCO data are aggregated to the same windows.
- No interpolation is performed to fill missing source observations.
- Each source retains an independent QC flag. A day is not rejected solely because an auxiliary source is missing.

## 6. Outputs per day

The methodology notes list daily `*_integrated_daily_10min.csv`, `.xlsx`, and `.nc` products, a `*_quality_control.json` report, integrated and individual plots, and a WCT H3 diagnostic plot.

## 7. Validation notes

The supplied data summary reports WCT H3 versus BL-View Layer 1 comparison results of MAE 27.7 m and R² 0.961 over 1,428 windows. These values are presented as reported project results; the raw master dataset and full comparison ledger are not included in this repository.

The supplied methodology also reports Random Forest regressors (500 and 1,000 trees) trained on H3 features, with R² between 0.90 and 0.96 depending on the split. The archive does not include all feature definitions, split seeds and evaluation tables needed to independently reproduce this experiment. Treat those figures as reported exploratory results until a complete experiment package is committed.
