<div align="center">

# Ceilometer-Based Atmospheric Boundary Layer Height (ABLH) Retrieval and Prediction Using Haar Wavelet Covariance Transform and Multisensor Data Fusion

### Ceilometer · Surface Meteorology · Radiation · Wavelet-Based BLH Retrieval

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![Data](https://img.shields.io/badge/Data-CL51%20%2B%20AWS%20%2B%20KCO-0A7D70)](#data-sources)
[![Temporal Resolution](https://img.shields.io/badge/Temporal%20resolution-10%20minutes-2457C5)](#processing-workflow)
[![Research](https://img.shields.io/badge/Project-Research%20prototype-8A5CF6)](#limitations-and-reproducibility)

**A reproducible processing workflow for estimating Atmospheric Boundary Layer Height (ABLH) from Vaisala CL51 ceilometer backscatter profiles and integrating the retrieval with AWS meteorology and Kipp & Zonen radiation observations over Kolkata, India.**

</div>

---

## Project overview

The Atmospheric Boundary Layer (ABL) is the lowest part of the atmosphere and responds directly to surface heating, moisture, wind and radiation. Its height changes through the day and influences the vertical mixing of heat, moisture and aerosols. This project builds a data-processing workflow that derives a 10-minute ABL-height time series from ceilometer backscatter and aligns it with surface meteorological and radiation measurements.

The current retrieval path uses a **Haar Wavelet Covariance Transform (WCT)** based on Brooks (2003), with the **H3 component** used to identify the boundary-layer transition. A point-difference despiking step removes isolated retrieval jumps. The derived heights are compared with the Vaisala BL-View Layer-1 output, which is retained as a reference product in the integrated dataset.

The workflow combines three observation streams on a common **Indian Standard Time (IST)** coordinate: ceilometer profiles, Automatic Weather Station (AWS) variables, and seven Kipp & Zonen (KCO) radiation channels. Missing observations are retained as missing values rather than being silently interpolated. Per-day quality-control classifications preserve days that are usable even when auxiliary measurements are incomplete.

## Research objectives

1. Process CL51 ceilometer backscatter profiles and remove cloud-contaminated timestamps before temporal averaging.
2. Estimate ABL height using a Haar WCT H3 retrieval and an explicit despiking procedure.
3. Compare WCT-derived heights with the instrument BL-View Layer-1 output.
4. Aggregate AWS meteorological observations and KCO radiation channels to the same 10-minute windows.
5. Produce synchronized daily files, master datasets, QC summaries and diagnostic visualizations.

## Results at a glance

The figures below are the summary recorded in `Data_Description/DATA_SUMMARY.md` in the supplied project package. The master dataset itself and raw instrument archives are not included in this repository.

| Metric | Reported value |
|---|---:|
| Processed days | **1,779** |
| Master dataset rows | **252,720** |
| Master dataset columns | **14** |
| Accepted days | **230** |
| Accepted with missing parameters | **1,084** |
| Rejected days | **343** |
| WCT windows used for BL-View comparison | **1,428** |
| WCT vs BL-View MAE | **27.7 m** |
| WCT vs BL-View R² | **0.961** |
| Reported analysis period | **2021-07-07 to 2026-04** |

These are project-reported statistics, not independently recomputed here. The supplied methodology note separately records a Random Forest experiment with R² values in the 0.90–0.96 range depending on the data split; detailed split configuration and complete evaluation outputs are not included in this archive, so those figures should be treated as a reported experiment rather than a fully reproducible benchmark.

## Data sources

| Source | Variables / content | Role in the workflow |
|---|---|---|
| Vaisala CL51 ceilometer | NetCDF L3 backscatter profiles, range bins, cloud-layer metadata and BL-View heights | WCT retrieval and reference comparison |
| Automatic Weather Station (AWS) | Average temperature (Tavg), relative humidity (RH); supporting AWS fields are retained in intermediate processing | Surface meteorological context |
| Kipp & Zonen radiation (KCO) | Cosine zenith angle; downwelling, direct, diffuse and upwelling shortwave; downwelling and upwelling longwave | Surface radiative context |

Raw observation files are **not included**. The processing scripts expect the user to supply the relevant source directories locally. Access, redistribution and publication of instrument data must follow the data-provider and institution permissions.

## Processing workflow

```text
CL51 NetCDF L3 ──► UTC-to-IST conversion ──► Cloud-layer masking
                                              │
                                              ▼
                                    10-minute backscatter profiles
                                              │
                                              ▼
                                    Haar WCT (Brooks, 2003)
                                              │
                                              ▼
                                    H3 ABL-height retrieval
                                              │
                                              ▼
                                    Point-difference despiking
                                              │
                                              ├──────────────► BL-View Layer-1 comparison
                                              │
AWS observations ──► 10-minute aggregation ─┤
                                              │
KCO radiation ──────► 10-minute aggregation ──┤
                                              ▼
                                   Synchronization on window_end_IST
                                              │
                                              ▼
                                   Per-source and daily quality control
                                              │
                          ┌───────────────────┼───────────────────┐
                          ▼                   ▼                   ▼
                    Daily CSV/XLSX/NC   QC JSON reports      Diagnostic plots
                          │
                          ▼
                    Master dataset and summary
```

### Key processing decisions

- **Time base:** IST (UTC+05:30), with 144 non-overlapping 10-minute windows per day.
- **Cloud handling:** Cloud Layer 1 timestamps are excluded from the ceilometer averaging path.
- **Backscatter handling:** Non-finite values and negative backscatter artifacts are excluded from the averaging operation in the current integrated script.
- **WCT:** Haar wavelet covariance transform; the H3 component is used for the retrieval.
- **Despiking:** Point-difference filtering of isolated height jumps; the exact threshold and treatment are defined in the retrieval implementation.
- **No hidden interpolation:** Missing source observations remain missing during synchronization.
- **QC policy:** Days with insufficient ceilometer retrieval coverage are rejected; days with usable ceilometer data can be retained even when auxiliary AWS or KCO measurements are incomplete.

## Example visual outputs

The repository includes example plots for five dates. These illustrate the available processing and visualization outputs; they are not a continuous time series for the entire analysis period.

### Integrated daily views

| 2021-10-29 | 2021-10-15 |
|---|---|
|(<img width="2823" height="4223" alt="2021-10-29_integrated_daily_7panels" src="https://github.com/user-attachments/assets/fadf27ea-833a-4703-9103-a821fcae100a" />
)(<img width="2823" height="4223" alt="2021-10-31_integrated_daily_7panels" src="https://github.com/user-attachments/assets/d61b9da5-ddd9-42e7-9058-3d299d250e9c" />
) |

### WCT H3 retrieval examples

| 2021-10-29 | 2021-10-31 |
|---|---|
| (<img width="2326" height="1637" alt="Kolkata_CL51_20211029_IST_WCT_H3_Despiked" src="https://github.com/user-attachments/assets/081a63fc-467a-4f24-a013-3ba505205f52" />
) | (<img width="2326" height="1637" alt="Kolkata_CL51_20211031_IST_WCT_H3_Despiked" src="https://github.com/user-attachments/assets/9608be36-3e1c-4455-9d12-05c0e46de86a" />
) |

## Repository structure

```text
ABL-Prediction/
├── Data_Description/
│   ├── DATA_SUMMARY.md
│   └── PROJECT_METHODOLOGY.md
├── Papers/
│   ├── IEEE_Conference_Paper_Final.docx
│   └── 212223230132-Projectwork1-ODD-26-27-AIDS-W2a-IEEE-Conf-doc-Review1.docx
├── Scripts/
│   ├── Brooks_WCT_H3_PointDifference.py
│   ├── Process_Daily_Integrated.py
│   ├── generate_all_plots.py
│   ├── radiation_qc_with_excel.py
│   ├── combine_master_dataset.py
│   ├── clean_master_dataset.py
│   └── move_wct_plots.py
├── results/                  # selected example figures
├── requirements.txt
└── README.md
```

## Installation

Python 3.10 or later is recommended. Create and activate a virtual environment, then install the dependencies.

```bash
python -m venv .venv
# Windows PowerShell
.\.venv\Scripts\Activate.ps1
# Linux / macOS
source .venv/bin/activate

python -m pip install --upgrade pip
pip install -r requirements.txt
```

The primary integrated workflow also imports `h5py`; it is included in the requirements list.

## Configure source data paths

The raw data are not distributed with this repository. Set paths to your local copies before running the pipeline. The integrated processor accepts command-line path arguments and environment-variable defaults.

### Windows PowerShell example

```powershell
$env:ABL_CEILOMETER_ROOT = "D:\your-data\Kolkata-CL51"
$env:ABL_AWS_ROOT = "D:\your-data\AWS"
$env:ABL_AWS_COMBINED_ROOT = "D:\your-data\AWS-Combined"
$env:ABL_KCO_ROOT = "D:\your-data\KCO-Radiation"
$env:ABL_OUTPUT_ROOT = ".\outputs\integrated_daily"
```

Or pass the directory values directly as command-line arguments.

## Run the pipeline

Process one IST calendar day:

```bash
python Scripts/Process_Daily_Integrated.py --date 2021-11-05 \
  --ceilometer-root /data/ceilometer \
  --aws-root /data/aws \
  --aws-combined-root /data/aws-combined \
  --kco-root /data/kco \
  --out outputs/integrated_daily
```

Process all eligible days found in the configured ceilometer and KCO locations:

```bash
python Scripts/Process_Daily_Integrated.py --all \
  --ceilometer-root /data/ceilometer \
  --aws-root /data/aws \
  --aws-combined-root /data/aws-combined \
  --kco-root /data/kco \
  --out outputs/integrated_daily
```

Build the master dataset after daily processing:

```bash
python Scripts/combine_master_dataset.py \
  --input outputs/integrated_daily \
  --output outputs/master_dataset

python Scripts/clean_master_dataset.py \
  --input outputs/master_dataset/master_integrated_daily_10min.parquet \
  --output outputs/master_dataset
```

Generate the complete daily plot suite for already processed days:

```bash
python Scripts/generate_all_plots.py \
  --integrated-root outputs/integrated_daily \
  --ceilometer-root /data/ceilometer
```

The radiation QC utility is a separate helper and accepts a KCO CSV glob pattern and output folder, as described in its module docstring.

## Master dataset fields

The supplied project notes list the master fields as the window-end timestamp, BL-View Layer-1 height, WCT H3 despiked height, AWS temperature and relative humidity, seven KCO radiation/solar-geometry channels, date, hour and QC/window metadata. Use the actual generated CSV/Parquet schema for downstream analysis.

## Validation and interpretation

The supplied data summary reports WCT-vs-BL-View comparison statistics (MAE 27.7 m, R² 0.961) for 1,428 comparison windows. These statistics are documented here as reported values. This repository package does not include the full underlying master data or a standalone script that regenerates the complete comparison table from raw source files.

The `PROJECT_METHODOLOGY.md` also reports Random Forest experiments. The exact feature matrix, split seeds, selected target definition and full per-split evaluation tables are not all present in this archive. Re-run and document these experiments before presenting them as a reproducible model benchmark.

## Limitations and reproducibility

- Raw ceilometer, AWS and KCO files are external and are not bundled.
- Local directory structure and instrument file naming conventions must match the loaders or be adapted.
- The two supplied Word manuscripts contain their own author lists and draft status; the repository team roster below reflects the project team details provided for this repository. Review author order and affiliations with all contributors before formal submission.
- The example plots are a small subset of the full reported processing period.
- The Random Forest performance figures require a complete reproducibility package before they can be independently confirmed.
- Instrument data should not be republished unless the relevant institution/data-provider permissions allow it.

## Papers and supporting documents

- [IEEE Conference Paper Final](Papers/IEEE_Conference_Paper_Final.docx)
- [Projectwork Review 1 Manuscript](Papers/212223230132-Projectwork1-ODD-26-27-AIDS-W2a-IEEE-Conf-doc-Review1.docx)
- [Project Methodology](Data_Description/PROJECT_METHODOLOGY.md)
- [Data Summary](Data_Description/DATA_SUMMARY.md)

## Team

| Name | Department |
|---|---|
| **Naramala Kumar Teja** | Artificial Intelligence & Data Science |
| **Ashwin Akash** | Artificial Intelligence & Data Science |
| **SriRam B** | Computer Science & Engineering |

**Mentors:** Kolli Amos Daniel · Yashini · Kiruthika SS  
**Institution:** Saveetha Engineering College, Chennai, India

## References

1. I. M. Brooks, “Finding boundary layer top: Application of a wavelet covariance transform to lidar backscatter profiles,” *Journal of Atmospheric and Oceanic Technology*, vol. 20, no. 8, pp. 1092–1105, 2003.
2. Vaisala, *CL51 Ceilometer User Guide*, 2020.
3. Kipp & Zonen, *SMP Series Pyranometer and Pyrgeometer Manual*, 2019.
4. World Meteorological Organization, *Guide to Meteorological Instruments and Methods of Observation*, WMO-No. 8, 7th ed., 2008.

---

<div align="center">

**Atmospheric observations → reproducible processing → interpretable ABL-height analysis.**

</div>
