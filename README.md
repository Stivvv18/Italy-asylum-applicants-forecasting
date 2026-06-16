# Time Series Forecasting of Monthly Asylum Applicants in Italy

## Project Overview

This project applies Seasonal Autoregressive Integrated Moving Average (SARIMA) modelling to forecast monthly asylum applicants in Italy using Eurostat data. The analysis covers January 2008 to February 2026 and follows a complete time series forecasting workflow, including data transformation, stationarity analysis, model identification, parameter estimation, diagnostic checking, and forecasting.

## Dataset

- **Source:** Eurostat Database
- **Country:** Italy
- **Frequency:** Monthly
- **Period:** January 2008 – February 2026
- **Observations:** 218

## Objectives

- Analyse trends and seasonal patterns in asylum applications.
- Transform the series to achieve stationarity.
- Identify suitable SARIMA candidate models.
- Compare models using statistical and forecasting accuracy measures.
- Validate model adequacy through residual diagnostics.
- Generate forecasts for the next 10 months.

## Methodology

### Data Preparation
- Time series visualization
- Square-root transformation for variance stabilization
- First-order and seasonal differencing

### Model Identification
- ACF (Autocorrelation Function)
- PACF (Partial Autocorrelation Function)
- Extended ACF (EACF)
- BIC Matrix Analysis

### Parameter Estimation
Several SARIMA candidate models were estimated and compared using:

- AIC
- BIC
- RMSE
- MAE
- MAPE

### Residual Diagnostics
- Residual time series analysis
- Residual ACF analysis
- Histogram of residuals
- Ljung-Box test

## Candidate Models

- SARIMA(0,1,1)(0,1,1)[12]
- SARIMA(1,1,1)(0,1,1)[12]
- SARIMA(1,1,0)(0,1,1)[12]
- SARIMA(0,1,2)(0,1,1)[12]

## Final Selected Model

**SARIMA(0,1,1)(0,1,1)[12]**

The final model was selected based on:

- Lowest AIC and BIC values
- Parsimonious model structure
- Strong forecasting performance
- Satisfactory residual diagnostics

## Forecasting Results

The selected SARIMA model was used to forecast monthly asylum applicants in Italy for **March 2026 – December 2026**.

Key findings:

- Forecasts indicate relatively stable applicant levels over the forecast horizon.
- Moderate seasonal variation remains present.
- Prediction intervals widen over time, reflecting increasing forecast uncertainty.
- Forecasts were generated with both 80% and 95% prediction intervals.

## Project Structure

```text
├── code/
│   └── italy_asylum_forecasting.R
│
├── data/
│   └── asylum.csv
│
├── graphs/
│   ├── MainTimeSeriesPlot.png
│   ├── TimeseriesPlot_Sqrt.png
│   ├── SeasonalAndFirstDiff.png
│   ├── ACP_PACF_firstDiff.png
│   ├── EACF_Table.png
│   ├── BIC_Matrix.png
│   ├── ACF_Residual.png
│   └── Forecast.png
│
├── report/
│   └── Report.pdf
│
├── presentation/
│   └── Asylum_TS_Presentation.pptx
│
└── README.md
```

## Technologies Used

- R
- forecast
- TSA
- tseries
- stats
- graphics

## Key Skills Demonstrated

- Time Series Analysis
- Forecasting
- Statistical Modelling
- Data Transformation
- Model Selection
- Residual Diagnostics
- Data Visualization
- R Programming

## Author

**Steve Sachin Sakate**

Master of Data Science  
RMIT University

GitHub: https://github.com/Stevevvv18