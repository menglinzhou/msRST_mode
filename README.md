# Multivariate conditional density mode estimation when the conditioning event is extreme
This is the repository to reproduce numerical results in the paper "Multivariate conditional density mode estimation when the conditioning event is extreme".



# Files
- `code` folder contains all the code to reproduce the numerical results in the paper.
  - `Functions.R`: The functions used to simulation studies.
  - `section_4_1.R`: The main code to generate univariate simulation results in Section 4.1 and Supplementary Material Sections S3 (additional sample sizes $n \in \{500, 1000, 3000\}$) and S4 (bivariate GARCH(1,1) serial-dependence simulation with stationary block bootstrap).
  - `section_4_2.R`: The main code to generate multivariate simulation results in Section 4.2.
  - `section_5_2.R`: The main code to conduct application studies in Section 5.2.
  - `sensitivity_analysis.R`: The main code to explore selection of k in Section 4.2.
  - `section_s3.R`: The main code to generate simulation results of stress scenario estimation in Supplementary Material Section S5.
  - `section_s5.R`: The main code to generate simulation results for weakly dependent cases analysis in Supplementary Material Section S7.
  - `semicor.R` and `zeta-twdm.R`: Code from "Estimation of upper tail dependence coefficient usingtail-weighted dependence measure" in Lee et al. (2018).
- `data` folder contains the data used in application studies.
  - `FX_shocks.csv`: The values of all the risk factors (currency rate against the US dollar). For each currency, the values for the currency exchange rates (against the US dollar) have been scaled by the value on June 30, 2020.
  - `FX_PnL_partial.csv`: The values of partial portfolios. Portfolio values are computed using a bank’s internal valuation model. All the portfolio values in the csv have the June 30, 2020 portfolio value subtracted.
  - `relevant_fx.txt`: The list of relevant risk factors for each partial portfolio.
