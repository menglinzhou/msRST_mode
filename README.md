# Multivariate conditional density mode estimation when the conditioning event is extreme
This is the repository to reproduce numerical results in the paper "Multivariate conditional density mode estimation when the conditioning event is extreme".



# Files
- `code` folder contains all the code to reproduce the numerical results in the paper.
  - `Functions.R`: The functions used to simulation studies.
  - `simulation.R`: The main code to generate simulation results in Section 4.
  - `application.R`: The main code to conduct application studies in Section 5.
  - `sensitivity_analysis.R`: The main code to explore selection of k.
  - `stress_scenario_estimation.R`: The main code to generate simulation results of stress scenario estimation in Appendix/Supplementary material.
  - `weak_dependence_analysis.R`: The main code to generate simulation results for weakly dependent cases analysis.
  - `semicor.R` and `zeta-twdm.R`: Code from "Estimation of upper tail dependence coefficient usingtail-weighted dependence measure" in Lee et al. (2018).
- `data` folder contains the data used in application studies.
  - `FX_shocks.csv`: The values of all the risk factors (currency rate against the US dollar). For each currency, the values for the currency exchange rates (against the US dollar) have been scaled by the value on June 30, 2020.
  - `FX_PnL_partial.csv`: The values of partial portfolios. Portfolio values are computed using a bank’s internal valuation model. All the portfolio values in the csv have the June 30, 2020 portfolio value subtracted.
  - `relevant_fx.txt`: The list of relevant risk factors for each partial portfolio.
