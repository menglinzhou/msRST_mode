# Multivariate conditional density mode estimation when the conditioning event is extreme
This is the repository to reproduce numerical results in the paper "Multivariate conditional density mode estimation when the conditioning event is extreme".


# Overview
We provide the code to reproduce the numerical results in the paper.


# Files
- Functions.R: The functions used to simulation studies.
- Section 4.R: The main code to generate simulation results in Section 4.
- Section 5.R: The main code to conduct application studies in Section 5.
- Appendix C.R: The main code to generate simulation results in Appendix C.
- Supp S1.R: The main code to generate simulation results in Supplementary Material S1.
- FX_shocks.csv: The values of all the risk factors (currency rate against the US dollar). For each currency, the values for the currency exchange rates (against the US dollar) have been scaled by the value on June 30, 2020.
- FX_PnL.csv_partial: The values of partial portfolios. Portfolio values are computed using a bank’s internal valuation model. All the portfolio values in the csv have the June 30, 2020 portfolio value subtracted.
- relevant_fx.txt: The list of relevant risk factors for each partial portfolio.
