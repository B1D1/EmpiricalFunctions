# B1D1 Empirical Estimation of f(a), S(a), and h(a)

Empirical estimation of the birth distribution f(a), the survivorship function S(a), and the hazard function h(a) within the Born Once, Die Once (B1D1) framework.

This code builds upon the work by [Baudisch & Polizzi](https://github.com/polizzan/B1D1integrate) and extends it to estimate the B1D1 triplet for cohorts and periods:

1. **Period rates:** Age-specific fertility rates (ASFR) and age-specific mortality rates (ASMR) from period data, combined via the Net Reproduction Rate (NRR).
2. **Cohort rates:** Cohort ASFR and cohort ASMR, following the same NRR-based method but along actual cohort lines.
3. **Cohort birth counts:** Observed birth counts by cohort, requiring no mortality data.

## Requirements

- R (≥ 4.0)
- R packages:
  - `tidyverse`
  - `HMDHFDplus`

Install the required packages with:

```r
install.packages(c("tidyverse", "HMDHFDplus"))
```

## Data Sources

This script downloads data directly from the [Human Mortality Database (HMD)](https://www.mortality.org) and the [Human Fertility Database (HFD)](https://www.humanfertility.org). You will need a registered account on both databases.

Alternatively, you can set the mortality/fertility data in a HMD/HFD format to use the code.

## Setting Up Credentials

You have two options for providing your HMD/HFD credentials:

### Option A: Environment variables (recommended)

Store your credentials in your `~/.Renviron` file so they never appear in your code. In R, run:

```r
usethis::edit_r_environ()
```

Then add the following lines:

```
HFD_USERNAME=your_email@example.com
HFD_PASSWORD=your_password
HMD_USERNAME=your_email@example.com
HMD_PASSWORD=your_password
```

Save and restart R. The script will pick them up automatically.

### Option B: Hardcode in the script

Replace the placeholder values directly in the script. If you do this, make sure to remove your credentials before pushing to GitHub.

## Usage

Open `B1D1_estimation.R` and run it. The script will:

1. Fetch the list of available countries from HMD.
2. Download period ASFR and ASMR for all available countries.
3. Filter for country-year combinations with complete fertility and mortality data across the reproductive age range (12–55).
4. Compute the period B1D1 triplet: f(a), S(a), h(a), and the mean expected age (MEA).
5. Repeat the process for cohort data using cohort ASFR and cohort ASMR.
6. Estimate the cohort B1D1 triplet using only observed birth counts, without mortality data.

## Output

Each estimation part produces a data frame with the following columns:

| Column    | Description |
|-----------|-------------|
| `Country` | HMD country code |
| `Year` or `Cohort` | Calendar year (period) or birth cohort |
| `Age`     | Age of the mother |
| `ma` or `ba` | Age-specific fertility rate or birth count |
| `fa`      | Birth distribution, f(a) |
| `Sa`      | Survivorship function, S(a) |
| `ha`      | Hazard of first reproduction, h(a) |
| `MEA`     | Mean expected age at reproduction |

The three output objects are:

- `estimates.NRR.per` — Period estimates (Part I)
- `estimates.NRR.coh` — Cohort estimates from rates (Part II)
- `estimates.births.coh` — Cohort estimates from birth counts (Part III)

## Notes

- Some countries are excluded from the cohort analysis (Croatia, South Korea, Taiwan) due to data availability constraints.
- The period and cohort approaches rely on the NRR to normalize the product of fertility and survival. The birth-count approach normalizes by total completed fertility (B), making it independent of mortality data. For more info look Baudisch & Polizzi (2025) 
- Reproductive ages are defined as 12–55. The script filters for country-year (or country-cohort) combinations that have non-missing data across this entire range.

## References

- Baudisch, A. & Polizzi, A. (2025). https://doi.org/10.1080/00324728.2025.2550770
- Baudisch, A. & Polizzi, A. — [B1D1integrate](https://github.com/polizzan/B1D1integrate)
- [Human Mortality Database](https://www.mortality.org)
- [Human Fertility Database](https://www.humanfertility.org)
