# Food Security Tariff — Fall 2026 STAT681 Final Project

Replication package for the STAT681 final project write-up (`writeup/`).
Author: JaeSeok, Indiana University.

## Overview

In this project, I develop my own study on *food security*. Schultz (1953) first raises the food problem: most people in poor countries must work in the agricultural sector to satisfy subsistence consumption needs. Lagakos and Waugh (2013) explain the problem in a way that in poorer countries, subsistence food consumption incentivizes workers to work in the agricultural sector due to consumers' high expenditure share on food compared to their income. Based on this perspective, Nath (2025) constructs the model with trade and climate dynamics. We can see two points bridging to this model: first, international trade can reallocate labor in poorer countries to non-agricultural sectors, in which poorer countries possess comparative advantage, by importing food; second, global warming is more severe for poorer countries because of their geographical locations. However, that paper does not include worker heterogeneity and selection in its model. This is the niche the food insecurity jumps in: by combining the labor market distortion (Lagakos and Waugh, 2013) and the open model (Nath, 2025), I can derive the food insecurity share.

## Model

The model rests on two distributional assumptions.

1. **Country-wide productivity (Eaton and Kortum, 2002).** In each country *i* and industry *k* there is a continuum of varieties, and productivity is drawn independently across varieties and countries from a Fréchet distribution with scale `Z_{i,k}` and dispersion `θ_k`. This delivers the bilateral trade flow equation, the so-called *gravity equation*.
2. **Worker productivity (a simpler version of Lagakos and Waugh, 2013).** Individual workers draw their productivity in agriculture and non-agriculture from a correlated bivariate Fréchet distribution with scales `T_{i,k}`, dispersion `κ_i` and cross-sector correlation `ρ`. Thanks to this assumption, we can derive closed-form employment shares, where an individual worker chooses where to work by comparing efficiency wages across sectors.

With the calibrated parameters, I calculate the food-insecure share of country *i*,

```
FI_i = exp[ -( Φ_i / (P_{i,a} · ā) )^{κ_i} ]
```

Simply speaking, it calculates the share of those who cannot afford the subsistence food basket; `P_{i,a}` is the food price index and `ā` is the subsistence food requirement. Following Alvarez and Lucas (2007), the model is solved in wages `w_{i,k}`.

**Algorithm (nested fixed point).** The inner loop finds the wages that clear every labor market for given parameters; the outer loop updates `(Z_{i,a}, ā)` until the model reproduces the data targets. After convergence, `Z_{i,n}` and the iceberg trade costs `τ_{ni,k}` are backed out in closed form, and `FI_i` is computed.

## Data

Since the model covers as many countries as possible, I pick the **151 countries** that have all the datasets (base year **2005**, two sectors: food and non-food). The trade data cover almost 80% of world trade value (75.5% food, 79.1% non-food), while half of the food bilateral flows within the sample are zero.

| Model object | Data | Source |
|---|---|---|
| `λ_{ni,k}` | Bilateral trade shares (ships, HS 89, excluded) | BACI (CEPII) |
| `λ_{ii,k}` | Home share = gross output − exports | FAOSTAT, WDI |
| `Y_{i,a}`, `Y_{i,n}` | Food and non-food gross output | FAOSTAT, WDI (value added → gross output, Tombe 2015) |
| `g_{i,k}` | Real output per worker relative to the USA (resource rents removed) | FAOSTAT, PWT 11.0 |
| `L_i`, `π_{i,a}` | Employment, agricultural employment share | PWT 11.0, WDI |
| `κ_i` | Gini coefficient (nearest year, 1995–2015) | World Bank PIP |
| `φ_US` | Food expenditure share of the USA, at farm gate | ICP 2005 × USDA farm share |
| `D_i` | Trade deficit | BACI |
| `FI_i` (check) | Prevalence of undernourishment, 2004–06 | FAO via WDI |

## Parameters and calibration

The trade elasticities (`θ_a = 4.06`, `θ_n = 4.63`; Tombe 2015), the within-sector substitution (`σ = 2`), the worker-ability correlation (`ρ = 0.24`) and the non-food weight (`ν = 199`) are brought from outside the model; `T_{i,k}` is normalized to one, and the USA is the base and reference country. From the model structure, `κ_i` comes from the Gini, `Z_{i,k}` from the productivity gaps, `ā` from the US food share, and `τ_{ni,k}` from the trade shares.

| Calibration outcome | Value |
|---|---|
| Subsistence requirement `ā` | 0.054 |
| Outer iterations to convergence | 96 |
| Trade shares reproduced (max error) | 7.8e-16 |
| Wages reproduced by forward solve (max error) | 1e-11 |
| Pairs with `τ < 1` set to 1 (food / non-food) | 318 / 1,147 |

## Model fit

To check the fitness of the model, I use two untargeted endogenous variables: agricultural employment shares and food-insecure shares.

- **Agricultural employment share.** The model level is roughly a third of the data, a gap that can also be observed in Lagakos and Waugh (2013). Accepting the level difference, the correlations show a good fit: Pearson 0.84 and Spearman 0.93. Plotted against log real GDP per worker, the model and the data have a very similar shape at a different level.
- **Food-insecure share vs. PoU.** The FAO prevalence of undernourishment (PoU) is estimated from each individual's daily calorie intake, while the model is based on affordability, and the PoU does not report exact values below 2.5%. Thus, I put more emphasis on ranks: the Spearman correlation is 0.84 (139 countries), against a Pearson correlation of 0.59 (106 countries above the 2.5% floor).

## Limitations

- **Iceberg costs below one.** 1,465 of the estimated iceberg costs `τ_{ni,k}` are below one, meaning those goods are cheaper to ship abroad than to sell at home. Estimated prices and trade shares do not match properly for these pairs, so I treat them as one. To solve this problem, I will separate the service sector from the non-food sector, because services are not tradable.
- **The subsistence requirement.** `ā` is calibrated from the US farm-gate food share, a combined number from ICP and USDA (0.0072). It is very low, which makes `ā` low and sensitive. In future work, I will consider a different reference country or a different measure for the USA.
- **Normalization of `T_{i,k}`.** Future work should solve the model without normalizing `T_{i,k}`, the scale parameter of the worker-productivity distribution.

## Package structure

```
STAT681_Replication/
├── run_all.m                  runs steps 1–3 in order
├── code/
│   ├── 1_data/
│   │   ├── m1_model_inputs.ipynb   builds the model-only inputs in data/model (Python; see note)
│   │   └── Data_construction.m     assembles data/model/Main_Data_2005.mat
│   ├── 2_model/
│   │   ├── Main.m                  calibration, validation; saves output/Main_Calib.mat
│   │   ├── inner_solver.m          labor-market excess demand (calibration)
│   │   ├── inner_solver_fwd.m      labor-market excess demand (forward solve, given Z and τ)
│   │   ├── Y_solver.m              income and spending with tariffs and deficits
│   │   └── update_params.m         outer-loop update of Z_{i,a} and ā
│   └── 3_results/
│       ├── PoU_analysis.m          FI vs PoU in levels; diagnostics
│       └── model_fit.m             fit statistics (printed) and fit figures
├── data/
│   ├── clean/                 cleaned 2005 inputs (income, trade, structure, PoU, latitude, climate)
│   └── model/                 model-only inputs and Main_Data_2005.mat (151 countries)
├── output/                    Main_Calib.mat and all figures
└── writeup/                   the write-up (LaTeX)
```

## How to run

Requirements: MATLAB R2020a or later (for `exportgraphics`) with the Statistics and Machine Learning Toolbox (`corr` with Spearman, `tiedrank`).

From MATLAB, in this folder:

```matlab
run_all
```

or run the scripts one at a time in the order above, to read each step's printout. Every script finds the package root from its own location, so the folder can sit anywhere.

| Write-up item | Produced by |
|---|---|
| Data tables, summary statistics | `code/1_data/Data_construction.m` (printout) |
| Calibration outcome table | `code/2_model/Main.m` (printout) |
| Agricultural employment table and figure | `code/3_results/model_fit.m` → `output/fig_fit_agemp.pdf` |
| FI vs PoU table, rank and quartile figure | `code/3_results/model_fit.m` → `output/fig_fit_FI.pdf` |
| FI vs PoU in levels | `code/3_results/PoU_analysis.m` → `output/fig_FI_vs_PoU.pdf` |

**Note on `m1_model_inputs.ipynb`.** This notebook needs the raw BACI and FAOSTAT downloads (not included, for size) and an internet connection for the World Bank API. Its outputs are already in `data/model/`, so `run_all.m` starts from `Data_construction.m`.

**Differences from the working copies.** In this package, file paths are relative to the package root, and an early `return` in `Main.m` was removed so that a full run reaches the validation and the save. Nothing else in the code was changed.
