# Aggregate Loss Reinsurance

Motor reinsurance design with a heavy-tailed loss model.

Which reinsurance programme keeps a motor portfolio's 1-in-200-year cost within its premium, at the lowest expected cost, and does that answer survive changes in the assumptions?

## Key results

| | Excess of loss 3m | Excess of loss 1m |
|---|---|---|
| Role | Cheapest on base assumptions | Cheapest that passes every single-assumption test |
| Expected cost (% of premium) | 0.94 | 1.71 |
| Net 99.5% cost, base case (% of premium) | 98.8 | 90.4 |
| Scenarios meeting the target (of 11) | 5 | 11 |
| Worst single-assumption scenario | 113.1 | 99.0 |
| Combined adverse case | 118.6 | 109.1 |

Without reinsurance the 99.5% cost is about 111% of premium. **None of the 17 designs stress-tested meets the target in the combined adverse case** (the lowest is 102.0%, excess of loss 100k).

![Cost against robustness](output/07_robustness.png)

## Data

freMTPL2 French motor third-party liability data: 678,013 policies and 26,639 claim records. Amounts are in the data's currency units, which the source does not state. The data is downloaded by the first script and is not stored in this repository.

Cleaning:

1. Removed 195 claims with no matching policy (26,444 kept).
2. Set each policy's claim count to its number of claim rows (9,117 policies changed).
3. Capped exposure at 1 year (1,224 policies).

Claims above 100,000 are only 41 of 26,444, but make up 24.5% of total claim cost.

## Method

| Step | What it does |
|---|---|
| 1 | Download, check and clean the data |
| 2 | Fit a generalised Pareto distribution (GPD) to claims above 50,000 |
| 3 | Simulate 100,000 years of a portfolio of 100,000 policy-years |
| 4 | Compare quota share, excess of loss and combined designs |
| 5 | Search 42 designs for the efficient frontier |
| 6 | Run 13 scenarios |
| 7 | Test 17 designs for robustness across those scenarios |

- **Severity:** resampled observed claims up to 50,000, GPD above it, capped at 10 million.
- **Premium:** set from a 70% expected loss ratio (23.4 million).
- **Reinsurance price:** expected recoveries × 1.05 + 0.25 × standard deviation of recoveries.
- **Risk target:** 99.5% value at risk of (claims kept + reinsurance premium) no more than the premium.

## The tail

The fitted shape is 0.72 (bootstrap 90% interval 0.34 to 1.03), based on only 88 claims. It is fairly stable for thresholds from 20,000 to 60,000. 72 of 1,000 bootstrap refits had a shape of 1 or more, which implies an infinite mean without a cap.

![Threshold stability](output/02_threshold_stability.png)
![GPD quantile plot](output/02_gpd_qq.png)

## Comparing designs

![Efficient designs](output/05_frontier.png)

On the base assumptions, unlimited excess of loss gives more protection per unit of expected cost than quota share. The limited layer (250k retention, 750k limit) misses the target because the largest claims exceed it.

## Sensitivity

![Scenarios](output/06_scenario_var.png)

The tail shape, the largest-claim cap and the portfolio size change the answer substantially. A higher reinsurer risk load raises both the cost and the net 99.5% cost of a given design.

## Limitations

- The target ignores expenses and cost of capital. A 70% loss ratio leaves 30% of premium that is not all available to pay claims.
- The 10 million cap is an assumption (the largest observed claim is 4.08 million), and it strongly affects the result.
- Quota share is priced with the same formula as excess of loss, with no ceding commission, so the comparison is not market-realistic.
- Excess of loss is unlimited (except where stated), with no reinstatements, reinsurer default or inflation.
- The bootstrap intervals on the net 99.5% cost reflect simulation error only, not uncertainty in the fitted model.
- The claim body is resampled from observed data, and policyholder risk factors are not modelled.

## How to run

Requires R. Run the scripts in order from the repository root:

```
Rscript R/step1_data.R
Rscript R/step2_tail.R
...
```

Plots and logs are written to `output/`.
