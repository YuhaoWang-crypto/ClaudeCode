# AFK annotation summary

- input: `demo/demo_MaxQuant_Phospho_STY_Sites.txt` (MaxQuant Phospho (STY)Sites)
- rows: 815; unique annotatable S/T sites: 814

## Row status

| AFK_status | rows |
|---|---|
| ok | 811 |
| no AFK prediction (site absent from AFK atlas) | 3 |
| tyrosine (not covered by AFK) | 1 |

## Trust tiers (annotated rows)

| AFK_tier | rows |
|---|---|
| very high | 184 |
| high | 156 |
| medium | 199 |
| low | 161 |
| very low | 111 |

## Most frequent predicted top-1 kinases (tier ≥ medium)

| kinase | kinase_family | top1_trusted | top3_trusted |
|---|---|---|---|
| CSNK2A1 | CK2 | 49 | 55 |
| CDK1 | CDK | 33 | 49 |
| ATM | PIKK | 26 | 50 |
| PRKCA | PKC | 26 | 37 |
| PLK1 | PLK | 26 | 49 |
| AURKB | Aur | 23 | 39 |
| MAPK14 | MAPK | 22 | 46 |
| PRKACB | PKA | 21 | 28 |
| ATR | PIKK | 21 | 51 |
| MAPK8 | MAPK | 18 | 40 |
| MAPK3 | MAPK | 15 | 37 |
| IKBKB | IKK | 13 | 36 |
| IKBKE | IKK | 11 | 29 |
| MAPK13 | MAPK | 11 | 23 |
| MAPK1 | MAPK | 10 | 40 |

## KSEA (fold change `log2FC_treated_vs_ctrl`; 811 sites; substrate set = kinase rank ≤ 1 & tier ≥ medium; ≥ 5 sites; stat = mean)

| kinase | kinase_acc | n_sites | mean_log2FC | median_log2FC | z | p | FDR |
|---|---|---|---|---|---|---|---|
| AKT1 | P31749 | 8 | -1.419 | -1.521 | -5.97 | 2.40e-09 | 6.49e-08 |
| ATM | Q13315 | 26 | 0.678 | 0.174 | 4.77 | 1.84e-06 | 2.49e-05 |
| ATR | Q13535 | 21 | 0.605 | 0.323 | 3.8 | 1.47e-04 | 1.32e-03 |
| STK3 | Q13188 | 8 | 0.507 | 0.548 | 1.94 | 5.22e-02 | 3.52e-01 |
| PRKCA | P17252 | 26 | -0.208 | -0.14 | -1.79 | 7.29e-02 | 3.93e-01 |
| MAPK3 | P27361 | 15 | -0.226 | -0.337 | -1.46 | 1.43e-01 | 5.70e-01 |
| CSNK1D | P48730 | 5 | 0.48 | -0.196 | 1.45 | 1.48e-01 | 5.70e-01 |
| PLK1 | P53350 | 26 | -0.138 | -0.068 | -1.28 | 2.01e-01 | 6.80e-01 |
| CDK1 | P06493 | 33 | -0.102 | -0.069 | -1.13 | 2.56e-01 | 7.69e-01 |
| CHEK1 | O14757 | 8 | -0.212 | -0.184 | -1.01 | 3.12e-01 | 7.78e-01 |
| DYRK2 | Q92630 | 5 | -0.274 | -0.21 | -1.0 | 3.17e-01 | 7.78e-01 |
| NEK2 | P51955 | 7 | -0.205 | -0.009 | -0.92 | 3.59e-01 | 8.07e-01 |
| AURKA | O14965 | 7 | -0.182 | 0.062 | -0.83 | 4.06e-01 | 8.26e-01 |
| PIM1 | P11309 | 10 | 0.207 | 0.012 | 0.79 | 4.28e-01 | 8.26e-01 |
| MAPK9 | P45984 | 7 | -0.137 | -0.307 | -0.66 | 5.11e-01 | 9.13e-01 |
| PRKAA1 | Q13131 | 8 | 0.183 | 0.258 | 0.61 | 5.41e-01 | 9.13e-01 |
| AURKB | Q96GD4 | 23 | -0.037 | -0.173 | -0.5 | 6.19e-01 | 9.65e-01 |
| MAPK1 | P28482 | 10 | 0.128 | 0.226 | 0.43 | 6.66e-01 | 9.65e-01 |
| PRKACB | P22694 | 21 | 0.09 | 0.086 | 0.37 | 7.11e-01 | 9.65e-01 |
| IKBKB | O14920 | 13 | 0.095 | 0.128 | 0.32 | 7.52e-01 | 9.65e-01 |

![ksea](ksea.png)


_AlphaFold Kinome data: CC BY-NC 4.0, non-commercial use only. Predictions are computational; validate key kinase–substrate links experimentally._