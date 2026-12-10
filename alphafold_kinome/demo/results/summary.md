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

## KSEA (fold change `log2FC_treated_vs_ctrl`; 811 sites; substrate set = kinase rank ≤ 3 & tier ≥ medium; ≥ 5 sites)

| kinase | kinase_acc | n_sites | mean_log2FC | z | p | FDR |
|---|---|---|---|---|---|---|
| ATM | Q13315 | 50 | 0.675 | 6.58 | 4.64e-11 | 3.20e-09 |
| ATR | Q13535 | 51 | 0.618 | 6.05 | 1.44e-09 | 4.96e-08 |
| AKT2 | P31751 | 12 | -1.145 | -5.93 | 2.99e-09 | 6.88e-08 |
| AKT3 | Q9Y243 | 5 | -1.739 | -5.76 | 8.53e-09 | 1.47e-07 |
| SGK1 | O00141 | 9 | -1.192 | -5.34 | 9.20e-08 | 1.27e-06 |
| AKT1 | P31749 | 19 | -0.713 | -4.73 | 2.23e-06 | 2.56e-05 |
| PRKDC | P78527 | 50 | 0.453 | 4.3 | 1.72e-05 | 1.70e-04 |
| PRKCB | P05771 | 16 | -0.273 | -1.78 | 7.48e-02 | 5.91e-01 |
| STK4 | Q13043 | 15 | 0.349 | 1.77 | 7.70e-02 | 5.91e-01 |
| STK3 | Q13188 | 17 | 0.318 | 1.7 | 8.93e-02 | 6.16e-01 |
| MTOR | P42345 | 11 | -0.308 | -1.65 | 9.91e-02 | 6.22e-01 |
| PLK2 | Q9NYY3 | 6 | -0.414 | -1.6 | 1.11e-01 | 6.36e-01 |
| PRKCA | P17252 | 37 | -0.142 | -1.55 | 1.20e-01 | 6.39e-01 |
| PAK2 | Q13177 | 6 | -0.377 | -1.46 | 1.44e-01 | 7.09e-01 |
| HIPK2 | Q9H2X6 | 6 | -0.361 | -1.41 | 1.60e-01 | 7.34e-01 |
| PAK3 | O75914 | 6 | -0.343 | -1.34 | 1.79e-01 | 7.73e-01 |
| GSK3A | P49840 | 5 | 0.408 | 1.21 | 2.25e-01 | 7.80e-01 |
| ADRBK1 | P25098 | 5 | 0.404 | 1.2 | 2.30e-01 | 7.80e-01 |
| GSK3B | P49841 | 13 | 0.263 | 1.2 | 2.31e-01 | 7.80e-01 |
| PIM1 | P11309 | 16 | 0.232 | 1.15 | 2.49e-01 | 7.80e-01 |

![ksea](ksea.png)


_AlphaFold Kinome data: CC BY-NC 4.0, non-commercial use only. Predictions are computational; validate key kinase–substrate links experimentally._