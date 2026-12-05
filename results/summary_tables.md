# Verified Experimental Benchmark Results (30 Paired Runs)

All experiments enforce identical starting populations per run, exact evaluation budget counting ($`\text{FE} = \text{FE}_{\max}`$), and paired Wilcoxon signed-rank statistical testing ($`\alpha = 0.05`$).

## 1. Shifted Benchmarks at $`D = 10`$ ($`N = 25`$, $`\text{FE}_{\max} = 2{,}000`$, 30 Runs)

| Func | Landscape Class | PSO Mean (Med) | DE Mean (Med) | GWO Mean (Med) | ELRO Mean (Med) | ELRO vs P / D / G |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **$`F_1`$ Sphere** | Unimodal Separable | 2.082 (1.915) | 3.468 (0.788) | 575.59 (353.34) | **4.00e-06 (4.07e-06)** | + / + / + |
| **$`F_2`$ Schw. 2.22** | Unimodal Separable | 0.295 (0.278) | 0.227 (0.209) | 4.332 (2.859) | **5.29e-04 (5.65e-04)** | + / + / + |
| **$`F_3`$ Ellipsoid** | Ill-Conditioned | 2.46e+04 (1.84e+04) | 3.72e+04 (4.58e+03) | 1.11e+07 (8.48e+06) | **0.487 (0.473)** | + / + / + |
| **$`F_4`$ Rosenbrock** | Non-Separable Valley | 106.79 (82.30) | 2.30e+04 (100.55) | 2.72e+04 (2.76e+04) | **9.979 (7.035)** | + / + / + |
| **$`F_5`$ Schw. 1.2** | Coupled Unimodal | 79.01 (73.77) | 117.32 (81.27) | 1.47e+03 (1.18e+03) | **0.129 (0.033)** | + / + / + |
| **$`F_6`$ Zakharov** | Coupled Non-Sep. | 1.305 (1.124) | 7.959 (5.064) | 87.89 (79.77) | **1.20e-03 (4.36e-04)** | + / + / + |
| **$`F_7`$ Rastrigin** | Multimodal Sep. | **21.85 (20.96)** | 40.68 (41.71) | 41.35 (39.79) | 31.29 (30.67) | - / + / + |
| **$`F_8`$ Ackley** | Multimodal Non-Sep. | 1.702 (1.824) | 1.281 (0.965) | 5.893 (4.782) | **1.050 (9.85e-04)** | + / = / + |
| **$`F_9`$ Griewank** | Multimodal Coupled | 0.904 (0.950) | 0.783 (0.785) | 4.680 (3.934) | **0.153 (0.127)** | + / + / + |
| **$`F_{10}`$ Levy** | Complex Valley | 0.032 (0.025) | **0.049 (0.018)** | 1.995 (1.343) | 2.347 (1.521) | - / - / = |
| **Friedman Mean Rank** | *(Lower is Better)* | **2.40** | **2.40** | **3.80** | **1.40 (#1)** | **8/0/2 · 8/1/1 · 9/1/0** |

## 2. Shifted Benchmarks at $`D = 30`$ ($`N = 30`$, $`\text{FE}_{\max} = 6{,}000`$, 30 Runs)

| Func | Landscape Class | PSO Mean (Med) | DE Mean (Med) | GWO Mean (Med) | ELRO Mean (Med) | ELRO vs P / D / G |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **$`F_1`$ Sphere** | Unimodal Separable | 62.99 (59.27) | 162.32 (71.17) | 8.46e+03 (8.27e+03) | **1.36e-05 (1.35e-05)** | + / + / + |
| **$`F_2`$ Schw. 2.22** | Unimodal Separable | 2.755 (2.768) | 1.610 (1.304) | 75.71 (76.67) | **1.91e-03 (1.83e-03)** | + / + / + |
| **$`F_3`$ Ellipsoid** | Ill-Conditioned | 3.97e+05 (3.15e+05) | 2.91e+05 (1.80e+05) | 1.13e+08 (1.09e+08) | **1.283 (1.342)** | + / + / + |
| **$`F_4`$ Rosenbrock** | Non-Separable Valley | 4.81e+03 (3.80e+03) | 1.46e+05 (7.68e+04) | 5.81e+06 (4.65e+06) | **90.73 (74.61)** | + / + / + |
| **$`F_5`$ Schw. 1.2** | Coupled Unimodal | 5.49e+03 (4.75e+03) | 6.85e+03 (6.44e+03) | 1.89e+04 (1.84e+04) | **113.63 (79.67)** | + / + / + |
| **$`F_6`$ Zakharov** | Coupled Non-Sep. | 93.64 (93.92) | 216.72 (217.99) | 508.01 (506.43) | **3.498 (2.836)** | + / + / + |
| **$`F_7`$ Rastrigin** | Multimodal Sep. | 109.41 (106.83) | 213.01 (216.64) | 205.01 (204.73) | **116.95 (105.96)** | = / + / + |
| **$`F_8`$ Ackley** | Multimodal Non-Sep. | 3.716 (3.826) | 3.606 (3.411) | 13.65 (13.79) | **3.766 (2.171)** | + / = / + |
| **$`F_9`$ Griewank** | Multimodal Coupled | 1.696 (1.622) | 2.240 (1.352) | 49.56 (47.24) | **0.083 (0.056)** | + / + / + |
| **$`F_{10}`$ Levy** | Complex Valley | **3.247 (1.735)** | 2.241 (2.098) | 27.79 (27.37) | 33.02 (26.83) | - / - / = |
| **Friedman Mean Rank** | *(Lower is Better)* | **2.30** | **2.60** | **3.90** | **1.20 (#1)** | **8/1/1 · 8/1/1 · 9/1/0** |

## 3. Constrained Engineering Design ($`N = 25`$, $`\text{FE}_{\max} = 2{,}000`$, 30 Runs)

| Problem | Dim | PSO Med [Best] | DE Med [Best] | GWO Med [Best] | ELRO Med [Best] |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **$`E_1`$ Spring Design** | 3 | 0.0131 [0.0127] | **0.0127 [0.0127]** | 0.0137 [0.0129] | 0.0131 [0.0127] |
| **$`E_2`$ Welded Beam** | 4 | 1.762 [1.730] | **1.730 [1.726]** | 1.787 [1.746] | 1.862 **[1.7251]** |
| **$`E_3`$ Pressure Vessel** | 4 | 6217.2 [5927.6] | **5906.1 [5887.7]** | 6729.8 [5954.1] | 6175.9 **[5885.4]** |

## 4. Component Ablation Impact ($`D = 10`$, 30 Runs)
Removing Phase-3 Hooke–Jeeves increases median error by **76× ($`F_1`$)**, **133× ($`F_2`$)**, **876× ($`F_3`$)**, and **2,352× ($`F_8`$)**. Removing State-B Elastic Rebound degrades coupled **$`F_5`$** and **$`F_6`$** by **~2.9×**.
