# Elastic Latch–Recoil Optimization (ELRO)

**Hybrid Multi-State Evolutionary Optimizer with Multi-Scale Hooke–Jeeves Refinement**  
**Author:** Surya Halder (Department of Electrical Engineering, National Institute of Technology, Durgapur, India)  
**ORCID:** https://orcid.org/0009-0007-8329-7792 · **Email:** hsurya2005@gmail.com  
**Repository:** https://github.com/SuryaHalder/elro-optimizer  
**License:** **Copyright © 2026 Surya Halder — All Rights Reserved** *(see [LICENSE](LICENSE) & [NOTICE.md](NOTICE.md))*

> **IMPORTANT LICENSE NOTICE:** This repository is **not** open-source software. No permission is granted to copy, run, modify, redistribute, or use this algorithm, code, or reported results in any research paper, thesis, or software project without **prior written permission** from **Surya Halder**.

---

## Overview

**Elastic Latch–Recoil Optimization (ELRO)** is a domain-agnostic black-box continuous optimizer designed for **Computer Science**, **Electrical Engineering**, **Machine Learning**, and **Control/Physical Simulation**. Modeling a two-stage elastic latch-release and rebound actuator, ELRO partitions any strict evaluation budget ($`\mathrm{FE}_{\max}`$) into two complementary phases:

1. **Phase 2 (70% Budget) — Multi-State Elastic Latch Colony Search:**
   - **State A (Latch Release):** `DE/current-to-pbest/1` difference-vector leaps paired with an immediate **0.65× greedy momentum recoil** when global best $`\mathbf{x}^*`$ improves.
   - **State B (Elastic Rebound):** Opposition reflection across domain center (early iterations) and truncated Cauchy heavy-tailed leaps (stagnation $`\ge 3`$) + an **Elite-Guided Restart Alarm** resetting stalled tails.
   - **State C (Damped Contraction):** Contracting Gaussian envelope around $`\mathbf{x}^*`$ after 55% of evaluations.
2. **Phase 3 (30% Budget) — Deterministic Multi-Scale Hooke–Jeeves Refinement:**
   - Adaptive $`\pm\delta_d`$ coordinate probes (1.20× expansion / 0.50× halving), **0.80× diagonal pattern extrapolation**, and coupled paired-dimension probes to conquer narrow ill-conditioned valleys.

![ELRO Architecture Flowchart](docs/figures/fig1_elro_architecture.png)

Full mathematical derivations are documented in **[docs/ALGORITHM.md](docs/ALGORITHM.md)** and verified literature DOIs in **[docs/REFERENCES.md](docs/REFERENCES.md)**.

---

## Key Verified Results (30 Independent Paired Runs)

Benchmarked against **Standard PSO**, **Canonical DE/rand/1/bin**, and **Grey Wolf Optimizer (GWO)** on 10 shifted CEC-style functions ($`F_1`$–$`F_{10}`$, optimum displaced away from zero to eliminate origin bias):

| Benchmark Suite | PSO Rank | DE Rank | GWO Rank | **ELRO Rank** | ELRO Wilcoxon Wins ($`p < 0.05`$) |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **$`D = 10`$ (2,000 FEs)** | 2.40 | 2.40 | 3.80 | **1.40 (#1)** | **8/10 vs PSO · 8/10 vs DE · 9/10 vs GWO** |
| **$`D = 30`$ (6,000 FEs)** | 2.30 | 2.60 | 3.90 | **1.20 (#1)** | **8/10 vs PSO · 8/10 vs DE · 9/10 vs GWO** |

### Convergence & Multi-Algorithm Comparison Across All 10 Benchmarks

![All-10 Shifted Benchmarks Convergence D=10](docs/figures/fig2_convergence_d10.png)

![All-10 Shifted Benchmarks Convergence D=30](docs/figures/fig5_convergence_d30.png)

![Final Median Error Comparison Across D=10 and D=30](docs/figures/fig6_all_functions_comparison.png)

![Friedman Ranks and Wilcoxon Summary](docs/figures/fig3_friedman_ranks.png)

![Component Ablation Study](docs/figures/fig4_ablation_impact.png)

Detailed numerical tables across all shifted, constrained engineering ($`E_1`$–$`E_3`$), and ablation tests are available in **[results/summary_tables.md](results/summary_tables.md)** alongside raw CSV files in **[results/](results/)**.

---

## Quick Start

### C++17 (`cpp/elro.hpp`)
Header-only library with zero external dependencies:
```bash
cd cpp
g++ -O3 -std=c++17 elro_benchmark.cpp -o elro_benchmark
./elro_benchmark
```

### MATLAB / Octave (`matlab/elro.m`)
Pure standalone `.m` implementation requiring zero toolboxes:
```matlab
cd matlab
run_elro_demo
```
