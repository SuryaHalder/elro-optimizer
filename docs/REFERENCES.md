# Academic Attribution & Verified Literature References

To ensure full academic transparency across computational intelligence and evolutionary optimization literature, this document maps every foundational algorithmic operator, baseline method, and benchmark protocol used in **Elastic Latch–Recoil Optimization (ELRO)** to its primary published source.

---

## 1. Component-by-Component Attribution Matrix

| Component / Idea in ELRO or Benchmarks | Mathematical / Algorithmic Basis | Primary Author(s) & Year | Paper Link (DOI) |
| :--- | :--- | :--- | :--- |
| **Differential Difference-Vector Mutation** | Foundational `DE` population mutation and binomial crossover | Storn & Price (1997), *J. Global Optim.* | https://doi.org/10.1023/A:1008202821328 |
| **State A (`DE/current-to-pbest/1` Update)** | Directed mutation combining global/elite attractors ($`\mathbf{x}^*`$ and $`\mathbf{x}_{p\mathrm{best}}`$) with peer difference vectors | Zhang & Sanderson (2009), *IEEE TEVC* (JADE) | https://doi.org/10.1109/TEVC.2009.2014613 |
| **State B Early Opposition Reflection** | Point reflection across box center ($`\mathbf{l} + \mathbf{u} - \mathbf{x}_i`$) to escape poor initial basins | Tizhoosh (2005), *IEEE CIMCA* | https://doi.org/10.1109/CIMCA.2005.1631345 |
| **State B Heavy-Tailed Cauchy & Elite Escape** | Generalized opposition restarts and heavy-tailed Cauchy escape leaps out of local optima | Wang, Wu, Rahnamayan, Liu, & Ventresca (2011), *Inf. Sci.* | https://doi.org/10.1016/j.ins.2011.03.016 |
| **Phase 3 Direct Pattern Search (`Hooke–Jeeves`)** | Adaptive coordinate axial sweeps paired with extrapolated diagonal pattern moves | Hooke & Jeeves (1961), *J. ACM* | https://doi.org/10.1145/321062.321069 |
| **Metaheuristic Survey & Hybrid Motivation** | Taxonomy and hybrid local–global synthesis context | Del Ser et al. (2019), *Swarm Evol. Comput.* | https://doi.org/10.1016/j.swevo.2019.04.008 |
| **Original Synthesis in This Archive (ELRO)** | Unified 3-state elastic latch–recoil state machine (Latch Release + $`0.65\times`$ Momentum Recoil, Elastic Rebound, Damped Contraction), Elite Restart Alarm, 70%/30% P2/P3 split, and paired-dimension interleaved sweeps | **Halder, S. (2026)** *(This work)* | `ELRO_Preprint` |

---

## 2. Baseline Algorithms & Benchmark Protocol References

| Baseline / Benchmark Item | Basis Used in `cpp/elro_benchmark.cpp` | Author(s) & Year | Paper Link (DOI) |
| :--- | :--- | :--- | :--- |
| **Standard PSO Baseline** | Velocity-position swarm update ($`c_1 = 2.0`$, $`c_2 = 2.0`$) | Kennedy & Eberhart (1995), *IEEE ICNN* | https://doi.org/10.1109/ICNN.1995.488968 |
| **PSO Linear Inertia Schedule** | Linear decay $`w: 0.90 \to 0.40`$ across iterations | Shi & Eberhart (1998), *IEEE ICEC* | https://doi.org/10.1109/ICEC.1998.699146 |
| **PSO Reflective Bound Handling** | Mirroring out-of-bounds position overshoot + $`-0.5\,\mathbf{v}`$ velocity reversal | Helwig, Branke, & Mostaghim (2013), *IEEE TEVC* | https://doi.org/10.1109/TEVC.2012.2189404 |
| **Canonical DE Baseline** | `DE/rand/1/bin` ($`F = 0.50, CR = 0.90`$) | Storn & Price (1997), *J. Global Optim.* | https://doi.org/10.1023/A:1008202821328 |
| **Grey Wolf Optimizer (GWO)** | $`\alpha, \beta, \delta`$ hierarchy with linearly decaying $`a: 2 \to 0`$ | Mirjalili, Mirjalili, & Lewis (2014), *Adv. Eng. Softw.* | https://doi.org/10.1016/j.advengsoft.2013.12.007 |
| **Shifted Optimum Protocol ($`\mathbf{o} \neq \mathbf{0}`$)** | Eliminating structural zero-bias in evolutionary metaheuristic testing | Kudela (2022), *Nature Mach. Intell.* | https://doi.org/10.1038/s42256-022-00579-0 |
| **Constrained Engineering Suite ($`E_1`$–$`E_3`$)** | Spring Design ($`D=3`$), Welded Beam ($`D=4`$), Pressure Vessel ($`D=4`$) formulations & penalties | Coello Coello (2000), *Comput. Ind.* | https://doi.org/10.1016/S0166-3615(99)00046-9 |
