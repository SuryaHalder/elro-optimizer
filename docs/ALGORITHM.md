# Elastic Latch–Recoil Optimization (ELRO) — Detailed Algorithm Specification

## 1. Mechanical Inspiration
**Elastic Latch–Recoil Optimization (ELRO)** models a two-stage power-amplified spring–latch actuator:
- **Latch Release (Exploitation):** High-velocity directional release toward elite targets paired with a greedy follow-through momentum recoil along improving vectors.
- **Elastic Rebound (Stagnation Escape):** Sudden catapult rebound away from stalled basins via opposition reflection and heavy-tailed Cauchy jumps.

---

## 2. Three-Phase Optimization Architecture

Given search bounds $`\mathbf{l}, \mathbf{u} \in \mathbb{R}^D`$, domain span $`\mathbf{S} = \mathbf{u} - \mathbf{l}`$, population size $`N`$, and strict evaluation budget $`\mathrm{FE}_{\max}`$:

### Phase 1 — Initial Population Evaluation
Sample or accept $`N`$ initial agents uniformly in $`[\mathbf{l}, \mathbf{u}]^D`$ and evaluate $`\min(N, \mathrm{FE}_{\max})`$ points. Reserve 30% of the budget ($`p_{\mathrm{ref}} = 0.30`$) for Phase 3 local refinement:

```math
\mathrm{refineBudget} = \min\Big(\max\big(12,\, \mathrm{round}(0.30 \cdot \mathrm{FE}_{\max})\big),\; \mathrm{FE}_{\max} - \mathrm{FE}\Big)
```

```math
\mathrm{mainLimit} = \mathrm{FE}_{\max} - \mathrm{refineBudget}
```

---

### Phase 2 — Multi-State Elastic Latch Colony Search (First 70% of Evaluations)

At each generation while `evalCount < mainLimit`:

#### Step 2.1 — Elite Ranking
Sort population fitness ascending and extract the top $`K_{\mathrm{top}} = \max(2, \lceil 0.25 N \rceil)`$ elite pool with centroid $`\boldsymbol{\mu}_e`$ and coordinate dispersion vector:

```math
\boldsymbol{\sigma}_e = \mathrm{std}(\mathbf{X}_{\mathrm{elite}}) + 10^{-4}\,\mathbf{S}
```

#### Step 2.2 — Elite-Guided Restart Alarm
If `noImproveSteps` $`\ge \max(2N, 25)`$ while $`\mathrm{frac} = \mathrm{FE} / \mathrm{FE}_{\max} < 0.65`$ and sufficient Phase-2 budget remains, reset the worst $`\max(2, \lceil 0.30N \rceil)`$ agents alternately using truncated Cauchy variates $`c_{\mathrm{trunc}} = \mathrm{clip}(\tan(\pi(u - 0.5)), -3, 3)`$ and Gaussian noise $`\mathbf{z} \sim \mathcal{N}(\mathbf{0}, \mathbf{I})`$:

```math
\mathbf{x}_{\mathrm{odd}} = \mathrm{clip}\big(\mathbf{x}^* + 0.06\,\mathbf{c}_{\mathrm{trunc}} \odot \boldsymbol{\sigma}_e,\; \mathbf{l},\; \mathbf{u}\big)
```

```math
\mathbf{x}_{\mathrm{even}} = \mathrm{clip}\big(\boldsymbol{\mu}_e + 0.20\,\mathbf{z} \odot \boldsymbol{\sigma}_e,\; \mathbf{l},\; \mathbf{u}\big)
```

#### Step 2.3 — Per-Agent Behavioral State Selection
Each agent $`i`$ at rank $`r \in \{1,\dots,N\}`$ selects one of three behavioral states:

- **State B — Elastic Rebound** (triggered if $`\mathrm{iter} = 1`$ with $`r > \lceil 0.5N \rceil`$, or `stag(i) >= 3`; resets `stag(i) = 0`):
  - *Early Opposition Reflection* (`iter <= 2`, odd rebound count):

```math
\mathbf{u}_i = \mathbf{l} + \mathbf{u} - \mathbf{x}_i + 0.02\,\mathbf{S} \odot \mathbf{z}
```

  - *Optional Symmetric Coupling* (only if `SymmetryCoupling` is enabled for symmetric multi-subsystem problems): mirrors the first half of $`\mathbf{x}^*`$ onto the second half with $`[0.8, 1.2]`$ jitter.
  - *Truncated Cauchy Ballistic Jump* (default rebound):

```math
\mathbf{u}_i = \mathbf{x}^* + 0.05\,(1 - 0.6\,\mathrm{frac})\,\mathbf{c}_{\mathrm{trunc}} \odot (\boldsymbol{\sigma}_e + 0.02\,\mathbf{S})
```

- **State C — Damped Contraction** (triggered if $`\mathrm{frac} > 0.55`$):

```math
r(\mathrm{frac}) = \big[0.030\,(1 - 0.8\,\mathrm{frac})^{1.5} + 0.003\big]\,\mathbf{S}
```

```math
\mathbf{u}_i = \mathbf{x}^* + 0.5\big[0.45\,\mathbf{u} \odot (\mathbf{x}^* - \mathbf{x}_i) + 0.30\,(\mathbf{x}_{\mathrm{pbest}} - \mathbf{x}_i)\big] + r(\mathrm{frac}) \odot \mathbf{z}
```

- **State A — Latch Release** (default when $`\mathrm{frac} \le 0.55`$): applies `DE/current-to-pbest/1` mutation with binomial crossover rate $`\mathrm{CR} = 0.80 + 0.15\,\mathrm{frac}`$:

```math
F_1 = 0.55 + 0.35\,(1 - \mathrm{frac})\,u_1, \qquad F_2 = 0.35 + 0.25\,u_2
```

```math
\mathbf{m}_i = \mathbf{x}_i + F_1(\mathbf{x}^* - \mathbf{x}_i) + F_2(\mathbf{x}_{\mathrm{pbest}} - \mathbf{x}_i) + 0.45\,(1 - 0.4\,\mathrm{frac})\,(\mathbf{x}_{r_1} - \mathbf{x}_{r_2})
```

#### Step 2.4 — Greedy Acceptance & Momentum Recoil
If the trial candidate improves upon agent $`i`$'s current cost, accept it and reset `stag(i) = 0`. Furthermore, if the trial sets a new global best $`\mathbf{x}^*`$ and Phase-2 budget remains, immediately probe the follow-through momentum recoil:

```math
\mathbf{x}_{\mathrm{ext}} = \mathrm{clip}\big(\mathbf{u}_i + 0.65\,(\mathbf{u}_i - \mathbf{x}_i),\; \mathbf{l},\; \mathbf{u}\big)
```

---

### Phase 3 — Multi-Scale Hooke–Jeeves & Paired Refinement (Final 30% of Evaluations)
Initialize per-axis step sizes $`\boldsymbol{\delta} = 0.040\,\mathbf{S}`$ and interleave coordinate indices across halves when $`D`$ is even.

- **Coordinate Sweep:** Each coordinate $`d`$ probes $`+\delta_d`$ (and $`-\delta_d`$ only if $`+\delta_d`$ fails to improve $`f(\mathbf{x}^*)`$):

```math
\delta_d \leftarrow \min(0.15\,S_d,\; 1.20\,\delta_d) \quad (\text{on improvement})
```

```math
\delta_d \leftarrow \max(10^{-5}\,S_d,\; 0.50\,\delta_d) \quad (\text{if both directions fail})
```

- **Diagonal Pattern Move:** After any improving sweep from base point $`\mathbf{x}_{\mathrm{base}}`$, probe:

```math
\mathbf{x}_{\mathrm{pat}} = \mathrm{clip}\big(\mathbf{x}^* + 0.80\,(\mathbf{x}^* - \mathbf{x}_{\mathrm{base}}),\; \mathbf{l},\; \mathbf{u}\big)
```

- **Paired-Dimension Probes** (Sweep $`\ge 2`$, even $`D`$): Probe up to 3 half-coupled pairs $`(d, d + D/2)`$ jointly to traverse oblique ridges efficiently:

```math
\delta_{\mathrm{pair}} = 0.5\,(\delta_d + \delta_{d+D/2})
```

---

## 3. Complexity Analysis
Excluding user objective evaluation cost $`T_{\mathrm{obj}}`$, total algorithmic overhead is linear in dimension $`D`$:

```math
\mathrm{Time} = \mathcal{O}\big(\mathrm{FE}_{\max} \cdot D + T_{\mathrm{P2}}\,N\log N\big), \qquad \mathrm{Space} = \mathcal{O}(N \cdot D)
```

For complete literature attribution and clickable DOI links, see **[REFERENCES.md](REFERENCES.md)**.
