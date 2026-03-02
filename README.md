# Primes Stability

**Deterministic Stability Analysis of Prime Numbers via Retrograde Balancing**

> For every prime p, there exists a partition of smaller primes into two sets whose sums are equal.
> The question is: **how many greedy steps does it take to find it?**

---

## Key Discovery

**Prime 13687 requires 97 greedy steps to balance — but only 7 if you remove prime 13681.**

A locally optimal choice leads to a globally suboptimal trajectory. This is not a failure of the primes; it's a property of the algorithm's greedy strategy encountering a *local minimum trap*.

This finding is the empirical foundation of [ALT-13687](https://github.com/pawelsokaris-sudo/forge-case-zero) — the principle that a system can operate correctly while following the most expensive possible trajectory.

---

## The Algorithm

**Retrograde Balancing Algorithm (RBA)** — a greedy oscillator for prime partitioning:

```
For a target prime p:
  1. Initialize: sum_up = p, sum_down = 0
  2. Iterate through primes < p in descending order
  3. Add each prime to the smaller sum (greedy rule)
  4. Record step τ where |sum_up - sum_down| = 0
```

**τ(p)** = convergence time = number of steps to reach zero-sum balance.

### Formal Definition

```
τ(p) = min{k ≥ 1 | D_k = 0}

where D_k = |Σ_up - Σ_down| after k steps of greedy partitioning
```

---

## Quick Start

```bash
# 1. Quick test — verify τ(13687) = 97
cd src
python rba.py

# 2. Full analysis with visualizations (2500 primes)
cd scripts
python analyze.py

# 3. Custom range
python analyze.py --primes 5000 --limit 50000 --output results
```

### Requirements

```bash
pip install matplotlib   # for visualizations (optional — data output works without it)
```

No other dependencies. Pure Python, standard library only for core algorithm.

---

## Results

### Empirical Findings (N=2500, primes up to ~22000)

| Finding | Value |
|---------|-------|
| **Balanced primes** | 2498/2500 (99.9%) |
| **No balance found** | Only p=3 and p=7 |
| **Record τ** | τ(13687) = 97 |
| **High-complexity cluster** | p ∈ [13600, 14000] |
| **Exponential decay** | Step frequency follows power law (R² ≈ 0.99) |
| **Odd-step dominance** | ~70% of top-50 τ values occur at odd steps |
| **Perturbation resilience** | Removing p=13681 → τ drops from 97 to 7 |

### Vertical Step Stability

Balance points cluster on specific step numbers ("sticky steps"), forming visible vertical lines on the stability map. The frequency of these lines decays exponentially with step depth — the deeper you go, the fewer solutions exist.

### The 13687 Anomaly

The cluster at p ∈ [13600, 14000] contains primes with anomalously high convergence resistance:

| Prime | τ(p) | Classification |
|-------|------|---------------|
| 13613 | 89 | High complexity |
| 13627 | 91 | High complexity |
| 13649 | 93 | High complexity |
| **13687** | **97** | **Record (max)** |

The phenomenon is not explained by prime gap size (correlation r ≈ 0.13, p > 0.3).

---

## Repository Structure

```
primes-stability/
├── README.md                  ← this file
├── src/
│   └── rba.py                 ← core algorithm (τ computation, clusters, perturbation)
├── scripts/
│   └── analyze.py             ← full analysis with 5 visualizations
├── results/                   ← generated output
│   ├── tau_data.json           ← computed τ(p) for all primes
│   └── figures/
│       ├── stability_map.png   ← Grand Stability Map
│       ├── step_frequency.png  ← Vertical Steps + exponential decay
│       ├── cluster_detail.png  ← p ∈ [13000, 14500] zoom
│       ├── parity_analysis.png ← Odd vs even convergence
│       └── perturbation_test.png ← p=13687 resilience test
└── paper/
    ├── 13687_EN.pdf            ← Full paper (English)
    └── 13687_PL.pdf            ← Full paper (Polish)
```

---

## Connection to ActProof

The Retrograde Balancing Algorithm is the theoretical foundation of [ActProof](https://github.com/pawelsokaris-sudo/ActProof-DS) — a diagnostic framework for AI system monitoring.

**The key insight transfers directly:**

| Primes Domain | AI Systems Domain |
|--------------|-------------------|
| τ(p) = convergence time | CC(t) = control cost |
| Greedy strategy → local minimum trap | Safety layers → masking degradation |
| Removing one prime changes trajectory dramatically | Changing one component can reduce system stress |
| Balance exists but path matters | Alignment exists but trajectory cost matters |

> *If the system works but the cost of steering is rising — don't fix the system. Change the trajectory.*

---

## Author

**Paweł Łuczak**
Sokaris Oprogramowanie · Independent Researcher
29 years of production software engineering.

---

## License

MIT
