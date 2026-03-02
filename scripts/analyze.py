"""
Visualization and analysis for Retrograde Balancing Algorithm results.

Generates:
1. Grand Stability Map — τ(p) vs prime index
2. Vertical Steps analysis — step frequency with exponential decay fit
3. Cluster detail — zoom on p ∈ [13600, 14000]
4. Perturbation test — 13687 baseline vs removals
5. Parity analysis — odd vs even convergence steps
"""

import sys
import os
import json
import time
import math

# Add src to path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
from rba import (sieve_of_eratosthenes, compute_tau, compute_all_tau,
                 find_clusters, perturbation_test)

try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.ticker as ticker
    HAS_MATPLOTLIB = True
except ImportError:
    HAS_MATPLOTLIB = False
    print("matplotlib not installed. Install with: pip install matplotlib")
    print("Continuing with data-only output (no figures).\n")


def run_full_analysis(n_primes=2500, prime_limit=25000, output_dir='results'):
    """Run the full analysis from the paper."""

    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(os.path.join(output_dir, 'figures'), exist_ok=True)

    print("=" * 60)
    print("Retrograde Balancing Algorithm — Full Analysis")
    print("=" * 60)

    # 1. Generate primes
    print(f"\n[1/6] Generating primes up to {prime_limit}...")
    primes = sieve_of_eratosthenes(prime_limit)
    print(f"  Found {len(primes)} primes (last: {primes[-1]})")

    # 2. Compute tau for all
    print(f"\n[2/6] Computing tau(p) for first {n_primes} primes...")
    t0 = time.time()

    def progress(i, total):
        print(f"  {i}/{total} ({100*i/total:.0f}%)", end='\r')

    results = compute_all_tau(primes, max_index=n_primes,
                              progress_callback=progress)
    elapsed = time.time() - t0
    print(f"  Done in {elapsed:.1f}s                    ")

    # Stats
    valid = [r for r in results if r.get('tau') is not None]
    no_balance = [r for r in results if r.get('tau') is None and r['prime'] > 2]

    print(f"\n  Summary:")
    print(f"  - Balanced:    {len(valid)}/{len(results)}")
    print(f"  - No balance:  {[r['prime'] for r in no_balance]}")

    if valid:
        taus = [r['tau'] for r in valid]
        max_r = max(valid, key=lambda r: r['tau'])
        print(f"  - Max tau:     {max_r['tau']} at p={max_r['prime']}")
        print(f"  - Mean tau:    {sum(taus)/len(taus):.1f}")
        print(f"  - Median tau:  {sorted(taus)[len(taus)//2]}")

    # 3. Cluster analysis
    print(f"\n[3/6] Finding high-complexity clusters...")
    clusters = find_clusters(results, threshold=50)
    for i, c in enumerate(clusters):
        print(f"  Cluster {i+1}: p in [{c['range'][0]}, {c['range'][1]}]")
        print(f"    Members: {c['count']}, Max tau: {c['max_tau']} at p={c['max_prime']}")
        for p, t in c['members']:
            marker = " <-- RECORD" if t == c['max_tau'] else ""
            print(f"      p={p:>6}  tau={t:>3}{marker}")

    # 4. Vertical steps analysis (step frequency)
    print(f"\n[4/6] Analyzing vertical steps (step frequencies)...")
    step_counts = {}
    for r in valid:
        tau = r['tau']
        step_counts[tau] = step_counts.get(tau, 0) + 1

    sorted_steps = sorted(step_counts.items())
    print(f"  Unique tau values: {len(sorted_steps)}")
    print(f"  Top 10 most common steps:")
    top_steps = sorted(step_counts.items(), key=lambda x: -x[1])[:10]
    for step, count in top_steps:
        parity = "odd" if step % 2 == 1 else "even"
        print(f"    tau={step:>3} ({parity}): {count} primes")

    # 5. Parity analysis
    print(f"\n[5/6] Parity analysis...")
    odd_count = sum(1 for r in valid if r['tau'] % 2 == 1)
    even_count = sum(1 for r in valid if r['tau'] % 2 == 0)
    print(f"  Odd tau:  {odd_count} ({100*odd_count/len(valid):.1f}%)")
    print(f"  Even tau: {even_count} ({100*even_count/len(valid):.1f}%)")

    # Top 50 parity
    top50 = sorted(valid, key=lambda r: -r['tau'])[:50]
    odd_top50 = sum(1 for r in top50 if r['tau'] % 2 == 1)
    print(f"  Top 50 highest tau — odd: {odd_top50}/50 ({100*odd_top50/50:.0f}%)")

    # 6. Perturbation test on p=13687
    print(f"\n[6/6] Perturbation test on p=13687...")
    if 13687 in primes:
        # Find nearby large primes to remove
        nearby = [p for p in primes if 13680 <= p < 13687]
        removals = nearby + [2, 3, 5, 7, 11, 13]
        pert_results = perturbation_test(13687, primes, removals)
        for pr in pert_results:
            tau_str = str(pr['tau']) if pr['tau'] else 'NONE'
            print(f"  {pr['label']:>20}: tau = {tau_str}")
    else:
        print("  13687 not in prime list (increase prime_limit)")
        pert_results = []

    # Save data
    print(f"\n--- Saving results to {output_dir}/ ---")

    # Save tau data as JSON
    data_out = {
        'n_primes': n_primes,
        'prime_limit': prime_limit,
        'results': [
            {'prime': r['prime'], 'tau': r.get('tau'), 'parity': r.get('balance_step_parity')}
            for r in results
        ],
        'clusters': clusters,
        'stats': {
            'balanced': len(valid),
            'no_balance': [r['prime'] for r in no_balance],
            'max_tau': max_r['tau'] if valid else None,
            'max_prime': max_r['prime'] if valid else None,
        }
    }
    with open(os.path.join(output_dir, 'tau_data.json'), 'w') as f:
        json.dump(data_out, f, indent=2)
    print(f"  Saved: {output_dir}/tau_data.json")

    # Generate figures
    if HAS_MATPLOTLIB:
        _plot_stability_map(results, output_dir)
        _plot_step_frequency(step_counts, output_dir)
        _plot_cluster_detail(results, output_dir)
        _plot_parity(valid, output_dir)
        if pert_results:
            _plot_perturbation(pert_results, output_dir)

    print(f"\nDone!")
    return results


def _plot_stability_map(results, output_dir):
    """Figure 1: Grand Stability Map — tau(p) vs prime."""
    valid = [(r['prime'], r['tau']) for r in results if r.get('tau')]

    fig, ax = plt.subplots(figsize=(14, 6))
    primes_vals = [v[0] for v in valid]
    tau_vals = [v[1] for v in valid]

    ax.scatter(primes_vals, tau_vals, s=4, c='crimson', alpha=0.6,
               edgecolors='none', zorder=2)

    # Highlight the 13687 cluster
    cluster = [(p, t) for p, t in valid if 13600 <= p <= 14000 and t >= 50]
    if cluster:
        ax.scatter([c[0] for c in cluster], [c[1] for c in cluster],
                   s=30, c='blue', marker='D', zorder=3, label='13.6k cluster')

    # Mark p=13687
    rec = [v for v in valid if v[0] == 13687]
    if rec:
        ax.scatter([rec[0][0]], [rec[0][1]], s=100, c='gold', marker='*',
                   edgecolors='black', zorder=4, linewidths=0.5)
        ax.annotate(f'p=13687\nτ={rec[0][1]}', xy=(rec[0][0], rec[0][1]),
                    xytext=(rec[0][0]+300, rec[0][1]-5),
                    fontsize=9, fontweight='bold',
                    arrowprops=dict(arrowstyle='->', color='black', lw=1.2))

    ax.set_xlabel('Prime p', fontsize=12)
    ax.set_ylabel('Convergence time τ(p)', fontsize=12)
    ax.set_title('Grand Stability Map — Retrograde Balancing Algorithm', fontsize=14)
    ax.legend(loc='upper left')
    ax.grid(True, alpha=0.3)

    path = os.path.join(output_dir, 'figures', 'stability_map.png')
    fig.savefig(path, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved: {path}")


def _plot_step_frequency(step_counts, output_dir):
    """Figure 2: Vertical Steps — frequency per step with decay fit."""
    steps = sorted(step_counts.keys())
    counts = [step_counts[s] for s in steps]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 8), height_ratios=[2, 1])

    # Bar chart colored by parity
    colors = ['#e74c3c' if s % 2 == 1 else '#3498db' for s in steps]
    ax1.bar(steps, counts, color=colors, alpha=0.8, width=0.8)
    ax1.set_xlabel('Convergence step τ', fontsize=11)
    ax1.set_ylabel('Number of primes', fontsize=11)
    ax1.set_title('Vertical Step Stability — Step Frequency Distribution', fontsize=13)

    # Legend
    from matplotlib.patches import Patch
    ax1.legend(handles=[
        Patch(facecolor='#e74c3c', label='Odd steps'),
        Patch(facecolor='#3498db', label='Even steps')
    ], loc='upper right')

    # Exponential decay fit (log-linear)
    log_counts = [math.log(c) if c > 0 else 0 for c in counts]
    if len(steps) > 2:
        # Simple linear regression on log
        n = len(steps)
        sx = sum(steps)
        sy = sum(log_counts)
        sxy = sum(x * y for x, y in zip(steps, log_counts))
        sx2 = sum(x * x for x in steps)
        denom = n * sx2 - sx * sx
        if denom != 0:
            b = (n * sxy - sx * sy) / denom
            a = (sy - b * sx) / n
            r2 = 1 - sum((y - (a + b*x))**2 for x, y in zip(steps, log_counts)) / \
                 max(sum((y - sy/n)**2 for y in log_counts), 1e-10)

            fit_x = list(range(min(steps), max(steps) + 1))
            fit_y = [math.exp(a + b * x) for x in fit_x]
            ax1.plot(fit_x, fit_y, 'k--', linewidth=1.5, alpha=0.7,
                     label=f'Exp decay (R²={r2:.4f})')
            ax1.legend(loc='upper right')

            # Shannon entropy
            total = sum(counts)
            probs = [c / total for c in counts if c > 0]
            entropy = -sum(p * math.log2(p) for p in probs)
            max_entropy = math.log2(len(probs))

            ax2.bar(steps, [math.log(c) if c > 0 else 0 for c in counts],
                    color='#2ecc71', alpha=0.7, width=0.8)
            ax2.set_xlabel('Convergence step τ', fontsize=11)
            ax2.set_ylabel('log(count)', fontsize=11)
            ax2.set_title(f'Log-scale — Shannon entropy: {entropy:.2f} / {max_entropy:.2f} '
                          f'({100*entropy/max_entropy:.0f}%)', fontsize=11)
            ax2.grid(True, alpha=0.3)

    fig.tight_layout()
    path = os.path.join(output_dir, 'figures', 'step_frequency.png')
    fig.savefig(path, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved: {path}")


def _plot_cluster_detail(results, output_dir):
    """Figure 3: Cluster detail — zoom on p ∈ [13000, 14500]."""
    cluster_data = [(r['prime'], r['tau']) for r in results
                    if r.get('tau') and 13000 <= r['prime'] <= 14500]
    if not cluster_data:
        return

    fig, ax = plt.subplots(figsize=(12, 5))
    primes_vals = [c[0] for c in cluster_data]
    tau_vals = [c[1] for c in cluster_data]

    # Color by tau intensity
    colors = ['#e74c3c' if t >= 80 else '#f39c12' if t >= 50 else '#95a5a6'
              for t in tau_vals]
    ax.bar(primes_vals, tau_vals, color=colors, width=8, alpha=0.8)

    # Highlight record
    rec = [(p, t) for p, t in cluster_data if p == 13687]
    if rec:
        ax.annotate(f'p=13687\nτ={rec[0][1]} (RECORD)',
                    xy=(rec[0][0], rec[0][1]),
                    xytext=(rec[0][0]+200, rec[0][1]+5),
                    fontsize=10, fontweight='bold', color='darkred',
                    arrowprops=dict(arrowstyle='->', color='darkred', lw=1.5))

    ax.set_xlabel('Prime p', fontsize=12)
    ax.set_ylabel('Convergence time τ(p)', fontsize=12)
    ax.set_title('High-Complexity Cluster: p ∈ [13000, 14500]', fontsize=13)
    ax.axhspan(80, max(tau_vals) + 10, alpha=0.1, color='red',
               label='τ ≥ 80 (high complexity)')
    ax.axhspan(50, 80, alpha=0.1, color='orange', label='τ ≥ 50')
    ax.legend(loc='upper left')
    ax.grid(True, alpha=0.3)

    path = os.path.join(output_dir, 'figures', 'cluster_detail.png')
    fig.savefig(path, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved: {path}")


def _plot_parity(valid, output_dir):
    """Figure 4: Parity analysis of convergence steps."""
    taus = [r['tau'] for r in valid]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    # Overall parity
    odd = sum(1 for t in taus if t % 2 == 1)
    even = len(taus) - odd
    ax1.pie([odd, even], labels=[f'Odd ({odd})', f'Even ({even})'],
            colors=['#e74c3c', '#3498db'], autopct='%1.1f%%',
            startangle=90, textprops={'fontsize': 12})
    ax1.set_title('Overall τ(p) Parity', fontsize=13)

    # Top 50 parity
    top50 = sorted(valid, key=lambda r: -r['tau'])[:50]
    odd50 = sum(1 for r in top50 if r['tau'] % 2 == 1)
    even50 = 50 - odd50
    ax2.pie([odd50, even50], labels=[f'Odd ({odd50})', f'Even ({even50})'],
            colors=['#e74c3c', '#3498db'], autopct='%1.1f%%',
            startangle=90, textprops={'fontsize': 12})
    ax2.set_title('Top 50 Highest τ(p) — Parity', fontsize=13)

    fig.suptitle('Empirical Odd-Step Dominance', fontsize=14, y=1.02)
    fig.tight_layout()
    path = os.path.join(output_dir, 'figures', 'parity_analysis.png')
    fig.savefig(path, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved: {path}")


def _plot_perturbation(pert_results, output_dir):
    """Figure 5: Perturbation test results for p=13687."""
    fig, ax = plt.subplots(figsize=(10, 5))

    labels = [pr['label'] for pr in pert_results]
    taus = [pr['tau'] if pr['tau'] else 0 for pr in pert_results]
    colors = ['#2ecc71' if pr['removed'] is None else
              '#e74c3c' if pr['tau'] and pr['tau'] < 20 else '#3498db'
              for pr in pert_results]

    bars = ax.barh(labels, taus, color=colors, alpha=0.8)

    # Annotate values
    for bar, tau in zip(bars, taus):
        if tau > 0:
            ax.text(bar.get_width() + 1, bar.get_y() + bar.get_height()/2,
                    str(tau), va='center', fontsize=10, fontweight='bold')

    ax.set_xlabel('Convergence time τ', fontsize=12)
    ax.set_title('Perturbation Test: p=13687 — Removing Single Primes', fontsize=13)
    ax.invert_yaxis()
    ax.grid(True, alpha=0.3, axis='x')

    path = os.path.join(output_dir, 'figures', 'perturbation_test.png')
    fig.savefig(path, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved: {path}")


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description='RBA Full Analysis')
    parser.add_argument('--primes', type=int, default=2500,
                        help='Number of primes to analyze (default: 2500)')
    parser.add_argument('--limit', type=int, default=25000,
                        help='Sieve limit (default: 25000)')
    parser.add_argument('--output', type=str, default='results',
                        help='Output directory (default: results)')
    args = parser.parse_args()

    run_full_analysis(n_primes=args.primes, prime_limit=args.limit,
                      output_dir=args.output)
