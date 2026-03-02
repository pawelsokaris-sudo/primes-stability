"""
Retrograde Balancing Algorithm (RBA)

Deterministic analysis of prime number summatory stability.
Core algorithm: for each prime p, compute τ(p) — the number of greedy
partitioning steps needed to reach zero-sum balance using smaller primes.

Reference: Łuczak P. (2025) "Analiza Deterministycznej Stabilności Sumarycznej
w Zbiorze Liczb Pierwszych za Pomocą Metody Retrogradacyjnego Bilansowania"
"""

import math
from typing import Optional


def sieve_of_eratosthenes(limit: int) -> list[int]:
    """Generate all primes up to `limit` using Sieve of Eratosthenes."""
    if limit < 2:
        return []
    is_prime = [True] * (limit + 1)
    is_prime[0] = is_prime[1] = False
    for i in range(2, int(math.sqrt(limit)) + 1):
        if is_prime[i]:
            for j in range(i * i, limit + 1, i):
                is_prime[j] = False
    return [i for i in range(2, limit + 1) if is_prime[i]]


def compute_tau(target: int, primes: list[int],
                exclude: Optional[set[int]] = None) -> dict:
    """
    Compute τ(p) — convergence time for prime `target`.

    Algorithm (Retrograde Balancing / Greedy Oscillator):
    1. Initialize: sum_up = target, sum_down = 0
    2. Iterate through primes < target in descending order
    3. Add each prime to the smaller sum (greedy rule)
    4. Record step k where sum_up == sum_down (balance achieved)

    Args:
        target: The target prime number
        primes: Sorted list of all primes (ascending)
        exclude: Optional set of primes to skip (for perturbation tests)

    Returns:
        dict with keys:
            - tau: convergence step (None if no balance found)
            - steps: total steps taken
            - trajectory: list of (step, difference) tuples
            - balance_step_parity: 'odd' or 'even' (parity of τ)
            - primes_used: number of primes consumed before balance
    """
    if exclude is None:
        exclude = set()

    # Get primes smaller than target, descending
    candidates = [p for p in reversed(primes) if p < target and p not in exclude]

    sum_up = target
    sum_down = 0
    trajectory = [(0, abs(sum_up - sum_down))]
    tau = None

    for step, p in enumerate(candidates, start=1):
        # Greedy rule: add to the smaller sum
        if sum_up <= sum_down:
            sum_up += p
        else:
            sum_down += p

        diff = abs(sum_up - sum_down)
        trajectory.append((step, diff))

        if diff == 0 and tau is None:
            tau = step

    return {
        'tau': tau,
        'steps': len(candidates),
        'trajectory': trajectory,
        'balance_step_parity': 'odd' if tau and tau % 2 == 1 else 'even' if tau else None,
        'primes_used': tau if tau else len(candidates),
        'final_diff': abs(sum_up - sum_down),
    }


def compute_all_tau(primes: list[int], max_index: Optional[int] = None,
                    progress_callback=None) -> list[dict]:
    """
    Compute τ(p) for all primes in the list.

    Args:
        primes: List of primes (ascending)
        max_index: If set, only compute for primes[:max_index]
        progress_callback: Optional callable(i, total) for progress reporting

    Returns:
        List of result dicts (one per prime)
    """
    targets = primes[:max_index] if max_index else primes
    results = []

    for i, p in enumerate(targets):
        if p <= 2:
            # Trivial cases
            results.append({
                'prime': p, 'tau': None, 'steps': 0,
                'balance_step_parity': None, 'final_diff': p,
            })
            continue

        result = compute_tau(p, primes)
        result['prime'] = p
        result['index'] = i
        results.append(result)

        if progress_callback and (i + 1) % 100 == 0:
            progress_callback(i + 1, len(targets))

    return results


def find_clusters(results: list[dict], threshold: int = 50,
                  window: int = 20) -> list[dict]:
    """
    Find clusters of high-complexity primes (high τ values).

    Args:
        results: Output from compute_all_tau
        threshold: Minimum τ to consider as "high complexity"
        window: Primes within this index range form a cluster

    Returns:
        List of cluster dicts with members and statistics
    """
    high_tau = [(r['prime'], r['tau'], r['index'])
                for r in results if r.get('tau') and r['tau'] >= threshold]

    if not high_tau:
        return []

    clusters = []
    current_cluster = [high_tau[0]]

    for item in high_tau[1:]:
        if item[2] - current_cluster[-1][2] <= window:
            current_cluster.append(item)
        else:
            if len(current_cluster) >= 2:
                clusters.append(_cluster_stats(current_cluster))
            current_cluster = [item]

    if len(current_cluster) >= 2:
        clusters.append(_cluster_stats(current_cluster))

    return clusters


def _cluster_stats(members):
    primes = [m[0] for m in members]
    taus = [m[1] for m in members]
    return {
        'range': (min(primes), max(primes)),
        'count': len(members),
        'max_tau': max(taus),
        'max_prime': primes[taus.index(max(taus))],
        'mean_tau': sum(taus) / len(taus),
        'members': [(p, t) for p, t in zip(primes, taus)],
    }


def perturbation_test(target: int, primes: list[int],
                      removals: list[int]) -> list[dict]:
    """
    Test system resilience by removing specific primes.

    Args:
        target: Target prime
        primes: Full prime list
        removals: List of primes to remove one at a time

    Returns:
        List of results for each perturbation
    """
    baseline = compute_tau(target, primes)
    results = [{'removed': None, 'tau': baseline['tau'], 'label': 'baseline'}]

    for r in removals:
        result = compute_tau(target, primes, exclude={r})
        result['removed'] = r
        result['label'] = f'without {r}'
        results.append(result)

    return results


if __name__ == '__main__':
    import time

    print("Retrograde Balancing Algorithm — Quick Test")
    print("=" * 50)

    # Generate primes up to 15000 (covers the 13687 cluster)
    primes = sieve_of_eratosthenes(15000)
    print(f"Generated {len(primes)} primes up to {primes[-1]}")

    # Test on p = 13687 (the record holder)
    result = compute_tau(13687, primes)
    print(f"\ntau(13687) = {result['tau']} steps")
    print(f"  Parity: {result['balance_step_parity']}")

    # Perturbation: remove 13681
    result_perturbed = compute_tau(13687, primes, exclude={13681})
    print(f"\ntau(13687) without 13681 = {result_perturbed['tau']} steps")
    print(f"  Speed-up: {result['tau']}x -> {result_perturbed['tau']}x "
          f"({result['tau'] / result_perturbed['tau']:.1f}x faster)")

    # Compute all tau for first 500 primes
    print(f"\nComputing tau for first 500 primes...")
    t0 = time.time()
    all_results = compute_all_tau(primes, max_index=500)
    elapsed = time.time() - t0
    print(f"  Done in {elapsed:.2f}s")

    # Stats
    valid = [r for r in all_results if r.get('tau')]
    no_balance = [r for r in all_results if r.get('tau') is None and r['prime'] > 2]
    max_result = max(valid, key=lambda r: r['tau'])
    print(f"  Balanced: {len(valid)}/{len(all_results)}")
    print(f"  No balance: {[r['prime'] for r in no_balance]}")
    print(f"  Max tau: {max_result['tau']} at p={max_result['prime']}")
