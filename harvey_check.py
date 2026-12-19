"""
Compare this rebuild with Harvey (1993), "The Puzzle of the Persistent
Question Marks", Table 1: 20 runs of 500 generations, population 1000,
reporting per run the final proportion of '?' alleles, the number of loci
with more than 50% '?', and the number of loci with 100% '?'.

Uses the rebuild's own GA functions unchanged (baldwin_effect.py); only the
loop is repeated here so that per-locus counts can be recorded. One small
difference from Harvey's model remains: the rebuild scores success on trial t
as 1 + 19(1000 - t + 1)/1000 (20 on the first trial), Harvey as
1 + 19(1000 - i)/1000 (19.981 on the first trial); innate solvers get 20 in both.

    python3 harvey_check.py                     # mutation 0, 20 seeds
    python3 harvey_check.py --mutation-rate 0.001
"""

from __future__ import annotations

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

import numpy as np

from baldwin_effect import (
    PLASTIC,
    INCORRECT,
    Config,
    crossover,
    evaluate_fitness,
    initialize_population,
    mutate,
    select_parents,
)

# Harvey (1993), Table 1: final proportion of ?s, loci >50% ?, loci 100% ?
HARVEY_TABLE_1 = [
    (0.063, 1, 1), (0.109, 2, 2), (0.082, 1, 1), (0.123, 2, 2),
    (0.118, 2, 2), (0.074, 1, 1), (0.107, 2, 2), (0.200, 4, 4),
    (0.134, 3, 2), (0.092, 2, 0), (0.108, 2, 2), (0.093, 2, 1),
    (0.150, 3, 3), (0.150, 3, 3), (0.112, 2, 2), (0.100, 2, 2),
    (0.093, 2, 1), (0.121, 2, 1), (0.115, 2, 2), (0.115, 1, 1),
]


def run_one(cfg: Config) -> dict:
    rng = np.random.default_rng(cfg.seed)
    genome = initialize_population(cfg, rng)
    plastic_share = []
    # Same order as baldwin_effect.run_simulation: record, then reproduce.
    # After the loop, 'genome' is the population after cfg.generations
    # rounds of reproduction; it is recorded as the final state.
    for _ in range(cfg.generations):
        plastic_share.append(float(np.mean(genome == PLASTIC)))
        fitness = evaluate_fitness(genome, cfg, rng)
        parents = select_parents(genome, fitness, rng)
        genome = mutate(crossover(parents, cfg, rng), cfg, rng)
    per_locus_plastic = np.mean(genome == PLASTIC, axis=0)
    return {
        "seed": cfg.seed,
        "final_plastic": float(np.mean(genome == PLASTIC)),
        "final_incorrect": float(np.mean(genome == INCORRECT)),
        "loci_over_50pct_plastic": int(np.sum(per_locus_plastic > 0.5)),
        "loci_100pct_plastic": int(np.sum(per_locus_plastic == 1.0)),
        "plastic_at_gen_50": plastic_share[50] if len(plastic_share) > 50 else None,
        "plastic_share_by_generation": plastic_share,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mutation-rate", type=float, default=0.0)
    ap.add_argument("--generations", type=int, default=500)
    ap.add_argument("--seeds", type=int, default=20)
    ap.add_argument("--first-seed", type=int, default=1)
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    base = Config(generations=args.generations, mutation_rate=args.mutation_rate)
    cfgs = [replace(base, seed=s)
            for s in range(args.first_seed, args.first_seed + args.seeds)]
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        runs = list(ex.map(run_one, cfgs))

    finals = np.array([r["final_plastic"] for r in runs])
    h_finals = np.array([h[0] for h in HARVEY_TABLE_1])
    lo, hi = h_finals.min(), h_finals.max()
    summary = {
        "mutation_rate": args.mutation_rate,
        "generations": args.generations,
        "pop_size": base.pop_size,
        "seeds": [r["seed"] for r in runs],
        "final_plastic_min": float(finals.min()),
        "final_plastic_median": float(np.median(finals)),
        "final_plastic_max": float(finals.max()),
        "runs_within_harvey_range": int(np.sum((finals >= lo) & (finals <= hi))),
        "runs_with_a_locus_100pct_plastic": int(sum(r["loci_100pct_plastic"] > 0 for r in runs)),
        "harvey_final_plastic_range": [float(lo), float(hi)],
        "harvey_final_plastic_median": float(np.median(h_finals)),
        "harvey_runs_with_a_locus_100pct_plastic": sum(h[2] > 0 for h in HARVEY_TABLE_1),
    }
    if args.generations != 500:
        print(f"note: {args.generations} generations; Harvey's Table 1 is at 500")
    end = f"?@{args.generations}"
    print(f"{'seed':>4} {end:>6} {'>50%':>5} {'100%':>5} {'0s':>6}")
    for r in runs:
        print(f"{r['seed']:>4} {r['final_plastic']:6.3f} {r['loci_over_50pct_plastic']:5d} "
              f"{r['loci_100pct_plastic']:5d} {r['final_incorrect']:6.3f}")
    for k, v in summary.items():
        if k != "seeds":
            print(f"{k}: {v}")

    out = Path(args.out or f"output/harvey_check_mut{args.mutation_rate:g}.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"summary": summary, "runs": runs}, indent=1) + "\n")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
