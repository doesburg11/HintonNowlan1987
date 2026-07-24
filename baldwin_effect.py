"""
Baldwin effect simulation, after Hinton, G.E. & Nowlan, S.J. (1987),
"How Learning Can Guide Evolution", Complex Systems 1, 495-502.

Each individual has a genome of 20 genes. Each gene is one of:
    1  -> correct allele, fixed by genetics ("innate knowledge")
    0  -> incorrect allele, fixed by genetics
    ?  -> plastic allele, resolved by learning (trial-and-error) during
          the individual's lifetime

The fitness landscape is a needle-in-a-haystack: of the 2^20 possible
phenotypes (each gene expressed as correct/incorrect), exactly one --
all 20 genes correct -- gives high fitness. Every other phenotype gives
the same low baseline fitness, with no gradient to climb genetically.

An individual with any fixed-incorrect gene can never express the
correct phenotype, learned or not. An individual with only correct/
plastic genes can potentially discover the correct phenotype by
guessing random 0/1 values for its plastic genes, up to a fixed
number of learning trials per lifetime. The fewer trials it needs,
the higher its fitness -- so learning does not directly encode the
solution in the genome, but it lets otherwise-equivalent genomes be
distinguished by fitness, creating a gradient for selection to climb
("the Baldwin effect").
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass, field

import numpy as np
import matplotlib.pyplot as plt

# Allele encoding
CORRECT = 1
PLASTIC = 0
INCORRECT = -1
ALLELES = np.array([INCORRECT, PLASTIC, CORRECT])


@dataclass
class Config:
    genome_length: int = 20
    pop_size: int = 1000
    generations: int = 50
    max_learning_trials: int = 1000
    mutation_rate: float = 0.001       # per-gene probability of mutation
    crossover_rate: float = 1.0        # probability a mating pair recombines
    # fitness if correct phenotype is never found
    base_fitness: float = 1.0
    # fitness of an individual born already correct
    max_fitness: float = 20.0
    # initial fraction of fixed-correct alleles
    p_init_correct: float = 0.25
    # initial fraction of fixed-incorrect alleles
    p_init_incorrect: float = 0.25
    # remaining probability mass (0.5 by default) is plastic '?'
    seed: int | None = 42


@dataclass
class History:
    correct: list = field(default_factory=list)
    incorrect: list = field(default_factory=list)
    plastic: list = field(default_factory=list)
    mean_fitness: list = field(default_factory=list)
    best_fitness: list = field(default_factory=list)


def initialize_population(
    cfg: Config, rng: np.random.Generator
) -> np.ndarray:
    r = rng.random((cfg.pop_size, cfg.genome_length))
    genome = np.full(
        (cfg.pop_size, cfg.genome_length), PLASTIC, dtype=np.int8
    )
    genome[r < cfg.p_init_correct] = CORRECT
    incorrect_cutoff = cfg.p_init_correct + cfg.p_init_incorrect
    genome[(r >= cfg.p_init_correct) & (r < incorrect_cutoff)] = INCORRECT
    return genome


def evaluate_fitness(
    genome: np.ndarray, cfg: Config, rng: np.random.Generator
) -> np.ndarray:
    """
    Individuals with a fixed-incorrect gene can never reach the correct
    phenotype -> baseline fitness.

    Otherwise the individual has k plastic genes; each learning trial
    guesses all k independently with p=0.5 of being correct, so a trial
    succeeds with probability 0.5**k. The number of trials until first
    success is geometrically distributed; we sample it directly rather
    than simulating trial-by-trial (statistically equivalent, far
    cheaper). If the correct phenotype is found within the lifetime's
    trial budget, fitness scales linearly with trials saved; otherwise
    fitness falls back to baseline.
    """
    pop_size = genome.shape[0]
    has_wrong_fixed = np.any(genome == INCORRECT, axis=1)
    num_plastic = np.sum(genome == PLASTIC, axis=1)

    fitness = np.full(pop_size, cfg.base_fitness, dtype=np.float64)

    viable = ~has_wrong_fixed
    k = num_plastic[viable]
    p_success = np.power(0.5, k.astype(np.float64))
    # 1-indexed trial of first success
    trials_needed = rng.geometric(p_success)

    found = trials_needed <= cfg.max_learning_trials
    viable_fitness = np.full(k.shape, cfg.base_fitness, dtype=np.float64)
    t = trials_needed[found]
    fitness_range = cfg.max_fitness - cfg.base_fitness
    viable_fitness[found] = cfg.base_fitness + fitness_range * (
        cfg.max_learning_trials - t + 1
    ) / cfg.max_learning_trials

    fitness[viable] = viable_fitness
    return fitness


def select_parents(
    genome: np.ndarray, fitness: np.ndarray, rng: np.random.Generator
) -> np.ndarray:
    """Fitness-proportionate (roulette wheel) selection, with replacement."""
    probs = fitness / fitness.sum()
    idx = rng.choice(len(fitness), size=len(fitness), p=probs)
    return genome[idx]


def crossover(
    parents: np.ndarray, cfg: Config, rng: np.random.Generator
) -> np.ndarray:
    """Single-point crossover on consecutive pairs of the
    (already-shuffled-by-selection) parent population."""
    offspring = parents.copy()
    for i in range(0, cfg.pop_size - 1, 2):
        if rng.random() < cfg.crossover_rate:
            point = rng.integers(1, cfg.genome_length)
            offspring[i, point:], offspring[i + 1, point:] = (
                parents[i + 1, point:].copy(),
                parents[i, point:].copy(),
            )
    return offspring


def mutate(
    genome: np.ndarray, cfg: Config, rng: np.random.Generator
) -> np.ndarray:
    """Each gene independently mutates to a uniformly random allele
    (correct/incorrect/plastic) with probability mutation_rate."""
    mutate_mask = rng.random(genome.shape) < cfg.mutation_rate
    new_alleles = rng.choice(ALLELES, size=genome.shape)
    return np.where(mutate_mask, new_alleles, genome)


def run_simulation(cfg: Config) -> History:
    rng = np.random.default_rng(cfg.seed)
    genome = initialize_population(cfg, rng)
    history = History()
    total_genes = cfg.pop_size * cfg.genome_length

    for gen in range(cfg.generations):
        fitness = evaluate_fitness(genome, cfg, rng)

        history.correct.append(np.sum(genome == CORRECT) / total_genes)
        history.incorrect.append(np.sum(genome == INCORRECT) / total_genes)
        history.plastic.append(np.sum(genome == PLASTIC) / total_genes)
        history.mean_fitness.append(float(fitness.mean()))
        history.best_fitness.append(float(fitness.max()))

        print(
            f"gen {gen:3d}  correct={history.correct[-1]:.3f}  "
            f"incorrect={history.incorrect[-1]:.3f}  "
            f"plastic={history.plastic[-1]:.3f}  "
            f"mean_fitness={history.mean_fitness[-1]:.3f}  "
            f"best_fitness={history.best_fitness[-1]:.3f}"
        )

        parents = select_parents(genome, fitness, rng)
        offspring = crossover(parents, cfg, rng)
        genome = mutate(offspring, cfg, rng)

    return history


def plot_history(history: History, cfg: Config, out_path: str) -> None:
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 9), sharex=True)

    gens = range(cfg.generations)
    ax1.plot(gens, history.correct, label="correct (1)", color="#2ca02c")
    ax1.plot(gens, history.incorrect, label="incorrect (0)", color="#d62728")
    ax1.plot(gens, history.plastic, label="plastic (?)", color="#1f77b4")
    ax1.set_ylabel("proportion of alleles")
    ax1.set_ylim(0, 1)
    ax1.set_title(
        f"Hinton & Nowlan (1987) Baldwin effect simulation\n"
        f"genome length={cfg.genome_length}, population={cfg.pop_size}, "
        f"max learning trials={cfg.max_learning_trials}"
    )
    ax1.legend(loc="center right")
    ax1.grid(alpha=0.3)

    ax2.plot(
        gens, history.mean_fitness, label="mean fitness", color="#9467bd"
    )
    ax2.plot(
        gens,
        history.best_fitness,
        label="best fitness",
        color="#8c564b",
        linestyle="--",
    )
    ax2.set_xlabel("generation")
    ax2.set_ylabel("fitness")
    ax2.legend(loc="lower right")
    ax2.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    print(f"\nSaved plot to {out_path}")


def parse_args() -> tuple[Config, str]:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--genome-length", type=int, default=20)
    p.add_argument("--pop-size", type=int, default=1000)
    p.add_argument("--generations", type=int, default=50)
    p.add_argument("--max-learning-trials", type=int, default=1000)
    p.add_argument("--mutation-rate", type=float, default=0.001)
    p.add_argument("--crossover-rate", type=float, default=1.0)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--out", type=str, default="baldwin_effect.png")
    args = p.parse_args()

    cfg = Config(
        genome_length=args.genome_length,
        pop_size=args.pop_size,
        generations=args.generations,
        max_learning_trials=args.max_learning_trials,
        mutation_rate=args.mutation_rate,
        crossover_rate=args.crossover_rate,
        seed=args.seed,
    )
    return cfg, args.out


if __name__ == "__main__":
    cfg, out_path = parse_args()
    history = run_simulation(cfg)
    plot_history(history, cfg, out_path)
