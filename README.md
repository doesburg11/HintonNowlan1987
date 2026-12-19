# The Baldwin Effect — Hinton & Nowlan (1987)

A Python reimplementation of the simulation from:

> Hinton, G. E., & Nowlan, S. J. (1987). *How Learning Can Guide Evolution.*
> Complex Systems, 1, 495–502.

The paper's puzzle: how can evolution find a needle in a haystack when the
haystack has no gradient to climb? Its answer is the **Baldwin effect** —
learning during an individual's lifetime can turn a flat, gradient-less
fitness landscape into a smooth one that natural selection *can* climb,
without the learned trait ever being directly written into the genome.

## The setup

Each individual has a genome of 20 genes. Each gene is one of:

| Symbol | Meaning |
|---|---|
| `1` | correct allele, fixed by genetics ("innate knowledge") |
| `0` | incorrect allele, fixed by genetics |
| `?` | plastic allele — resolved by learning during the individual's life |

**Fitness landscape (needle in a haystack):** of the 2²⁰ possible phenotypes
(each gene expressed as correct/incorrect), exactly **one** — all 20 genes
correct — gives high fitness. Every other phenotype gets the same low
baseline fitness. There is no partial credit for "close" genomes, so a pure
genetic search has nothing to hill-climb.

**Learning:** an individual with any fixed-incorrect gene can *never* express
the correct phenotype, no matter how much it learns. An individual whose
non-plastic genes are all correct, however, can potentially stumble onto the
right phenotype by guessing random 0/1 values for its plastic genes, up to
~1000 trials in its lifetime. If it has *k* plastic genes, each trial
succeeds with probability 0.5^k. The fewer trials it needs, the higher its
fitness:

- found on trial 1 (e.g. no plastic genes left, already correct) → fitness ≈ 20 (max)
- found late in the 1000-trial budget → fitness barely above baseline
- never found within the budget → fitness = 1 (baseline)

This is the trick: individuals that are genetically *close* to the answer
(few plastic genes needed) tend to find it faster and score higher, even
though the genome itself never encodes the full solution. Learning converts
the flat landscape into a gradient that selection can follow.

## The algorithm

A standard generational genetic algorithm. The reproduction operators —
fitness-proportionate selection, single-point crossover, and per-gene
mutation — are Holland's genetic algorithm from *Adaptation in Natural and
Artificial Systems* (1975; see [References](#references)). Hinton & Nowlan's
contribution isn't a new algorithm; it's the plastic-allele fitness
landscape layered on top of it, which is what turns the needle-in-a-haystack
search into something Holland's GA can actually climb.

1. **Initialize** a population of 1000 individuals; each gene is correct
   with probability 0.25, incorrect with probability 0.25, and plastic
   otherwise (≈50%).
2. **Evaluate fitness** of every individual via the learning process above
   (vectorized with a geometric distribution instead of literally looping
   over 1000 trials per individual — statistically equivalent, much faster).
3. **Select** parents by fitness-proportionate (roulette wheel) selection.
4. **Crossover**: single-point crossover on parent pairs.
5. **Mutate**: each gene independently has a small chance of becoming a
   random allele (correct/incorrect/plastic).
6. Repeat for 50 generations, recording the proportion of correct,
   incorrect, and plastic alleles each generation.

## Running it

```bash
python3 baldwin_effect.py
```

Useful flags: `--pop-size`, `--generations`, `--mutation-rate`,
`--max-learning-trials`, `--seed`, `--out`. Run `python3 baldwin_effect.py -h`
for the full list.

The script prints per-generation stats and writes a plot to
`baldwin_effect.png`.

## Result

![Baldwin effect simulation results](baldwin_effect.png)

Reading the plot:

- **Incorrect alleles collapse almost to zero** by around generation 15 — a
  fixed-wrong gene dooms an individual regardless of learning, so selection
  purges it quickly.
- **Correct alleles rise** from ~25% to ~75%, driven by the fitness gradient
  that learning creates around the single correct genotype.
- **Plastic alleles decline but never disappear**, settling around 24%. This
  is the paper's central finding: learning smooths the landscape enough for
  evolution to make progress, but genetic assimilation is only partial — a
  meaningful fraction of the genome stays plastic even after many
  generations.
- **Mean fitness** climbs from 1 to ~19 as the population improves, while
  **best fitness** hits the maximum of 20 as soon as a lucky, low-plasticity,
  high-fitness individual appears for selection to amplify (around
  generation 15 here).

## How close is this to the paper?

Checked 2026-12-17 against Figure 2 of the paper, by eye, and with 20 seeds
(0-19) per setting. Shares of alleles after 50 generations:

| | correct | incorrect | plastic |
|---|---|---|---|
| Paper, Figure 2 (one typical run) | about 55% | 0% | about 45% |
| This script, default (mutation 0.001) | 70-81% | 0% | 19-30% |
| This script, `--mutation-rate 0` | 73-81% | 0% | 19-27% |

- **The pattern is the same:** incorrect alleles disappear, correct alleles
  spread, plastic alleles decline but persist.
- **The levels are not.** The paper's curves are flat from about generation 20;
  here correct alleles are still rising at generation 50.
- The paper does not mention mutation, but leaving it out does not close the
  gap. The reason for the difference has not been found.
- The paper reports that evolution without learning never solved the problem.
  This script has no version without learning, so that is not tested here.

```bash
for s in $(seq 0 19); do python3 baldwin_effect.py --seed $s --out /tmp/hn.png | tail -2; done
```

## Comparison with Harvey (1993), 500 generations

Harvey (1993) re-implemented the model and ran it 20 times for 500
generations (his Table 1). `harvey_check.py` repeats that with this script's
own functions, seeds 1-20 (checked 2026-12-19; details in
[RESULTS.md](RESULTS.md)):

| Share of `?` alleles after 500 generations | median | range | runs with a locus 100% `?` |
|---|---|---|---|
| Harvey (1993), Table 1 | 0.111 | 0.063-0.200 | 19 of 20 |
| This script, `--mutation-rate 0` | 0.105 | 0.057-0.200 | 17 of 20 |
| This script, mutation 0.001 (default) | 0.107 | 0.063-0.136 | 0 of 20 |

- Without mutation the rebuild agrees closely with Harvey: 18 of 20 runs fall
  in his range, and in most runs some loci end fixed on `?`, as he found.
- So the rebuild matches Harvey's re-implementation, and both differ from the
  paper's Figure 2 (about 45% `?`, flat from about generation 20). Harvey
  could not account for the paper's level either; he suggests a programming
  idiosyncrasy or that the hand-drawn graph is only indicative.
- With the default mutation rate the overall share is about the same, but no
  locus is fully fixed on `?`.
- Small remaining difference: this script scores success on trial t as
  1 + 19(1000 - t + 1)/1000, Harvey as 1 + 19(1000 - i)/1000.

```bash
python3 harvey_check.py                        # mutation 0
python3 harvey_check.py --mutation-rate 0.001
```

## References

- Hinton, G. E., & Nowlan, S. J. (1987). *How Learning Can Guide Evolution.*
  Complex Systems, 1, 495–502.
- Harvey, I. (1993). *The Puzzle of the Persistent Question Marks: A Case
  Study of Genetic Drift.* Proceedings of the Fifth International Conference
  on Genetic Algorithms (ICGA-93); also Sussex CSRP 278.
- Holland, J. H. (1975). *Adaptation in Natural and Artificial Systems.*
  University of Michigan Press.
