# Results

## 2026-12-19: comparison with Harvey (1993), Table 1

**Question.** The rebuild does not match the final allele levels in the
paper's Figure 2 (README, "How close is this to the paper?"). Harvey (1993)
re-implemented the model and reports, in his Table 1, 20 runs of 500
generations. Does this rebuild match Harvey's re-implementation?

**Prediction (written before the run).** The share of `?` alleles after 500
generations, without mutation, falls in Harvey's range (0.063-0.200) in at
least 15 of 20 seeds: ~60%. The basis: at 50 generations the rebuild already
had 19-27% `?`, falling; Harvey reports a slow decline to 5-20%.

**Setup.** `harvey_check.py`, which calls the rebuild's own functions from
`baldwin_effect.py` unchanged: population 1000, 20 genes, 1000 learning
trials, seeds 1-20, 500 generations, mutation 0 (as Harvey; Hinton & Nowlan
mention no mutation), and the default 0.001 as a comparison. Commit: the one
that adds this file (base ec0bb54).

```bash
python3 harvey_check.py                        # -> output/harvey_check_mut0.json
python3 harvey_check.py --mutation-rate 0.001  # -> output/harvey_check_mut0.001.json
```

**Results.** Share of `?` after 500 generations:

| | median | range | runs in Harvey's range | runs with a locus >50% `?` | runs with a locus 100% `?` |
|---|---|---|---|---|---|
| Harvey (1993), Table 1 | 0.111 | 0.063-0.200 | - | 20 of 20 | 19 of 20 |
| Rebuild, mutation 0 | 0.105 | 0.057-0.200 | 18 of 20 | 19 of 20 | 17 of 20 |
| Rebuild, mutation 0.001 | 0.107 | 0.063-0.136 | 20 of 20 | 14 of 20 | 0 of 20 |

Median share of `?` over time (20 seeds): mutation 0: 0.50, 0.32, 0.24, 0.18,
0.15, 0.10 at generations 0, 20, 50, 100, 200, 499; mutation 0.001 almost the
same.

**Prediction vs outcome.** Predicted ~60% that at least 15 of 20 runs fall in
Harvey's range; outcome 18 of 20: met.

**Reading.**

- Without mutation the rebuild agrees closely with Harvey's re-implementation,
  in the overall share of `?` and in loci left fixed on `?` (17 vs 19 of 20 runs).
- Both differ from the paper's Figure 2 (about 45% `?`, flat from about
  generation 20). Harvey could not account for the paper's level either and
  suggests a programming idiosyncrasy or that the hand-drawn graph is only
  indicative. This is consistent with the gap lying in the paper's figure
  rather than in the rebuild, but the cause is not established.
- With mutation 0.001 the overall share is about the same, but no locus is
  fully fixed on `?`.
- Remaining difference from Harvey's model: this rebuild scores success on
  trial t as 1 + 19(1000 - t + 1)/1000 (20 on the first trial), Harvey as
  1 + 19(1000 - i)/1000 (19.981). Not tested whether this matters.

Second opinion (Codex): loop, per-locus counts, table transcription and seed
reproducibility confirmed; the generation label and the fitness-formula note
were added after its review.
