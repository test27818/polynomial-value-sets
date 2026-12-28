# Polynomial value sets modulo primes

[中文](README.md) · [Progress](PROGRESS.md) · [Lecture notes](docs/lecture.md) · [Growth problem](docs/large-numbers.md) · [Checks](checks/README.md)

For a monic polynomial $`P\in\mathbb Z[X]`$, let $`f(P,p)=\#P(\mathbb F_p)`$. Which pairs $`(n,\alpha)`$, with $`n=\deg P`$, satisfy

```math
 \sup_{p\ \mathrm{prime}}\left|f(P,p)-\alpha p\right|<\infty
```

for at least one such polynomial? The same bound must work at every prime. Finitely many exceptional primes can be absorbed into the constant.

**The classification remains open.** The [eight examples](README.md) include the constant polynomial 1. The original lecture treats degrees below 60 and several infinite families. Subject to the structural inputs in [V5-005](manuscripts/V5-aux.txt#L161-L220) and [V5-006](manuscripts/V5-aux.txt#L223-L263), no new pair occurs through degree 24,000 inclusive. The [full sieve run](checks/results/sieve-24000.txt) leaves two profiles in degree 22,800. Both require a terminal pure fifth power and $`24\alpha=4`$, whereas the bound for that terminal factor gives $`24\alpha\le3`$.

For a possible new pair, the research manuscripts narrow the proportions to $`1/24,1/12,1/8`$. None of the three is claimed to occur. The reductions at [V2-048](manuscripts/V2-ratios.txt#L742-L813) and [V2-054](manuscripts/V2-ratios.txt#L1157-L1305) do not use the transcendence hypothesis of the separate degree-bound argument.

## Three distinctions that matter

1. A common fixed-point proportion on all arithmetic cosets supplies a necessary condition. The original problem also imposes a bounded error. The stronger denominator conjecture is still open.
2. The bound of 37 in [V2-041](manuscripts/V2-height.txt#L729-L824) counts indecomposable factors of degree at least 13. The much larger total-degree bound $`n<\Phi^{\circ37}(5)`$ assumes additional structural and transcendence inputs. Here $`\Phi`$ measures the size of results of a straight-line program starting at 0 and 1, with arithmetic and real exponentiation.
3. The programme for comparing the degree bound with Graham's number remains incomplete. The [large-number register](catalog/phi.md) reaches note 130. The hypotheses used in individual comparison lemmas must hold simultaneously for each allowed programme.

## Reproduction

Run from the repository root using Python 3.10+ with assertions enabled.

```sh
python -B verify.py
python -B verify.py --sieve
python -B verify.py --windows
```

The first command uses only the standard library. The second runs the original sieves and checks the two residual profiles. The third requires NumPy and checks the integer computations for [V2-054](manuscripts/V2-ratios.txt#L1157-L1305) and [V2-057](manuscripts/V2-ratios.txt#L1443-L1578). See [recorded outputs](checks/results).

The manuscripts are in Chinese. The [main register](catalog/main.md) lists 478 records and links to 139 selected texts. The snapshot covers project material dated 15–18 December 2026. Later branch manuscripts are distinguished from the conclusions recorded at round 23. This is an AI-assisted research archive. The scripts verify specified finite calculations. They do not certify all mathematical inputs or supply a formal proof.
