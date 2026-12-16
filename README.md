# Random-cluster connectivity on chains of vertex pairs

[Read the working paper](paper.md) · [Verification script](check_chain.py) · [Expected output](chain.log) · [Release v1.0](https://github.com/SteveAltes/random-cluster-chains/releases/tag/v1.0)

## What the paper proves

Replace each node of a finite tree with two vertices. Allow a rung within each pair and any of the four possible edges between adjacent pairs. Choose two nodes and ask, at each, whether its two vertices are connected by a path anywhere in the graph.

The paper proves that these two events are nonnegatively correlated for every positive cluster parameter and arbitrary positive edge activities. In fact, every edge-activity coefficient of the covariance numerator is nonnegative at every positive cluster parameter.

**Scope:** This is a special case of [Çiçeksiz and Ravichandran, Conjecture 6.3](https://arxiv.org/html/2610.00549v1#S6). The two events must each concern a designated pair. The argument does not cover arbitrary choices of four terminals or settle the [general problem](https://lefttosolve.com/physics/p/random-cluster-connectivity-positive-correlation).

## How the argument works

A two-state transfer matrix tracks connectivity along the path between the chosen nodes. When both end pairs are identified, two distinct components may already span the path. Accounting for that case gives a corrected determinant identity. An expansion over odd subsets then yields a nonnegative representation. Off-path branches reduce to weighted rungs.

A ten-vertex example has two consecutive negative coefficients in the cluster parameter. This rules out one proposed way of proving positivity, not the connectivity inequality.

## Reproduce the exact checks

Use Python 3.10 or later. In a fresh virtual environment, run:

```sh
python -m pip install sympy==1.14.0
python check_chain.py
```

Compare the output with [chain.log](chain.log). The program checks the transfer matrix for all 16 edge subsets and both input states, verifies the local polynomial identities, and enumerates complementary subsets for one through five links. It also checks weighted chains with rungs for one through three links, keeping the cluster parameter symbolic. The proof for arbitrary length and the reduction of branches are in the paper, not inferred from these tests.

## Attribution and review status

Steve Altes and Remy Altes directed the research. Perplexity Computer developed the mathematics, performed the computations, wrote the code and manuscript, and conducted the initial self-review.

This is a working paper, not an independently peer-reviewed result. No priority claim is made. Corrections and references to related work are welcome through [GitHub Issues](https://github.com/SteveAltes/random-cluster-chains/issues).
