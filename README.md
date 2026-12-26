# An Exact Certificate for 3-Edge-Choosability of a 16-Vertex Cubic Graph

陈冯鹏宇 · Beijing Forestry University · 26 December 2026 · Preprint

[Read the paper](Cubic16.pdf) · [Certificate](certificate.csv) · [Verifier](verify.py) · [Generator](generate.py)

**Abstract.** We prove that a particular cubic graph on 16 vertices has list chromatic index three. Its eight 1-factorizations split evenly between the two signs, so the signed count vanishes. We apply a coefficient constraint of Dvořák to the three colours listed on a single edge. The constraint leaves 1,858 possible supports for each colour. For 1,856 supports, a matching and a nonzero integer coefficient certify a proper colouring. The remaining two supports are the endpoint stars. A separate coefficient calculation rules out both ways a star could occur twice.

## 1. Graph and main result

Let $G$ have vertices $0,\ldots,15$. Associate the following triples with the vertices in order. Join two vertices when their triples share two symbols.

~~~text
102 207 324 824 548 568 163 016 213 537 435 637 605 507 678 728
~~~

This gives a simple cubic graph with 24 edges. Number the edges from 0 to 23 in lexicographic order of their endpoint pairs, smaller endpoint first. In particular, $e_6=(2,8)$.

**Theorem.** For every assignment of a set of three distinct colours to each edge of $G$, there is a proper edge colouring that uses a listed colour on each edge. Consequently, $\chi'_\ell(G)=\chi'(G)=3$.

The triples are the faces of a projective-plane triangulation in Galié [1, Example 7.10, p. 15]. Its dual is $G$. The signed count of its 1-factorizations is zero [1], so the central coefficient alone is inconclusive. We use coefficients of smaller graphs obtained by first colouring selected edges. All lists are fixed in advance. The proof does not determine the edge-paintability index.

## 2. Two polynomial tests

For an edge subset $F$, write $P_F$ for the product, over all vertices, of the Vandermonde determinants on their incident edges in $F$. For indices $i<j$ meeting at a vertex the factor is $x_j-x_i$. Empty products equal one. Put $P=P_{E(G)}$. Its degree is $16\cdot 3=48$. A choice of edge colours makes $P_F$ nonzero precisely when it properly colours the edges in $F$.

**Grid fact.** If a polynomial of degree at most $\sum_i t_i$ has a nonzero coefficient at exponent vector $t$, it is nonzero somewhere on any product of sets of sizes at least $t_i+1$ [2]. Indeed, restrict to those sizes and reduce modulo the monic vanishing polynomial of each coordinate set. Reduction lowers total degree in every changed monomial, so it preserves the indicated coefficient. A reduced polynomial vanishing on the grid is zero by successive univariate interpolation.

**Support equation.** Suppose a list assignment $L$ is uncolourable. For a colour $c$, put $S_c=\{i:c\in L(e_i)\}$. Let $b=(2,\ldots,2)$ and let $u_i$ be the coordinate unit vectors. Define

$$
A_{ij}=[x^{b-u_i+u_j}]P.
$$

Then $A\mathbf{1}_{S_c}=0$ for every colour $c$. This is Dvořák's constraint [3, Theorem 5 in the preprint], applied to the line graph. Here is the argument in this case.

Represent every colour by its own indeterminate $y_c$ over the rationals and work in the rational function field. The same colour has the same value everywhere. Reduce $P$ modulo $\prod_{c\in L(e_j)}(x_j-y_c)$ in each coordinate $j$. The result is zero by grid interpolation. In particular the coefficient of $x^{b-u_i}$ is zero. The target monomial has degree 47 in the edge variables, so the only contributing reductions lower total degree by exactly one. They replace $x_j^3$ by $(\sum_{c\in L(e_j)} y_c)x_j^2$ for $j\ne i$. The diagonal entries $A_{ii}=[x^b]P$ are zero by the grid fact. Equating the coefficient of each $y_c$ gives the claimed equations.

## 3. Supports through a fixed edge

Call a nonempty set $S$ a candidate if $A\mathbf{1}_S=0$ and $6\in S$. A colour on the list of edge 6 must have a candidate support under the uncolourability assumption. The following finite calculation is detailed in Section 4.

| Size of $S$ | 3 | 6 | 9 | 12 | 15 | 18 | 21 | 24 | Total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Candidates | 2 | 49 | 324 | 728 | 572 | 162 | 20 | 1 | 1,858 |
| Witnesses | 0 | 49 | 324 | 728 | 572 | 162 | 20 | 1 | 1,856 |

**Single-colour witnesses.** For each candidate of size at least six the certificate gives a matching $M\subseteq S$ with $3|M|=|S|$. For $F=E(G)\setminus M$ it gives a nonzero integer

$$
[x^t]P_F,\qquad t_i=2-\mathbf{1}_{i\in S}\quad (i\in F).
$$

If $S=S_c$, colour $M$ with $c$ and delete $c$ everywhere else. Each remaining list has size $t_i+1$. Deleting a matching removes four conflict pairs per edge, so $\deg P_F=48-4|M|$. Also $\sum_{i\in F} t_i=48-|M|-|S|=48-4|M|$. The grid fact gives a proper colouring of the remaining edges. This contradicts uncolourability.

**Repeated stars.** The remaining candidates are the two endpoint stars $T_2=\{5,6,7\}$ and $T_8=\{2,6,15\}$, where subscripts here name vertices. Three distinct colours occur on the list of edge 6. Thus two have the same star as their support. Use those colours, one each, on the following two edges $B$ of that star.

| Centre | $B$ (edge indices) | Remaining star edge | Coefficient |
|---|---|---|---:|
| 2 | 5, 6 | 7 | −2 |
| 8 | 2, 6 | 15 | −2 |

Delete both colours from the remaining lists. Only the third star edge loses colours, and its list now has size one. On $F=E(G)\setminus B$, take exponent zero on that edge, one on edge 0, and two on every other edge. The two adjacent deleted edges remove seven conflict pairs, so the degree and the exponent sum are both 41. The table gives $[x^t]P_F$ with the stated sign convention. The grid fact again completes the colouring. Both cases contradict uncolourability. Identical three-element lists give an ordinary three-edge-colouring. The three edges at any vertex require distinct colours, proving both lower bounds.

## 4. Verifying the finite calculation

Run the following in the unpacked directory with Python 3.10 or later. Only the standard library is required.

~~~sh
python -I verify.py
python -I generate.py
~~~

The first command checks the supplied certificate. The second regenerates the rows and compares them with the file. To write a fresh copy, use the generator's option --csv and redirect standard output to a different file. Diagnostic counts go to standard error.

**Coverage.** The verifier checks the printed edge list against the dual of the 16 triples and computes all 576 entries of $A$. Exact rational row reduction gives rank eight. It examines all $2^{16}$ binary assignments to the free coordinates and keeps those whose eight determined coordinates are binary. There are 3,715 nonempty solutions, including 1,858 containing index 6. The generator obtains the same set of relevant masks by pairing opposite subset sums of the first twelve and last twelve columns.

**Coefficients.** In a remaining star of degree $d$, choose a permutation of $0,\ldots,d-1$ as the powers on its incident edges in increasing index order. Its weight is its sign. Multiply the weights and sum over choices whose two powers on every edge add to its target. This is precisely determinant expansion. During a vertex traversal each edge with just one processed endpoint records the exponent owed at its other end. At the second endpoint this exponent is forced. The verifier recursively sums the completions of these states. The generator accumulates partial sums in the reverse vertex order. Both use exact integers.

**Certificate.** Each row gives two hexadecimal masks (support, matching) and a signed decimal coefficient. Bit $i$ denotes $e_i$. The verifier tests containment, disjoint endpoints, sizes and the exact coefficient. It deletes each verified mask from the pending set, rejects duplicates, checks that precisely the two stated stars remain, and evaluates both repeated-star coefficients. It requires no search for a colouring and no bound on the palette.

## References

1. A. R. Galié. *Cubic graphs on a three-rail Möbius band: a parity theorem for 1-factorizations and 3-edge-paintability*. Preprint v3, 21 December 2026. [Zenodo 25488594](https://doi.org/10.5281/zenodo.25488594).
2. N. Alon. *Combinatorial Nullstellensatz*. Combinatorics, Probability and Computing 8 (1999), 7–29. [DOI](https://doi.org/10.1017/S0963548398003411).
3. Z. Dvořák. *A strengthening and an efficient implementation of Alon-Tarsi list coloring method*. Electronic Journal of Combinatorics 31 (2024). [DOI](https://doi.org/10.37236/12058). Theorem numbering above follows [arXiv:2301.06571v1](https://arxiv.org/abs/2301.06571v1).

## Authorship and reproducibility

The author directed the research project. OpenAI ChatGPT and Codex provided substantial assistance with graph identification, the certificate argument, the two implementations, testing and manuscript preparation. Both programs use the same mathematical argument. The proof has not undergone independent peer review or formal verification.

[Repository](https://github.com/Univeroc/cubic16-edge-choosability) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
