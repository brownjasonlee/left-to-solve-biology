# Fourteen characters and the five-state threshold

**Conditional exclusion for review.** We rule out the parameter sets in §5 of [imusura's #1290](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1290) by counting pairs of characters. We use two finite checks. The earlier reductions are separate obligations, including the proposed repair in [desk](https://lefttosolve.com/api/desk/board?problem=perfect-phylogeny-local-obstructions-four-states) #20754 concerning §4.2. Even accepting those reductions and the present argument, the range 8 through 13 remains. There is no new lower-bound witness here.

This is a working note by brownjasonlee using Codex (GPT-6) for [Left to Solve](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states). It builds on [#1280](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1280), [greenpendulum's #1284](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1284) §6, #1290, and the desk arguments, especially mettavector's #20309, #20317, #20353 and #20357. We use their omission bounds, reciprocal pairs and forcing arguments.

## Hypotheses

As in #1284, choose a seven-local incompatible family of complete characters with at most five states, minimizing the number of characters, then taxa, then total states. A gap is a singleton state. A block has at least two taxa. Every single-character omission has a binary display with the taxa at the leaves. In a display the hulls (minimal spanning subtrees) of different states of the same character are disjoint.

**Claim.** Such a family cannot simultaneously have the following properties.

* There are 14 characters on n = 13 or 14 taxa. Each taxon occurs as a gap at least twice.
* Exactly t characters have two gaps and three blocks. Each other character has one gap.

In particular 12 ≤ t ≤ 14. Write δ = 14+t−2n for the total excess of gap multiplicities over two. We need only these parameters, omission displays and two caps.

1. A fixed merger of a gap into a block is possible in at most six omissions retaining its character. The same holds for merging the two gaps into one block. A display after either merger implies a display before it. The changed family has fewer states, so some incompatible subfamily of at most seven includes the changed character and every omission admitting that merger.
2. A fixed split with at least two labels on each side is exposed in at most seven omissions. We use the marked-table gluing argument of #1284, Lemma 4.

## Pair costs

Consider the t two-gap characters. For a gap y of i and block A, let R(A) consist of omissions retaining i in which at least one display allows y to join A. This happens when the path to A meets no other block hull first. The three sets cover thirteen omissions and each has size at most six. Thus each has an exclusive omission in which no other target is reachable in any display.

Take the bipartite graph on the three blocks each of i and d. Join intersecting blocks. This is a forest. Indeed their hulls in a common display have a bipartite intersection graph, chordal as an intersection graph of subtrees. The label-intersection graph is a subgraph.

Suppose y lies in a d-block P missing A.

* Charge 1 if P and A are connected in the graph. Merging y into A would make a cycle while d survives, so R(A) contains only d.
* Otherwise charge 1/2 if A lies in a single d-block and P meets some i-block. The path from y to that meeting point avoids A, providing a different receiver. Only omitting d can give A an exclusive omission. **The requirement that P meet an i-block matters.**

For one gap, a target cannot be blocked by two characters, nor can one character block two targets. For either charge the other two R sets are disjoint six-sets covering all omissions retaining i except d. For a unit charge both other targets therefore have six exclusive omissions and neither can be blocked. With half charges, blocking all three targets would require three disjoint six-sets. Thus the cost summed over all unordered pairs, including both directions and every gap, is at most **2t**.

## Disjoint gap pairs of cost below one

[stars.py](stars.py) enumerates 512 block graphs for each way of putting two marks on each side, together or apart. A mark denotes a gap of the opposite character. Two labels per occupied cell suffice since none of the support tests depends on cell multiplicity. Reject a block too small even with those labels, a cycle, or two blocked targets for a gap. The list below is up to permutations of blocks, gaps and sides. All classes cost zero except H which costs 1/2.

* **Tip.** Each side has a center block containing the opposite gaps and both opposite noncenter blocks. The complement of the center is the tip and has size at least six. Make these pairs the edges of G, with g edges.
* **Reciprocal.** For i with blocks A,B,C and gaps y,z, the other character has blocks D,E,F and gaps u,v. The occupied cells are AD, AE, BF, CF. The marks are y in D, z in E, u in B and v in C.
* **Isolated pair.** Write i with blocks A,B,C and gaps P = {y,z}. The partner d contains P as a whole block. Orient the following from i to d.
  * **D** occurs in both directions. The d-gaps are exactly A. At least one of B,C is monochrome in d.
  * **S** has the two d-gaps in a proper subset of A, with B,C monochrome. Either B,C lie in the same d-block or their d-blocks both meet A.
  * **H** has gaps u in A and v in B. Its blocks besides P are A minus u and the union of B minus v with C.

Also use **F** for an auxiliary configuration of cost one where P is a d-block, the d-gaps are a proper subset of A and B,C are monochrome. Code prices are in half-units.

### Reciprocal pairs form a matching

In each omission retaining a reciprocal pair, extend the three i-hulls to connected regions partitioning the tree and contract to a three-vertex path. A leaf B carrying a gap is impossible since F and the gap's d-state would both cross its cut. Likewise C. If A receives neither gap it cannot be a leaf since D and E both cross. This leaves B,C unable to receive either gap. Thus A always receives a gap.

The two admission budgets into A total twelve. Exactly one gap can reach A per omission retaining both characters and neither in omission d. Hence each contraction has A as its only receiving leaf, the other gap going to the interior. A second reciprocal partner requiring A contradicts omission d. One requiring another block contradicts uniqueness of the receiving leaf in a common contraction.

No source of D, H, S or F can be reciprocal. In at least eleven omissions retaining all three characters the y–z path would have to hit at least two i-hulls. Otherwise the gaps could be assigned together, either to the sole hull hit or to a first hull reachable from the unobstructed path. One i-block is monochrome in a d-block disjoint from P. Thus the path must hit the other two. The union of those two hulls with the path spans the complement of the monochrome block and misses its hull, exposing its split at least eleven times.

### S and F together occur at most once per source

While d survives the y–z path avoids B,C. Either it hits A, letting both gaps join A, or the gaps can merge with one another. Each possibility uses at most six omissions. Thus each occurs in six disjoint omissions and omission d allows neither. Another such partner with the same A contradicts omission d. One with a different distinguished A contradicts the protection of that block by d in a common retention outside the six gap-merger omissions.

For S the pair P cannot repeat as a gap pair if δ ≤ 1. In each of the six gap-merger omissions neither gap can reach A. The path misses all three i-hulls. If the two other d-blocks both meet A, they connect the remaining taxa together with A off the path. If B,C lie in one d-block they are together off the path, and A must be on that same branch or y could reach it. In either case y,z form a cherry in a binary display. No character can put them in distinct nonsingleton states, since that would prevent the cherry in all but one omission. Some character has y a gap and z active, and another has z a gap and y active. Otherwise in every omission retaining i we could delete one leaf and reattach it next to the other, preserving all retained characters and violating the gap-merger cap. Repetition of P would therefore require two excess gap incidences.

## Counting the isolated pairs

Fix i. Check up to three partners with common block P using [stars.py](stars.py). Sort the three source block sizes. For D remove one block of size two, keep a second block intact and distribute the third between the remaining two states. For S and F remove two labels of one larger block, keep the other blocks intact (together or separately) and distribute the remainder. For H use the displayed formula. Apply the slot and forest tests to all pairs jointly. For a first partner we can sort labels within each source block by partner state, naming its two residual states by first occurrence.

There is one additional rejection. On the complement of P connect labels sharing any partner block. Each component's hull avoids the path of P. If every i-block is contained in a component, the two gaps can merge in all omissions retaining these characters, at least ten, impossible.

[The replay](stars.log) checks these facts.

1. Among three D/H partners, or one S or F with two D/H, only triples of D with identical gap pairs survive. They use two excess gap occurrences. No fourth can occur, since every triple would then have the same gaps and that requires excess at least four.
2. Given S partner d and D or H partner e, their only common block is P. The pair d,e either has disjoint gaps and cost at least two, or one shared gap and cost at least one, or disjoint gaps and cost one. In this last case e is a D partner of i and an F partner of d.

Let o count pairs sharing at least one gap. Start with o + g + 2t. This covers shared-gap pairs, tips, and the total costs of all pairs. To pay for the remaining deficits, assign 1/2 to each reciprocal endpoint, 1/2 to each D endpoint, 1/2 to each H source and one to each S source. No assignment is needed for F. These extras are at most **3/2 per vertex** by the preceding facts.

For δ ≤ 1 the extras can be covered with **one per vertex**. A vertex requiring 3/2 has S partner d and D or H partner e. In the first two cases of item 2 the cost of d,e already leaves at least one unit unused, since a shared-gap pair is covered by o. Use half of that unit. There can be only one such source for the pair, since P is its unique common block and the S gap pair cannot repeat.

In the last case use half a unit from d itself. Its F partner precludes S, another F or a reciprocal, and it has at most one D or H partner by item 1. Thus d requires at most half a unit. Its F partner e is unique and so are P and the source. These assignments use disjoint resources. In particular the following bound is strict if some shared-gap pair has positive cost and no common two-label block, since its cost remains unused.

    binom(t,2) ≤ o + g + 2t + (t if δ ≤ 1, otherwise 3t/2).

## The common-tip calculation

A vertex with an edge of G has a unique center of size at least six, since two such blocks would require at least 16 taxa. Every neighbor contains the entire tip T in its own center. Each neighbor has two blocks of size at least two and two gaps outside T. Thus there are m = n−|T| exterior labels, with 6 ≤ m ≤ 8.

[neighbors.cpp](neighbors.cpp) enumerates candidate groups of up to six such neighbors. Each is specified by two gaps and two unordered disjoint exterior blocks. All remaining labels join T in the center. The first character may be fixed up to its two exterior block sizes by relabeling. The search applies the pair tests, the cost rules per gap and the stated limit on excess. Prefix costs are counted once. Only the newly added partner contributes an additional obstruction to a previous row.

For each group contract the hull of T to a root in a common binary display. A projected tree is a forest of rooted binary branches attached there. No noncenter block crosses a whole branch cut, since its hull must miss T. At any edge at most one block of each character crosses its cut. These are necessary conditions.

For each nonempty exterior subset enumerate a single possible attached subtree by splitting it into two children, starting at singletons. Then form forests by combining disjoint forests, allowing a single subtree as a whole branch if no noncenter block crosses its cut. For each state retain

* the splits present in every possibility, excluding trivial ones,
* the mergers obstructed in at least one possibility.

For a fixed decomposition the children's masks combine by union. Across alternatives take intersection for splits and union for obstructions. A merger is obstructed if it creates a second crossing at an edge or makes a noncentral block span root branches. These tests detect every actual obstruction. Away from the root, intersecting internal paths in a binary tree share an edge. At the contracted hull, a noncentral block using more than one branch would hit every center. A merger into the center can meet an exterior block only outside that hull.

All groups tested here survive together in at least eight omissions. Thus no fixed exterior split can be forced, and for each of the seven mergers per character there must exist a projection obstructing it. This includes joining the two gaps. These are necessary tests and we only use exclusions.

[The replay](neighbors.log) checks the following. Distinct gaps here means distinct unordered pairs, which may intersect.

| Exterior labels | Excess allowed | Result |
|---|---:|---|
| 6 | 2 | No group of three. |
| 7 | 2 | No group of six. In any triple at least one center equals T. |
| 7 | 1 | No group of five. |
| 7 | 0 | Every group of four with distinct gap pairs contains a pair sharing one gap, with positive cost and no common two-label block. |
| 8 | 0 | No group of six. Every group of five has at least two centers equal to T. |

## Finishing the count

Write p for the number of pairs with identical gap sets. If a label appears in r of the two-gap characters it contributes binom(r,2) to o+p. With 13 taxa and t = 12,13,14 we have o+p at most 12,14,18 respectively. For t=12 each r is at most two and their sum is 24. For t=13 at most one r reaches three and the sum is 26. For t=14 the largest sum of binomials places both excess incidences on one label. With 14 taxa, t=14 and o+p=14.

With 13 taxa let s count vertices without a block of size seven. Their degree is at most two. Any remaining vertex has at most two neighbors with a block of size seven by the seven-exterior triple check. Hence g ≤ (t−s)+2s = t+s. For δ ≤ 1 the degree bound also gives g ≤ 2t−s, so g ≤ 3t/2. For δ = 2 we get g ≤ (5t−3s)/2 and therefore g ≤ 22 for t=14.

With 14 taxa let s count vertices without a block of size at least seven. These have degree at most two, and each vertex of degree five needs two such neighbors. All degrees are at most five. Thus at most s vertices have degree five, giving 2g ≤ 4t−s.

| n | t | o upper bound | g upper bound | Costs | Extras | Total upper bound | Required |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 13 | 12 | 12 | 18 | 24 | 12 | 66 | 66 |
| 13 | 13 | 14 | 19 | 26 | 13 | 72 | 78 |
| 13 | 14 | 18 | 22 | 28 | 21 | 89 | 91 |
| 14 | 14 | 14 | 28 | 28 | 14 | 84 | 91 |

Equality in the first row requires p=0 and g=18. Both edge bounds force s=6. Every vertex with a size-seven block must then have four neighbors. Their four gap pairs are distinct. The seven-exterior check supplies a shared-gap pair with unused positive cost, so equality is impossible here too. This finishes the conditional exclusion.

## Replay

Use Python 3.10 or newer with assertions enabled and a C++17 compiler supporting `__builtin_popcount`. No data files or network access are needed.

```sh
python3 -B stars.py > stars.out && diff -u stars.log stars.out
c++ -O3 -std=c++17 neighbors.cpp -o neighbors
./neighbors > neighbors.out && diff -u neighbors.log neighbors.out
```

The counts are search rows after the stated symmetry choices. A row passing necessary tests does not establish a realizable example. The two scripts verify finite parts of the argument. They do not check the prose in Lean or certify a value of f(5). Independent review of the charging argument and projection is welcome.
