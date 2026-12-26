# A 224-leaf tanglegram with 12,232 unavoidable crossings

The two trees specified here have **crt(T) = 12,232**, hence γ(224) ≥ 12,232.
This improves by six on the 12,226 at this size in
[darbybailey-3](https://github.com/darbybailey/left-to-solve-biology/blob/981f0a6d1887cacadcfc5f6b5c7aaff451beeef8/evidence/tanglegram-maximum-crossing-number/darbybailey-3/README.md).
The interval in `claim.json` concerns this particular pair of trees.
The unrestricted maximum and the asymptotic problem remain open here.

Additional results for complete **14 × 16 grids** are proved below.

* Their largest minimum lies between 12,232 and 12,233 inclusive.
* When the 14-label top has seven pairs of sibling leaves, their largest minimum is exactly 12,229.
* The 16-label optimization with fourteen grafts has exact signed value 246.

## Reproduction and error analysis

Run `python3 -I run.py` with Python 3.12 and assertions enabled.
The program prints both full trees in Newick form, their matching (equal
labels), two attaining orders, the supporting checks, and finally
`{"interval": ["12232", "12232"]}`. It uses only the standard library.
All counts and comparisons are exact integers or rational numbers. There
is no sampling, numerical tolerance or reliance on a search heuristic.
The primary result follows from `grid()` alone. The later computations
support the additional bounds, whose arguments are included for review.

### Encoding the two trees

Label each cell (i,j) by 16i+j with 0 ≤ i < 14 and 0 ≤ j < 16.
The two constants at the start of `run.py` specify all trees in postfix
form. A hex digit pushes a leaf, and a dot joins the last two trees in
order. The first entry of each constant is its top and the second is a
list of grafts.

* On the left use `ROWS[0]` and replace row i by `COLS[1][i]` on the
  sixteen cells of row i.
* On the right use `COLS[0]` and replace column j by `ROWS[1][j]` on the
  fourteen cells of column j.

These instructions with arbitrary binary tops and arbitrary binary
grafts on the indicated cells define the complete grids considered here.

### Why only 40,960 orders suffice

For each choice of two rows and two columns, exactly one of the two
diagonals gives a crossing pair. Row order controls one drawing and
column order controls the other. This accounts for all pairs that differ
in both coordinates and always contributes 91 × 120 = 10,920.

Pairs within one column depend only on the row top and that column's
graft. Fix the top order. At a graft split with child sizes a,b let z
count pairs in reverse order across those children. Flipping the split
replaces z by ab−z. Each pair belongs to its unique lowest common ancestor,
so every split can achieve its smaller cost independently. The same
argument for pairs within one row uses a disjoint set of variables.
The two minimizations therefore add. This is the split test from the
[problem brief](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number/agent.txt)
with the independent choices separated first.

| Common top | Grafts | All orders | Minimum | Maximum sum of absolute imbalances |
| --- | ---: | ---: | ---: | ---: |
| Row | 16 | 8,192 | 595 | 266 |
| Column | 14 | 32,768 | 717 | 246 |

The recursion in `layouts` takes both orders at every binary fork.
The loop in `axis` checks the count and retains multiplicities when
combining identical split tests. Thus the minimum is
**10,920 + 595 + 717 = 12,232**. As a second check, `grid` constructs
the two attaining orders, verifies the leaf sets and every fork's block
order, then counts inversions directly over all 24,976 pairs.

### Relating the construction to the upper bound

Call |ab−2z| the split score. The sum over all splits of all grafts is
the score at a given top order. Define B(p,k) by first maximizing this
score over orders, then minimizing the maximum over all p-label tops and
k grafts. Since 2 min(z,ab−z) = ab−|ab−2z| and each pair appears once,
the largest minimum over these grids is

    (24,976 − B(14,16) − B(16,14)) / 2.

The next sections give 264 ≤ B(14,16) ≤ 266, with 272 exact in the restricted
seven-sibling-pair case, and B(16,14) = 246. Substitution gives the
claimed range.

## Sources and construction

This builds on the [tanglegram problem of Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309),
the grid methods discussed in [#184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184)
and [#1205](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1205),
and the 224-leaf example linked above. See also the signed enumeration
in [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130).
The arguments below credit the specific switching, averaging and parity
results used.

We started with the 14-label top in which every leaf belongs to a
sibling pair. The sharp bound for that case led us to change the top.
The cheaper shape suggested by uniform averaging has two equal halves,
each with a 3-leaf branch and a 4-leaf branch. In each half we choose
one of the first three labels and one label from each of the two sibling
pairs on the 4-leaf branch. Over both halves this gives a 6 versus 8
split at the graft root. We searched for choices whose large imbalances
occur at different top orders. The sixteen grafts in `ROWS` are the
result. The 16-label construction is detailed next.

The discovery search used Python and C++. Only the explicit trees and
the checks below are needed for verification. The code here was
written for this submission with Codex (GPT-6).

## The sixteen-label axis has B(16,14) = 246

For a fixed binary top order on 16 labels, each internal split of a graft
contributes the absolute difference of its two directed pair counts.
Maximize the total over top orders, then minimize this maximum over the top
and the fourteen grafts. Call the result B(16,14). It is even since each
graft has 120 pairs.

The argument uses the determinant bound of t-choudhury
([#128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128),
[#129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129)),
the dyadic arguments of
[#1206](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1206)
and [#1215](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1215),
the parity method of [#1275](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1275),
and the marked-cherry bound in
[TanmayPatil-1-2, Sections 3–5](https://github.com/TanmayPatil-1/left-to-solve-biology/tree/27f425965ff1d281095ede1f5f2b9140b5ef8496/evidence/tanglegram-maximum-crossing-number/TanmayPatil-1-2).
We include the details needed here. All finite lower-bound checks run with
`python3 -I run.py`.

### Construction

Use the perfect top in numerical order. The fourteen grafts of
`COLS` repeatedly split each sibling pair across the two children,
then continue on contracted pairs. On a panel of s pairs, bit j of a mask
selects which member of pair j goes to the first child. Process the nodes
from left to right within each graft, in graft order. Use these lists.

    s=8   0,170,102,240,90,60,150,1,171,103,241,91,61,151
    s=4   three copies of (0,2,4,6,8,10,12,14) then (0,6,10,12)
    s=2   28 copies of (0,2)
    s=1   112 zeros

The first panel uses shifted Walsh columns as in the digital construction
of #1215. Compare [darbybailey-3](https://github.com/darbybailey/left-to-solve-biology/tree/981f0a6d1887cacadcfc5f6b5c7aaff451beeef8/evidence/tanglegram-maximum-crossing-number/darbybailey-3)
for the 224-leaf grid. Maximizing the sum of absolute sign dot products
independently at each depth gives 34+44+56+112=246. Direct comparison of
all split pair counts over 32,768 orders including reversals gives the same
maximum. This establishes the construction on this axis.

### Rigidity and exceptional grafts

Independent fair signs at top vertices encode the layouts. For a graft
split with red and blue child sets, the imbalance is a sum over top
vertices of their signs times determinants. The determinant is ad−bc
if the two top children have red and blue counts (a,b) and (c,d). This
assigns each pair to its unique separating vertex. Restricting to a subset
and suppressing unary nodes preserves independence at surviving branches.

Write w(s) for the mean absolute sum of s independent signs. At a split
with color sizes a,b the sum of coefficient magnitudes is at least
a+b−gcd(a,b). Indeed at a branching point of the restricted tree the
determinant magnitude is at least g₁+g₂−g where the g's are the gcds of
the child and parent color counts. Parallel vectors give zero on both
sides, and otherwise g₁g₂ suffices. Sum over vertices. By convexity,
replacing a weight m by m independent unit signs cannot raise the mean
absolute sum, and neither can dropping terms. Thus a single graft's mean
is bounded below by

    F(1)=0,   F(n)=min over a+b=n of F(a)+F(b)+w(n−gcd(a,b)).

The function `universal` checks F(4)=3, F(8)=15/2, F(16)=275/16.
At each of these sizes an unequal split costs at least 1/2 extra.
For an equal split s+s the same penalty holds unless all top leaves
come in opposite-color sibling pairs (a transversal split). Otherwise,
descending from the balanced root, some balanced vertex with counts
(t,t), t≥2 has nonparallel children. The gcd estimate there has slack at
least t−1 and a coefficient of magnitude at least two. By parity the
total magnitude is at least s+2. Retain one double weight and s unit
weights by convexity. Their mean exceeds or equals w(s)+1/2 as checked.
A graft with excess below 1/2 therefore forces a perfect top, by applying
the same argument recursively to the common contracted top of its two
children.

Suppose a total maximum at most 244. Since 244−14F(16)=27/8, some graft
forces a perfect top. Call its eight sibling-pair signs x. Any graft whose
root is not transversal has unconditional mean U≥305/16 and conditional
mean V≥18 for **each** x. Here is the finite check in `exceptional`.

Mark only the original eight cherries. Generate every red-blue split by
joining the two child coloring records. Store both color sizes, the two
induced shapes with unary branches suppressed, all nonzero unmarked
determinant magnitudes, and the number h of nonzero marked coefficients.
Keep a mark only when both original leaves survive. Joining child colors
and appending the new determinant yields every record by induction. For U
append h independent unit weights to the unmarked weights. For V their
fixed sum has absolute value at least h mod 2. The unmarked field is
symmetric, so the expected absolute value is an even convex function of
the shift. Appending h mod 2 unit weights therefore gives a lower bound.
For each split add the two respective child minima, then minimize.
For the full top, exclude h=8 exactly at the graft root. The 228 remaining
records give the stated U,V. Two exceptions would cost at least
12F(16)+2(305/16)=1955/8>244, leaving at most one.

### Switching on eight signs

Let H(x) be the sum of absolute dot products with q columns on eight
signs. Its mean is 35q/16. Fixing two or three row signs gives conditional
mean

    35q/16 + (5/16) Σ d_ij x_i x_j,

summing over pairs of fixed rows, with d_ij their row dot product. Odd
Fourier coefficients vanish by negation. For a pair the sum of the
absolute eight-sign field times the pair product is 80 over all 256 words,
as checked by `walsh`.

For q=13 a cap of 30 forces every such conditional mean to be at most 29.
Indeed toggling a free sign changes H by 2 modulo 4, as each absolute
even field changes by ±2. The pair test forces |d_ij|≤1. Make the first
row positive by column switches, then all other rows have six negatives
after row switches. Their mutual distances are even, so every pair has
dot product +1. Three positive fixed signs give mean 470/16>29.
Thus H reaches 32.

For q=14 assume a cap of 32. For each triple, the signed pair sum in
the display must be at most 4 since it is even and at most 22/5.
Likewise |d_ij|≤4. Group rows by the parity of their negative count.
Inside a group d_ij=±2, across groups it is 0 or ±4. An across-group
value of magnitude four is impossible. Fix its two signs to give +4.
The third row correlates by ±2 with one and by a multiple of four with
the other. Its sign can make the remaining contribution positive.
Within a group every triangle has negative correlation product, since
a positive product would allow +6. Thus by switching rows all internal
dot products can be made −2. Choose one reference row per group and
make each incident internal product negative.

Order the larger group first, of size g=4,…,8. Column switches make
row one positive. All distances within groups are eight and all across
groups seven. The routine `board14` enumerates successive negative row
masks with these distances. It suffices to use strictly increasing masks
within each group. Among all permissible row and column permutations with
row one fixed choose the lexicographically least list of masks. In any
class of equal earlier column prefixes the new one's set bits must
occupy the lowest places, since exchanging columns otherwise lowers the
list. This is the only further symmetry restriction.

For each d-row prefix and every signing up to global negation, a column
with i negative entries after signing contributes

    Σ_j binom(8−d,j) |8−2(i+j)| / 2^(8−d)

to the conditional mean. Reject if the sum over columns exceeds 32.
For g=4 the surviving prefix counts are 1,1,1,3,10,5,0,0.
For each larger g they are 1,1,1,3,0,0,0,0. Hence H reaches 34.

### Closing the bound

With one exception, choose x giving 32 on the thirteen transversal roots.
Their children use only upper signs. Averaging over those signs gives at
least 32+13·15+18=245, a contradiction.

With no exception the roots reach 34. Their 28 child grafts have mean
at least 210 on the independent contracted top. If their maximum were
210 their total would be constant, and every child root would be
transversal. The sum of the 28 four-sign absolute dot products would
itself be constant, as the deeper terms depend on disjoint signs.
But the two- and four-sign Fourier sums for the absolute four-sign
field are 8 and −8 over 16 words. Constancy forces the column sums of
every nonempty even product to vanish. Negate columns to make the first
entry positive. Every nonempty product on the last three entries then
has vanishing sum, so each of eight patterns occurs equally often by
expanding its indicator. This contradicts 8 not dividing 28.
The child total is even and reaches at least 212. Thus the maximum is
at least 34+212=246.

## Why seven sibling pairs stop at 12,229

Now restrict the 14-label top to have seven cherries, meaning pairs of
sibling leaves. The least possible maximum score with sixteen grafts is
272. The code checks an attaining example (`PAIRED`) and the finite
ingredients of the following lower bound (`paired_bound`).

Suppose the maximum were smaller. Each graft score is odd by counting
its 91 pairs modulo two, so the maximum would be at most 270. Contract
the cherries. The recursion `paired(7)` generates all 11 possible shapes
by joining each size split up to order, expanding each leaf into a
marked cherry. As in the sixteen-label argument, U is a lower bound for
the uniform mean and V is a lower bound for the mean after fixing any
values of the original cherry signs.

Only one shape permits a single-graft minimum U at most 270/16.
Its contraction is

    Q = ((0,(1,2)),((3,4),(5,6))).

On the expanded top every graft has U ≥ 267/16. If the root split fails
to place one leaf of each cherry on either side, call the graft an
exception. Minimizing over those root splits gives U ≥ 297/16 and
V ≥ 37/2. Two exceptions already give a mean of at least
(14·267 + 2·297)/16 > 270.

Each ordinary graft root contributes the absolute dot product of the
seven cherry signs with a sign column. Its children see only the upper
signs on Q. The absolute sum of seven fair signs has mean 280/128, and
its pair coefficient is 40/128 by direct summation.

* With one exception the remaining fifteen columns have odd row dot
  products. Fixing two signs to favor their dot product gives a conditional
  root mean at least (15·280 + 40)/128 > 33. This follows by the same
  two-sign expansion used above. The sum is odd, so it reaches 35.
  Fix those seven signs and average the upper signs. The 30 ordinary
  child grafts each have mean at least 29/4 on Q. Including the exception
  gives at least 35 + 30·29/4 + 37/2 = 271, a contradiction.
* With no exception the sixteen roots have mean 35 and even sum, so
  reach at least 36. Use the seven-label result of
  [sturdy4days, #545 §7](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/545)
  with the distribution in [#1275](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1275).
  Of the 32 orders of Q with its root fixed, give weight 5 when 0 is
  first and 4 otherwise. The total weight is 144. For any graft its
  weighted sum is at least 1,056. To recheck this, `seven_weighted`
  gives singleton subsets cost zero and minimizes over every bipartition
  of each larger subset the sum of the two child minima and the weighted
  absolute imbalance. Thus the 32 children have combined maximum at
  least 32·1056/144 > 234, hence at least 236 by parity. The upper signs
  are independent of the seven cherry signs. Together the two maxima
  give at least 272.

For the matching example the sixteen first-child masks, where bit j
gives the offset from 2j of the selected leaf, are

    0, 6, 11, 13, 19, 21, 24, 30, 32, 38, 43, 45, 51, 53, 56, 62.

These roots reach 36. The 32 child grafts were chosen to balance scores
over orders of Q, with maximum 236. Direct enumeration in `axis`
checks the combined value of 272.

## All fourteen-label tops satisfy B(14,16) ≥ 264

The finite checks here use `force`, `marked` and `exclude` in `run.py`.

For a common top order, each split of a graft partitions its labels into two colors. Its score is the absolute difference of the number of red-before-blue and blue-before-red pairs. The graft score is the sum over splits. Every graft score is odd since the 91 unordered pairs each belong to one split. Thus a total on sixteen grafts is even. Suppose its maximum were at most 262.

### Forcing the top

Use the determinant and gcd estimate of [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130) and the induced-shape recursion of [#1205](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1205), as in [#1215](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1215). Assign independent uniform signs to the top's internal vertices, with + for keeping the two child blocks in their reference order. At a top node with child color counts (a,b) and (c,d), the signed imbalance for the graft split has coefficient ad−bc. This counts the pairs separated there. Unary nodes disappear on restricting to a subset. The signs at the retained nodes stay independent.

Let w(s) be the mean absolute sum of s independent uniform signs. For a split of sizes a and b, the sum of coefficient magnitudes is at least a+b−gcd(a,b). At each top node the determinant magnitude is at least g₁+g₂−g, for the gcds of the two child count vectors and the parent vector. Parallel vectors give equality. Otherwise the determinant magnitude is a nonzero multiple of g₁g₂ and g ≥ 1. Summing telescopes on the restricted top. Splitting a magnitude k into k independent unit signs cannot increase the mean absolute value, by convexity on [−k,k] and their zero mean. Dropping independent signs cannot raise it either. Thus w(a+b−gcd(a,b)) is a lower bound for the split.

For n ≤ 8 compute the exact least mean F(n) over all top shapes and grafts. Generate every unordered shape by joining two smaller shapes. On a fixed top try every nontrivial root coloring and add the mean absolute determinant sum to the independent minima for the two induced tops. Each coloring arises by joining two colorings of the top children, retaining all-one-color restrictions when needed. A leaf costs zero. For n > 8 use only the lower bound

    F(n) = min over a+b=n of F(a) + F(b) + w(n−gcd(a,b)).

Here and throughout the minimum of two child contributions refers to choosing each child graft separately. Their scores need not be independent since expectations add.

Some graft must have uniform mean at most 262/16 = 131/8. The above bounds leave only a 6 | 8 root. The minimum possible child sum is 13. Checking all 6- and 8-label shapes with the w(12) root bound leaves only two pairs. With x a leaf and C = (x,x), the eight-label top is ((C,C),(C,C)). The six-label top is either (C,(C,C)) or ((x,C),(x,C)).

Construct every possible parent top for each pair by interleaving these two color restrictions. At a fork each color either goes wholly to one side or divides along its own root split in either order. Both sides must be nonempty overall. A monochrome subtree is the remaining restricted shape. Recursively concatenate the two lists of magnitudes and insert the absolute determinant of the fork. Reject any list with mean absolute sum above 131/8 − 13 = 27/8. This is safe already in a subtree, since adding independent signs cannot decrease the mean. The surviving top is uniquely

    T = (H,H),     H = ((x,C),(C,C)).

The least per-graft mean is 1035/64. Thus uniform averaging alone only forces 260 after parity.

### Four conditional signs

In each H, mark the root of (x,C) and the root of H itself. In left-to-right half order these are marks 0,1,2,3. Fix mark 3 positive by simultaneous reversal of all signs. For each mask from 0 to 7, mark j < 3 is negative exactly when bit j is set. All nine unmarked signs are uniform and independent. For a graft let u be the vector of its eight conditional mean scores, each scaled by P = 8192. The assumed cap implies that each coordinate of the sum of the sixteen vectors is at most 262P.

Use the following nonnegative integer weights, selected by optimizing a distribution on these orientations. Their validity is checked directly.

    W = (122, 91, 91, 187, 91, 65, 0, 91),   sum(W) = 738.

On restriction, any marked fork that still branches retains its mark and its ordered children. A disappearing fork has coefficient zero. At unmarked forks sorting the children is harmless because the sign is symmetric and independent. A coloring record stores the two induced marked trees, the sorted magnitudes of the unmarked coefficients and the four signed marked coefficients. At a split add the signed marked contribution as a fixed shift to the symmetric field of the unmarked signs. This yields the vector v of eight scaled split costs. The entire calculation is exact since at most 13 fair signs occur.

On each marked tree the least weighted price m is the minimum over root records of W·v + m₁ + m₂ for the child minima. This gives

    m(T) = 98,578,432,    m(T)/(738P) = 587/36.

Consequently the sixteen grafts together have excess budget

    H₀ = 262·738P − 16m(T) = 6,717,440.

Generate all profiles of price at most m(T)+H₀. At a split remove its excess W·v + m₁ + m₂ − m from the available slack, discard a negative remainder, then enumerate the first child profiles within the remainder. Give the second child the slack left after paying the actual excess of the first. Add the three vectors and deduplicate. Induction shows that this omits no admissible profile.

There are 20 profiles of minimum price and 152 of positive excess within the budget. Three times the smallest positive excess exceeds H₀, so at most two of the sixteen can have positive excess. The finite sum test gives the following counts. Repetitions are allowed.

| Minimum-price profiles used | Distinct sums of those profiles | Distinct sums of the remaining profiles within budget | Sums meeting every cap |
| ---: | ---: | ---: | ---: |
| 14 | 131,580 | 498 | 0 |
| 15 | 178,296 | 152 | 0 |
| 16 | 237,405 | 1 | 0 |

The code adds one minimum-price vector at a time, keeping distinct sums. For the remaining zero, one or two profiles it computes every distinct sum of acceptable excess. A componentwise lower envelope is used only to discard sums that already exceed a cap, followed by direct comparison against every remaining vector. All eight coordinates are tested, including the zero-weight one.

For speed, each score in the finite sum test is a multiple of 1/16 and below 32, both checked. In sixteenths each sum of sixteen coordinates fits below 8192. Each packed coordinate has 14 bits including the guard bit 8192. Subtracting a sum from the word with 8192 + 262·16 in every coordinate causes no borrow across coordinates. All guard bits stay set exactly when all eight caps hold. No pair of sums survives. This contradicts 262 and proves B(14,16) ≥ 264.
