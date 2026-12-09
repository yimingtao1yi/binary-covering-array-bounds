#set document(title: "The exact value of CAN(3,28,2) and a lower bound for CAN(7,32,2)", author: "Yiming Tao", keywords: ("covering arrays", "binary covering arrays", "computer-assisted proof", "Gram matrix"))
#set page(paper: "a4", margin: (x: 23mm, top: 20mm, bottom: 21mm), numbering: "1")
#set text(font: "Libertinus Serif", size: 10.7pt, lang: "en")
#set par(justify: true, leading: 0.57em)
#set heading(numbering: "1.")
#show heading.where(level: 1): set text(size: 15pt)
#show heading.where(level: 2): set text(size: 11.8pt)
#let CAN = math.op("CAN")
#let CA = math.op("CA")
#let tr = math.op("tr")
#let xor = math.op("xor")
#let C = math.binom
#let labeltext(body) = text(weight: "bold", body)
#let numtable(..body) = table(stroke: none, inset: (x: 5.3pt, y: 2.9pt), align: center + horizon, ..body)

#align(center)[
  #text(size: 20pt, weight: "bold")[The exact value of $CAN(3,28,2)$ and a\
  lower bound for $CAN(7,32,2)$]
  #v(5pt)
  #text(size: 13pt)[Yiming Tao (陶奕名)]
  #linebreak()
  #link("https://orcid.org/0009-0006-7843-4572")[ORCID 0009-0006-7843-4572] #h(0.9em) Preprint, 9 December 2026
]

*Abstract.* We give a computer-assisted proof that the smallest binary covering array of strength three on 28 columns has 20 rows. A structural argument reduces a putative 19-row array to eight cases. Each case violates an explicit rational combination of double-counting and Gram inequalities. Christopher Smolen's 20-row array supplies the matching construction. We then show that a binary covering array of strength seven on 32 columns needs at least 335 rows. The second proof combines the 20-row bound on four-column cells with character sums of a parity-augmented array. The accompanying data give all multipliers. The arithmetic checks use rational numbers and bounded integers.

= Statements and conventions

A $CA(N;t,k,2)$ is an $N times k$ binary matrix in which every selection of $t$ columns contains all $2^t$ words as rows. Write $CAN(t,k,2)$ for the least such $N$. Rows are indexed, so identical words in different rows count separately. Repeating a row preserves coverage, as does deleting columns while at least $t$ remain. Fixing $a<t$ columns and a pattern on them leaves a strength-$(t-a)$ array on the other columns, since every extension by $t-a$ positions must occur.

*Theorem 1.* $CAN(3,28,2)=20$.

*Theorem 2.* $CAN(7,32,2) >= 335$.

We prove the nonexistence assertions at exactly 19 and 334 rows, respectively. Padding then excludes every smaller size. For the upper half of Theorem 1 we use Smolen's public construction #link("https://github.com/chrispbsmolen/ca-tools/blob/8303539bd4f22e825c9696f69cb12b497410eb24/submissions/smolen-2026-11-t3-orbit-free/HOW.md")[at the fixed revision in reference 3]. The archived array has 20 rows and 28 columns. Direct projection onto each of the $C(28,3)=3276$ triples finds all eight words. In Theorem 2, 335 is a lower bound.

Throughout, $C(n,r)$ denotes a binomial coefficient and equals zero for $r<0$ or $r>n$. A _cell_ on a set of columns is the set of row indices exhibiting one specified pattern there. The size-$r$ subsets of a cell of size $s$ therefore number $C(s,r)$.

= Small projections and a bound on short columns

In either of the hypothetical arrays $(N,k)=(18,25),(19,28)$ of strength three, each side of a column has at least eight rows. Indeed its other $k-1$ columns must have strength two. If there were at most seven rows, complement columns to make one row all zero. The supports on the remaining at most six rows are an antichain, since every pair must realize 01 and 10. Sperner's theorem gives at most $C(6,3)=20$ columns. Orient each column so its 1-side has weight 8 or 9 (choose either side of a tie). Call weight 8 _short_ and write $h$ for the number of short columns.

Each two-column cell has at least two rows, since any third column must split it. If a cell has exactly two rows, both cells adjacent to it in the $2 times 2$ table have at least seven. To see this, orient the other $k-2$ columns to make the two rows all zero and all one. In the single-column slice consisting of the chosen cell and one adjacent cell, the patterns 01 and 10 between other columns must both occur in the adjacent cell. Its supports form an antichain of size $k-2>20$, forcing at least seven rows there.

*Lemma 1 (eight-row slice).* In a strength-two array on eight rows and 27 columns, at least 25 columns split $4|4$, and each remaining column splits $3|5$.

A side of size one cannot be split by another column. If it has size two, orient as in the preceding argument. The remaining 26 columns would give an antichain on the other six rows. Thus the unbalanced partitions have a smaller side of size three. Their $q$ smaller sides are distinct and pairwise intersect, since duplicates or disjoint sides violate coverage. A four-set containing one of them rules out its balanced bipartition. Two such four-sets cannot be complements, since their contained triples would be disjoint. Under complementation the family of forbidden four-sets is the lower shadow of $q$ five-sets. By Kruskal–Katona, its size is at least the shadow of the first $q$ five-sets in colexicographic order. For $3<=q<=27$ this is at least $q+9$. The calculation enumerates the five-bit masks on eight positions in increasing integer order and counts the distinct masks obtained by deleting one bit from the first $q$. Hence at most $q+35-(q+9)=26$ columns would be possible. This proves the lemma.

For an $r$-subset $R$ of rows let $j_R$ be the number of columns constant on $R$, and let $m_r$ count two-column cells of size exactly $r$. Such a cell has $j_R=2$, since all other columns split it. Each such $R$ determines its unique pair and cell. For the integers $l$ below the expression
$ I_(r,l)=sum_(abs(R)=r)(j_R-l)(j_R-l-1)-(2-l)(1-l)m_r $
is nonnegative. An uncharged integer term is nonnegative, and each charged cell contributes exactly the amount subtracted. For a pair of weights $a,b$ with intersection $i$, its four sizes are $s=(i,a-i,b-i,N-a-b+i)$. Its score in $I_(r,l)$ is
$ 2 sum_(x in s) C(x,r)-(2-l)(1-l) thin hash_r(s), $
where $hash_r(s)$ counts occurrences of $r$. The remaining term is $l(l+1) C(N,r)-2l sum_R j_R$. Here $sum_R j_R$ is the sum over all columns of $C(a,r)+C(N-a,r)$. These formulas expand the quadratic by counting pairs of constant columns.

We use the following trace estimate repeatedly. If a real symmetric $D$ has at most $d$ positive eigenvalues and nonnegative trace, then $(tr D)^2<=d tr(D^2)$. The positive eigenvalues sum to at least the trace, so Cauchy–Schwarz proves the assertion. Subtracting a positive semidefinite matrix cannot increase the positive index.

*Lemma 2.* A strength-three array on 25 columns cannot have 18 rows. In a 19-row array on 28 columns one must have $h<=7$.

For $N=18$ let $X$ consist of the weight-eight indicator columns, and let $P=I-bold(1)bold(1)^top/N$. Then $D=X^top X-4J=X^top P X-(4/9)J$, where $J$ is the all-ones matrix. Its positive index is at most 17 and its trace is $4h$. Consequently
$ A=34 sum_(u<v " short")(i_(u v)-4)^2 -16h(h-17) >= 0. $
Here $i_(u v)$ is the intersection of the two 1-sides. For $N=19$, put $b=28-h$. The number $E$ of ordered incidences consisting of a short anchor and another column splitting that side unevenly is at most $2h$ by Lemma 1. Put $S=2h-E$. For weights 8 and 9 respectively set $u=2,1$ and $z=3,1$. Use all columns of $X$ and conjugate $3X^top P X-(4/19)z z^top$ by the diagonal matrix with entries $sqrt(u_c)$. The diagonal entries are 24 and 14. The off-diagonal entries are $sqrt(u_c u_d)(3i_(c d)-q_(c d))$, where $q=13$ for two weight-nine columns and 12 otherwise. The trace estimate with $d=18$ yields
$ G=36 sum_(c<d) u_c u_d (3i_(c d)-q_(c d))^2+18(576h+196b)-(24h+14b)^2 >= 0. $

The following table gives the largest possible scores for a pair of weights 88, 89 and 99, followed by the resulting bound on the entire nonnegative combination. To reproduce each maximum, try $i=0,...,min(a,b)$ in the four sizes above, omitting a size below two or a size two adjacent to a size below seven. Subtract one exceptional incidence per short endpoint when $i!=4$. Multiply the three maxima by $C(h,2),h(k-h),C(k-h,2)$ and add the displayed constant terms of the respective forms.

#align(center)[#numtable(columns: (auto,auto,1fr,auto), align: (left,left,left,right),
  table.hline(), [$N$; $h$], [Combination], [Pair maxima], [Upper bound], table.hline(stroke: 0.4pt),
  [18; 0–22], [$24I_(2,12)+25I_(3,5)+31I_(3,6)$], [5200, 4672, 4672], [$264h^2-5816h-336$],
  [18; 23–25], [$17I_(3,6)+5A$], [1088, 952, 2380], [$702h^2-35326h+439824$],
  [19; 8–15], [$18I_(2,13)+35I_(3,6)+5I_(3,7)+218S$], [5164, 4372, 4372], [$396h^2-9226h+48258$],
  [19; 16–28], [$7I_(2,13)+690S+G$], [546, 518, 1488], [$399h^2-26673h+312662$], table.hline())]
Each quadratic is convex. The larger endpoint value in each interval is respectively $-336,-1316,-206,-11962$. This proves Lemma 2.

= Counting inequalities on 19 rows

Fix $k=28$, $n=19$ and one $h$ in $0,...,7$. The variables are actual numbers of subsets or flags in a hypothetical array. Each is nonnegative. We describe the rows of the certificate system so their validity can be checked before doing any arithmetic.

*Column histograms.* Let $P,T,Q$ count unordered sets of two, three or four columns by their vector of cell sizes, up to permuting column axes. Use $Q$ only when $h=0$. Enumerate the weights and pair intersections allowed above. For triples enumerate the size of the common intersection from zero to the least pair intersection and keep histograms with all eight entries positive. For quadruples enumerate the six pair intersections, the four triple intersections and the common four-way intersection from zero to the least triple intersection. Require all triple projections positive and the full histogram nonnegative. Given inclusive intersections $a_U$ with $a_emptyset=19$, the cell with exact support $V$ has size $sum_(U supset.eq V)(-1)^(abs(U)-abs(V))a_U$. This constructs every actual type, even if some listed types never extend. Coordinate reordering only identifies isomorphic histograms.

The pair mass for weights $a,b$ is their number of unordered column pairs in the given weight inventory. Every pair extends to $k-2$ triples, and every triple to $k-3$ quadruples. Thus summing the multiplicity of a fixed projection type over the larger histograms gives $(k-2)P$ or $(k-3)T$. There are exactly $C(h,e)C(k-h,3-e)$ triples with $e$ short columns, and $C(k,4)$ quadruples in the all-weight-nine case.

*Row subsets and moments.* Write $R_(r,j)$ for the number of $r$-subsets on which exactly $j$ columns are constant. Write $O_(r,j,g)$ when exactly $g$ of the $j$ are constant one. Summing over $g$ gives $R_(r,j)$. At $r=1$, $j=k$ and the total is $n$. On the $j$ constant columns, the $r$ rows can be merged into one without losing any projected word. The projected array then has $20-r$ rows. For $r=2,3,4,5,6$, respectively, we may use
$ j <= 24,16,14,12,12 quad "respectively". $
The first bound is Lemma 2. The second uses Hiess and Kampel's nonexistence of a 17-row, 17-column array. The remaining bounds follow from $CAN(3,15,2)=17$, $CAN(3,13,2)=16$, and row padding. References 1 and 2 give these input results. For $7<=r<=10$ use only $j<=28$.

For a column set $A$ let $s_w(A)$ be its cell size for the binary word $w$. For each arity $d$ and weight $l$ used in the certificate, double counting a row subset together with $d$ selected constant columns gives
$ sum_(j,g) O_(r,j,g) C(g,l) C(j-g,d-l)
  = sum_(abs(A)=d) sum_(abs(w)=l) C(s_w(A),r). $
Here $abs(w)$ is Hamming weight. Summing over orientations gives the ordinary moment with $C(j,d) R_(r,j)$ and all words on the right. Degree zero gives $C(n,r)$. At degree one the fixed weight inventory supplies the right side, and at higher degrees one reads it from $P,T,Q$. A two-column cell of size exactly $r$ contributes one subset with $j=2$ and $g$ equal to the weight of its defining word. This gives lower bounds on $R_(r,2)$ and $O_(r,2,g)$ by the corresponding exact-cell counts. For three distinct rows record their sorted pairwise agreement counts $(a,b,c)$ with multiplicity $U_(a b c)$. In a coordinate, binary symbols give either three agreeing pairs or one. Hence the three rows agree everywhere on exactly $(a+b+c-k)/2$ coordinates. Keep nonnegative integers of this form bounded by $min(a,b,c,16)$. Projecting these triples onto a pair of a given agreement count gives $(n-2)R_(2,j)$. Grouping by the triple agreement count gives $R_(3,j)$.

*Flags in cells.* Let $Z_(r,j,s)$ count an $r$-subset together with an enclosing two-column cell of size $s$, with $j$ constant columns on the subset. Necessarily $r<=s$, $j>=2$, and $j=2$ if $r=s$. Forgetting the enclosing pair gives $sum_s Z_(r,j,s)=C(j,2)R_(r,j)$. To compute $sum_j C(j-2,d)Z_(r,j,s)$, choose the enclosing pair and $d$ further constant columns in its complement. For every set of $2+d$ columns, select the anchor pair and inside each of its size-$s$ cells sum $C(x,r)$ over the $2^d$ refined cells of size $x$. This gives the same number. For any threshold $l$, deleting one row cannot reduce the number of constant columns, so
$ r sum_(j>=l) Z_(r,j,s) <= (s-r+1) sum_(j>=l) Z_(r-1,j,s). $
The factors count the possible deleted row and possible extensions inside the same cell.

Let $B_(r,j)$ count an $r$-subset inside a marked short 1-side. Its mass is $h C(8,r)$ and $B_(r,j)<=min(h,j)R_(r,j)$. For $r>=2$ put $d_r=C(8-r,4-r)$. Exactly $d_r$ of the 35 balanced bipartitions could be constant on the given subset, by choosing the four-side containing it. At least 25 distinct balanced bipartitions occur in the slice, and at most two other columns occur. Thus $j>=1+max(0,25-(35-d_r))$ and $j<=1+d_r+2$. If $r>=6$, all other sides have size at most five, so $j=1$. Finally $sum_j C(j-1,d)B_(r,j)$ counts a short anchor, $d$ other constant columns and an $r$-subset of one of their cells inside its 1-side. Summing the corresponding binomials in the $(d+1)$-column histograms gives the same number. These identities supply the short-flag moments.

= Positive forms and the eight contradictions

*Characters and traces.* For each set $A$ of $d$ columns, square the sum of the signs $(-1)^(sum_(i in A)x_i)$ over all rows $x$. Average over $A$. The diagonal contributes $n$ and a row pair agreeing in $j$ coordinates contributes twice
$ K_d(k-j)=sum_i (-1)^i C(k-j,i)C(j,d-i)/C(k,d). $
This proves $n+2sum_j K_d(k-j)R_(2,j)>=0$.

For $m$ columns of the same weight $a$, let their indicator matrix be $X$. If $a^2/n<=s<a$, $X^top X-s J=X^top P X-(s-a^2/n)J$ has positive index at most $n-1$ and positive trace. Applying the trace estimate gives
$ 2(n-1)sum_(u<v)(i_(u v)-s)^2 >= (m^2-(n-1)m)(a-s)^2. $
For its slice version, fix one column and one side of size $t$. Represent every other column there by a minority-side indicator (keep its 1-side in a tie). For indicator weights $w,v$, intersection $i$, and rational class shifts $b_w$, set
$ D_(u v)=i-w v/t-b_w b_v, quad d_u = w-w^2/t-b_w^2. $
This is the centered Gram matrix less one outer product. It has at most $t-1$ positive eigenvalues. The checker requires nonnegative diagonals for the supplied shifts. Since there are $k-1$ free columns, summing
$ 2((t-1)D_(u v)^2-d_u d_v)+(t-2)/(k-2)(d_u^2+d_v^2) $
over unordered free pairs gives $(t-1)tr(D^2)-(tr D)^2>=0$. Summing over all anchors and sides of the specified size gives coefficients of the triple histograms. The short-exception bound is $E<=2h$ from Lemma 1.

*Matching kernels.* In a fixed cell of size $t$, attach to a support $U$ the vector whose entries over all matchings $M$ of $e$ disjoint unordered pairs are
$ phi_M(U)=product_((i,j) in M)(bold(1)_U(i)-bold(1)_U(j)). $
Orient each pair once in any fixed order. Its orientation disappears in a product of two entries. The inner product $H_e(t,w,v,i)$ depends only on the two weights and their intersection. We have $H_0=1$. By distinguishing one edge,
$ e H_e = i(t-w-v+i) H_(e-1)(t-2,w-1,v-1,i-1)
 - (w-i)(v-i) H_(e-1)(t-2,w-1,v-1,i). $
A positive edge joins the common support to the common complement. A negative edge joins the two exclusive supports. A term of multiplicity zero is omitted. Each matching of size $e$ has exactly $e$ choices of distinguished edge.

Fix an ordered anchor of one or two columns. Tensor these vectors over all its cells, with the degree in each cell supplied by the certificate. Scale the resulting vector of each free column by its integer class weight. For one anchor the class is (total weight, weight inside the 1-side). For two anchors it is the ordered vector of four cell weights in binary pattern order. The squared norm of the sum over free columns is nonnegative. Expanding it gives a product of the kernels above for every ordered pair of free columns, including equal pairs. Sum over all ordered anchors of the specified cell sizes. For one anchor the diagonal and off-diagonal coefficients are read from $P,T$. For two anchors they are read from $T,Q$. The data list integer weights and rational nonnegative multipliers, with a common square divisor $2^96$. This proves the validity of every Gram row.

*Certificate arithmetic.* Each file supplies multipliers for the equalities and one-sided inequalities just derived. Write their combination as $c dot x>=L$. For a multiplier of either sign use the corresponding finite endpoint of the row. Each Gram term has lower endpoint zero and nonnegative multiplier. To bound $c dot x$ above, first replace the coefficient of $Z_(r,j,s)$ at fixed $(r,s)$ by its maximum over allowed $j$. Its total mass there is $C(s,r)$ times the number of size-$s$ pair cells, a linear form on $P$. In the same way fold the maximum coefficient of $O_(r,j,g)$ over $g$ into $R_(r,j)$ for $r>1$. For each remaining group take its largest coefficient, including zero coefficients of admissible types, times its known mass. Group $P$ by the two weights, $T$ by its number of short columns, and $Q$ as one group. Group $R$ and $B$ by $r$. The masses for $U$ and the single-row variables are $C(n,3)$ and $n$. All variables are nonnegative, so the resulting number $U^*$ bounds $c dot x$ above.

The following are floors of the exact rational differences $L-U^*$. Each positive entry is a contradiction for that specific value of $h$. The listed numbers of base rows and Gram forms identify the eight multiplier files in order.

#align(center)[#numtable(columns: 9,
 table.hline(), [$h$], [0], [1], [2], [3], [4], [5], [6], [7], table.hline(stroke: .4pt),
 [Base rows], [280], [160], [165], [214], [215], [243], [236], [255],
 [Gram forms], [163], [28], [25], [21], [7], [0], [0], [0],
 [$floor(L-U^*)$], [10791], [40], [9187], [6296], [1184], [6224], [653], [58520], table.hline())]
For example, at $h=1$ the 160 base rows give $L=1012420512993610509/25000000000000000>40.49$. The 28 Gram forms have zero right-hand sides. After folding the coefficients, the upper bound $U^*$ is less than $10^(-8)$. Thus the smallest tabulated gap also gives a strict contradiction. The eight cases exhaust Lemma 2. With the verified 20-row construction, this proves Theorem 1.

= From strength three to strength seven

Suppose a strength-seven array on 32 columns has 334 rows. Every pattern on every four-column set $T$ leaves a strength-three array on 28 columns. By Theorem 1 each of its 16 cells has size $20+t_v$, where $t_v>=0$ and $sum_v t_v=14$. Let $p$ be the bitwise XOR of the 334 rows. Translate all rows by the same uniformly random binary 32-vector $z$ (addition modulo two), then append the fixed row $p$. The augmented array has $N=335$ rows and XOR zero. Translating an even number of rows preserves the XOR. Write
$ chi_A(x)=(-1)^(sum_(i in A) x_i), quad F_A=sum_x chi_A(x). $
Row sums here include multiplicity. The number of negative signs is even, hence $F_A equiv N (mod 4)$ at every degree. On any four-column set, the constant base of 20 in each cell cancels for a nonempty character. After augmentation there are 15 excess rows. Thus for $1<=abs(A)<=4$,
$ F_A in {-13,-9,-5,-1,3,7,11,15}. $

*Global moments.* Let $d_i$ be the Hamming distance distribution of two independent, uniformly chosen augmented row indices, and $q_i$ the Hamming weight distribution of one. Average both over $z$, and put $b_i=C(32,i)/2^32$. Each original row becomes uniform. Counting its two ordered pairs with the marker, as well as the marker paired with itself, gives
$ q_i=((N-1)b_i+bold(1)_(i=abs(p)))/N, quad
 d_i >= (2(N-1)b_i+bold(1)_(i=0))/N^2, quad d_0>=1/N. $
The last bound counts all pairs of identical row indices. For $K_s(i)=sum_a (-1)^a C(i,a)C(32-i,s-a)/C(32,s)$, expansion of the character sum and its square yields
$ X_s=bb(E)F_A=N sum_i K_s(i)q_i, quad
 Y_s=bb(E)F_A^2=N^2 sum_i K_s(i)d_i. $
The expectations also average over uniform $s$-subsets $A$. At any degree and integer $v$, the congruence above implies
$ Y_s-2v X_s >= -v^2+op("dist")(v,N+4bb(Z))^2. $
For the marker weight $j$ observed on a uniform four-set, put $a_(j i)=C(i,j)C(32-i,4-j)/C(32,4)$. Its distribution $m_j$ obeys
$ m_j-N sum_i a_(j i)q_i=-(N-1)sum_i a_(j i)b_i. $
These are the moment, lattice, probability floor and marker constraints in the certificate.

*Local Gram bounds.* Use as features the $M=529$ subsets $A$ of size at most two, including the empty subset. Their column vectors $chi_A$ on the augmented rows have Gram matrix $H_(A B)=F_(A △ B)$, where the subscript denotes symmetric difference. Its diagonal is $N$, and its rank is at most $N$. Classify features by any of three specified rules, always giving the empty set class 0. Put $v=(F_A+13)/4$ when $A!=emptyset$. The exact rule assigns $1+8(abs(A)-1)+v$. The two other rules assign $1+floor(v/2)+b$, with $b=12$ for a singleton and $b=4$ times a count for a pair. Count the singletons in the pair with $F_{i}>0$ for the sign rule, or $abs(F_{i})>=7$ for the magnitude rule. Here $F_{i}$ denotes the coefficient of the singleton. In all cases the classes range from 0 to 16.

Let $a,b$ now denote the classes of features $A,B$. Each of the following three expressions has nonnegative average over *all ordered* $A,B$:
$ v_a v_b H_(A B), quad (v_a-c)(v_b-c), quad
 (H_(A B)-L_(a b))^2 - (N-L_(a a))(N-L_(b b))/N. $
For the first two this follows from a Gram quadratic form and a scalar square, respectively. For the third let $L=C C^top$ with the supplied rational factor, and repeat its rows of $C$ by feature class to get a matrix $V$. The matrix $D=H-V V^top$ has at most $N$ positive eigenvalues, since it is negative semidefinite on the kernel of $H$. The verified inequalities $L_(a a)<N$ give positive trace. The trace estimate gives $tr(D^2)>=(tr D)^2/N$, which expands to the third expression after division by $M^2$.

These averages can be evaluated on a random four-set. If $u=abs(A union B)$, its chance of containing the pair is $C(4,u)/C(32,u)$. Enumerate the 11 features in a four-set, weighting each ordered term by $C(32,u)/(C(4,u)M^2)$. Averaging gives the full sum with normalization $M^(-2)$. A moment of degree $s<=4$ similarly averages over the $C(4,s)$ choices inside the four-set.

= Exact enumeration and the numerical contradiction

At a fixed four-set the raw excess is the vector $t$ of 16 nonnegative integers of sum 14. Its XOR, counting each word $t_v$ times, equals the restriction $m=p|_T$ because the removed uniform block has zero XOR. For $y$ in the four-bit cube let $f_A=sum_v t_v chi_A(v)$. The augmented character on nonempty $A subset.eq T$ is $chi_A(y) f_A+chi_A(m)$ when the random translation restricts to $y$. Average over all 16 choices. The marker statistic uses the unshifted weight $abs(m)$. This procedure gives the exact local moments and all local class-pair quantities as functions of $t$.

The supplied file has 95 rational multipliers, including 27 local constraints (13 scalar squares, five Gram quadratic forms and nine trace bounds). Interpret decimal strings exactly. For inequalities $A_i>=b_i$ take the supplied $y_i<=0$; equality multipliers are unrestricted. Then
$ d_0 <= sum_i y_i b_i + max_j r_d(j)+max_j r_q(j)+max_t r_t(t). $
Indeed the $r$'s are the coefficients of the three distributions in $d_0-sum_i y_i A_i$. The distributions are distance, weight, and the distribution of the raw four-column excess. Each distribution has mass one, and its weighted average is at most its maximum coefficient. The local coefficient includes the average over the 16 translations just described. Thus independent maximizations give a valid upper bound even when the distributions of a true array are dependent.

Here are the complete enumeration and rounding rules used to evaluate that inequality. Enumerate all nondecreasing lists of 14 integers from 0 to 15, or equivalently all $C(29,14)=77 558 760$ raw histograms. Permuting the four coordinate axes does not change the score. Independently flipping any axis of the raw excess leaves its XOR marker unchanged because 14 is even. It permutes the 16 translations in the average. Hence it suffices to score histograms whose four 1-counts are sorted and at most seven. This retains 1,019,660 histograms, including possible ties. For each, score its 16 translated histograms after adjoining the marker. Their mass is 15 and XOR is zero. To cache these scores, enumerate sorted lists of 15 words with XOR zero by choosing the first 14 and appending their XOR whenever it is at least the last chosen word. Choose a representative up to permutation of axes by the lexicographically largest list of nonempty character coefficients in increasing degree (within degree the fixed order of the checker). This gives 444,260 different keys. A full Walsh transform determines the histogram, so the key and the mass determine its score.

Use $D=10^14$ for the integer table. Round each coefficient *upward* to a multiple of $1/D$ after its positive combinatorial factor has been applied, before adding any terms. For each translation there are 15 nonempty characters and at most 66 unordered feature pairs (including equal pairs), each with three class rules. Double an off-diagonal term before rounding. Add the marker term 16 times and divide the total by $16D$. The program checks that a bound on the absolute sum fits a signed 64-bit integer. All remaining arithmetic uses rational numbers. The largest integer numerator is $1 976 439 488 526$. After adding the two distribution maxima and the constant term, the rational upper bound is
$ d_0 <= frac(44457013335565773714129040911399,15062584524800000000000000000000000) < 1/335. $
The difference from $1/335$ is exactly $505925544434226285870959088601$ divided by the displayed denominator. This contradicts the identical-index contribution. Thus 334 rows are impossible, proving Theorem 2.

= Reproducibility and sources

The #link("https://github.com/yimingtao1yi/binary-covering-array-bounds")[public companion repository] contains the eight rational certificates, Smolen's 20-row witness, the 334-row exclusion certificate, the Python checkers and the C11 enumeration source. In the #raw("strength3") directory, run #raw("python -B verify_all.py"). In #raw("strength7"), compile #raw("cc -O2 -std=c11 verify_counts.c -o verify_counts") and run #raw("python -B verify_335.py ./verify_counts"). Python 3.10 or later and a little-endian C11 target suffice. The checkers apply the saved rational multipliers directly to the formulas above.

*Contributions.* Yiming Tao initiated the investigation and set its objectives. OpenAI Codex substantially assisted in deriving the inequalities, searching for certificates, implementing and running the checks, and drafting this manuscript. The 20-row upper-bound construction is credited to Christopher Smolen.

+ I. Hiess and L. Kampel. _Determining Covering Array Numbers via Balanced Covering Arrays._ Theorem 1, 2025. #link("https://arxiv.org/abs/2510.17596")[arXiv:2510.17596].
+ J. Torres-Jimenez and I. Izquierdo-Marquez. _Construction of non-isomorphic covering arrays._ Discrete Mathematics, Algorithms and Applications, 2016. #link("https://doi.org/10.1142/S1793830916500336")[doi:10.1142/S1793830916500336].
+ C. Smolen. _ca-tools_, strength-three orbit construction and #link("https://github.com/chrispbsmolen/ca-tools/blob/8303539bd4f22e825c9696f69cb12b497410eb24/table/arrays/CA_20_3_28_2.txt")[20-row, 28-column array]. Commit #raw("8303539bd4f22e825c9696f69cb12b497410eb24"). Table archive #link("https://doi.org/10.5281/zenodo.24168008")[doi:10.5281/zenodo.24168008].
+ E. Sperner. _Ein Satz über Untermengen einer endlichen Menge._ Mathematische Zeitschrift 27 (1928), 544–548.
+ J. B. Kruskal. _The number of simplices in a complex._ In Mathematical Optimization Techniques (1963), 251–278. G. Katona. _A theorem of finite sets._ In Theory of Graphs (1968), 187–207.
