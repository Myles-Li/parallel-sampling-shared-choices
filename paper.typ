#set document(date: none,title: "The cost of a shared choice in parallel sampling")
#set page(paper: "us-letter", margin: (x: 68pt, top: 63pt, bottom: 59pt),
  header: context {set text(size:8pt,fill:rgb("#536678"))
    [PARALLEL SAMPLING #h(1fr) INFORMATION THEORY #h(10pt) / #h(10pt) RESEARCH NOTE]
    v(4pt)
    line(length: 100%,stroke:0.45pt+rgb("#acbfc7"))},
  footer: context {set text(size:8.5pt,fill:rgb("#536678"))
    [Shared choices #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"Libertinus Serif",size:11.5pt,fill:rgb("#142c3d"),lang:"en")
#set par(justify:true,leading:0.63em)
#set math.equation(numbering:none)
#let accent=rgb("#006d65")
#show heading.where(level:1): set text(size:17pt,fill:accent)
#show heading.where(level:2): set text(size:12pt,fill:accent)
#show link: set text(fill:accent)
#let tag(s)=text(size:9pt,fill:accent,weight:"bold",s)
#let boxnote(body)=block(width:100%,inset:10pt,radius:3pt,fill:rgb("#ecf5f4"),body)
#let D=$D$
#let E=$bb(E)$
#let prob=$bb(P)$
#let TC=$"TC"$
#let tr=$"tr"$
#let pos=$+$

#tag[RESEARCH ARTICLE  /  1.0]
#v(5pt)
#block[#set par(justify:false)
#text(size:26pt,weight:"bold")[The cost of a shared choice \
in parallel sampling]]
#v(4pt)
#text(size:13pt,fill:accent)[A sharp tradeoff between rounds, mixture size and forward error]

A decoder that fills many blanks at once can coordinate them by drawing a single label. Two labels can express a global choice of style even in a long passage. Now imagine many separate decisions, each of which has to be consistent with a nearby decision. How large must the shared menu be if the decoder skips a round of feedback?

*Abstract.* We answer this question for a symmetric binary Markov chain. At each round a deterministic function of the visible history chooses a batch. Its joint law can be any mixture of at most $K$ products. We minimize $log K$ under a hard round limit and a bound on forward relative entropy for the whole string. At spacing $d=2^(R-1)$, let $M=floor(n/d)$ and $delta=rho^d$. In the weak correlation limit, when $M delta^2$ diverges and the error budget is fixed and positive, the minimum is asymptotic to $M delta$. We also determine the entire leading curve when the budget is comparable to $M delta^2$. A spectral clipping rule gives that curve. The converse permits adaptive choices of positions. The construction uses a fixed first batch.

#boxnote[
  *Why feedback matters.* Take $rho=1/2$, $n=32,768$ and three rounds. The independent anchor scheme spends about 16 nats on 8,192 anchors. One more round reduces its loss to about 0.031 nats. At a budget of 0.1 nat, three rounds require more than $2^127$ global choices in the worst round. Section 9 gives a finite proof and a local alternative. This bounds support size alone.
]

The mechanism is geometric. At weak dependence and low cost, most consecutive first-round sites have spacings close to the grid spacing in relative terms. A shared label can generate correlations through a positive semidefinite matrix of conditional means. The diagonal measures information cost. Off the diagonal, deviations from the desired correlations consume the error budget.

There is a simpler alternative in this example. Give each neighboring pair its own random bit and let adjacent pairs overlap. With these local bits the leading error on the grid drops from $M delta^2/2$ to $M delta^4/2$. We prove a matching result for every fixed range of local sharing. A chain head can sample the law exactly if sequential work inside the head is available.

#pagebreak()
= 1. Model and results

Let $X_1$ be a uniform sign and let $X_(i+1)=X_i U_i$, where the independent signs $U_i$ have mean $rho in (0,1)$ and are independent of $X_1$. Write $P$ for the law. Fix $n,R >= 1$. At a history $h$, the next set $B$ of unfilled sites is determined before sampling. The batch law is
$ Q_(h)(x_B)= sum_(z=1)^K w_(z)(h) product_(i in B) q_(i z)(x_i | h). $
The weights form a probability vector. Sites are permanent. A new label is drawn each round. Only public positions and values and the round number survive. All histories finish within $R$ rounds, allowing empty rounds. Kernels are unrestricted, so this is an expressivity question. We charge maximum support per round. All logarithms are natural unless marked.

For $epsilon>=0$ let $H_*$ denote the smallest $log K$ with $D(P || Q) <= epsilon$. Here and below the double bar denotes forward KL, with target first. Put
$ d=2^(R-1), quad M=floor(n/d), quad m=floor(M/2), quad delta=rho^d, quad J(x)= ((1+x)ln(1+x)+(1-x)ln(1-x))/2. $
Thus $J(x)$ is the mutual information across a symmetric sign edge and $x^2/2 <= J(x) <= x^2$. The lower bound follows by integrating $J''(x)=1/(1-x^2)$, the upper by $ln(1+y) <= y$.

*Theorem 1 (finite budgets).* Set $c=(1-rho^2)^2/4$ and $B_rho=1/(1-rho)$. Every feasible head satisfies
$ c m delta <= 2 B_rho log K + sqrt(2m epsilon). $
For fixed $rho$ and $epsilon>0$, $H_* = O_(rho,epsilon)(1+M delta)$. Independent sampling suffices at error $(M-1)_+ J(delta)$. This error is optimal among independent heads when $R=1$ or $c^2 delta/2 >= 2 J(delta)$. At zero error the exact criterion is
$ n <= (2 floor(log_2 K)+1)(2^R-1). $

*Theorem 2 (sharp weak limit).* Fix $rho$. Suppose $delta -> 0$, $M delta^2$ is bounded away from zero and $epsilon>0$ is fixed. If $epsilon/(M delta^2) -> e$, then
$ H_* /(M delta) -> F(e). $
For $0 <= e <= 1/2$, let $A=2 cos Theta$ with $Theta$ uniform on $[0,2 pi]$. Choose $t in [-2,2]$ by
$ e=1/4 "Var"(min(A,t)), quad F(e)=1/2 bb(E)(A-t)_+. $
For $e >= 1/2$ put $F(e)=0$. Section 6 explains the endpoints. The same limit holds with varying budgets if $e>0$. Section 7 specifies a sufficient condition at $e=0$.


#pagebreak()
= 2. What changes when a round is removed?

#figure(image("frontier.pdf",width:97%),caption:[Theorem 2. The axes are $epsilon/(M delta^2)$ and the limiting value of $H_* /(M delta)$. The marked point has $t=0$.])

With the notation of Theorem 1, $m delta^2 -> infinity$ forces $log K$ of order $m delta$ by Theorem 1, uniformly in $R$ for fixed $rho$ and fixed positive budget. This includes bounded $R$. When also $m delta^4 -> 0$, the next round replaces $d$ by $2d$ and $delta$ by $delta^2$. An independent head then suffices. Here $delta -> 0$, so the more precise cost of saving that round is $(1+o(1))M delta$ nats. A bit count divides this number by $ln 2$.

For example, along $rho=1/2$, $M=2^(3d)$, $n=M d$, the independent error grows like $2^d/2$ and the next-round error decays like $2^(-d)/4$. The minimum log menu for fixed error grows like $2^(2d)$. At the other extreme, $m delta^2 -> 0$ eventually allows $K=1$. For the exact independent-head decision at a finite budget use Theorem 1 where applicable, including at the limiting threshold. A zero limiting rate alone does not imply a single component.

== Which alternative changes the cost?

*Theorem 3 (local sharing on the anchor grid).* Consider the $M$ signs on the regular grid alone. In a single batch let each independent random source be available within a span of at most $L$ consecutive grid sites. Each site can also use private randomness. For fixed $L >= 1$, as $M -> infinity$ and $delta -> 0$, the infimal forward error is
$ (1+o(1)) M delta^(2L) / 2. $
The lower bound holds for all laws with independence across sets separated by at least $L$ sites in index distance. The upper bound uses only a bounded number of independent bits per site for shared sources. For $L=2$ one fair bit per edge suffices. Independent contiguous groups of arbitrary within-group complexity pay $J(delta)$ per cut. The local result fixes the grid. It is not an optimization over adaptive local schedules.

An unrestricted first-order chain head can use the true transition kernels, with two states and sequential sampling or a separate parallel algorithm. The positions in a global mixture are conditionally independent given just one index. Its support can be exponential even when the description of the sampling algorithm is short.

#pagebreak()
= 3. A finite converse with adaptive positions

*Replay.* At a fixed public history, all complete words agreeing with the visible assignments take the same actions up to that point, by induction. The event is a cylinder. Padding with empty rounds and multiplying conditional probabilities gives
$ D(P || Q)=sum_t bb(E)_P D(P_h || Q_h), $
where $P_h$ is the target marginal on the chosen batch conditional on that history. Finite error ensures positive output probability for all words. The identity need not hold for a hidden randomized schedule with its trace omitted.

*Witnesses.* Label sites by reveal round. With $r>=1$ rounds remaining, every interval of $2^r$ still unfilled sites contains two sites revealed in a common round $t$ with no earlier site strictly between them and separation at most $2^(R-t)$, numbering rounds from one. Indeed, if a subinterval of length $2^(r-1)$ misses the current round, recurse there. Otherwise take the first current site in the left half and look in the next $2^(r-1)$ sites. For $r=1$ both sites must be current. Use the first qualifying round and break ties by position. Eligibility uses only past and current sets. Take one pair per disjoint window of length $2d$.

Within one round reveal these pairs analytically in spatial order. Condition on the public history and earlier whole pairs in this order. No additional conditioned site lies inside the next pair. For separation $s$ its conditional mass at signs $x,y$ is
$ ((1+a x)(1+r x y)(1+b y))/(4(1+a b r)), quad r=rho^s, $
where $a,b$ are nearest boundary signs times the corresponding powers of $rho$, or zero. Multiplication of the two-state transitions gives this formula. Thus, as in Wen et al., Lemma 27,
$ "Cov"(X,Y) = r (1-a^2)(1-b^2)/(1+a b r)^2 >= c r. $

*Accounting for the label.* Use the posterior lift of Ahmed et al. (LKF, Theorem 1). At history $h$ extend $P_h$ using the posterior $Q_(h)(z | x_B)$. The joint divergence to $w_z product_i q_(i z)$ is unchanged, since the posterior cancels. Denote the extension by $T$. For the next pair let $I_j$ be the information between that pair and the label under $T$ conditional on previous pairs, and $C_j$ its two-site mutual information given the label and previous pairs. Both average over the conditioning variables. Then
$ sum_j I_j <= log K, quad sum_j C_j <= D(P_h || Q_h). $
The first is the information chain rule. For the second, order the joint law label first, then whole pairs, then unused sites. The reference pair conditional is a product. Its divergence from the lifted conditional, with lifted law first, pays the pair mutual information plus two marginal divergences. Drop the remaining nonnegative charges.

#pagebreak()
= 4. Combining rounds and building a finite menu

For any fixed past the covariance splits into the mean conditional covariance given the label and the covariance of conditional means. Pinsker's inequality bounds the first in absolute value by $sqrt(2 C)$ after averaging, since the signed product has absolute value one. Each squared displacement of a sign mean from its marginal mean is at most twice the corresponding marginal KL. Thus the second contribution is at most $2 I$ by $2 a b <= a^2+b^2$ and data processing. Average over past pairs, using concavity of the square root. Reusing the unconditional label information at every pair would be invalid.

Set $w_t=delta/rho^(2^(R-t))$. These weights are at most one. Their sum is at most $B_rho$, since the exponents $d-2^(R-t)$ are distinct nonnegative integers. Each weighted pair contributes at least $c delta$. Average over histories and sum. Cauchy-Schwarz bounds the pooled residuals by $sqrt(2m epsilon)$ because exactly $m$ pairs occur per trajectory. This proves the first inequality of Theorem 1. The same proof works with individual caps, replacing $B_rho log K$ by $sum_t w_t log K_t$.

== The first batch and the tails

Place anchors at $d,2d,...,M d$. All holes have length at most $d-1$. In each remaining round sample one midpoint per nonempty hole from its exact bridge. Given the past, holes are independent. Induction on their length proves completion. All error is in the anchors. Using uniform anchors costs $(M-1)_+ J(delta)$ by the independent-increment representation.

For $M>=2$, write $P_0$ for their true law and $U$ for uniform. Independently mark each edge with probability $delta$. Copy across marked edges and give each connected component a fresh fair sign. This generates $P_0$. Keeping the marks and the signs on nontrivial components yields a conditional product $W_z$. For $j$ marks at most $2j$ sites are fixed. Consequently
$ bb(E)_z sum_x W_(z)(x)^2/P_0(x) <= ((1+3 delta)/(1-delta))^(M-1)=G. $
Indeed $P_0 >= (1-delta)^(M-1) U$, and the second moment against $U$ is at most $4^j$. Averaging $k$ independent products gives a law $V$ with expected $chi^2(V || P_0) <= (G-1)/k$ by expanding the square.

Choose $eta=epsilon/(2+2epsilon)$ and $Q=(1-eta)V+eta U$. Put $a=1-eta$, $b=eta/(1+delta)^(M-1)$. Then $Q>=a V$ and $Q>=b P_0$. The next page justifies
$ D(P_0 || Q) <= 1/a-1+chi^2(V || P_0)/b. $
This gives a concrete sufficient menu of $1+max(1,ceil(2(G-1)/(b epsilon)))$ and proves the stated order bound.

#pagebreak()
= 5. Exact results and finite decisions

*Direction of smoothing.* Write $p,v,q$ for masses. To bound $sum p^2/q-1$ use
$ p^2/q <= (2p-v)/a + (p-v)^2/(b p). $
If $p<=v$, first use $q>=a v$, then expand around $v$ and use $a v>=b p$. If $p>v$, expand the numerator as $(2p-v)v+(p-v)^2$ and use both floors separately. Sum and use $ln x <= x-1$. This argument tolerates zeros in $V$.

*Exact sampling.* Within a hole the law on $k$ selected sites is a path with invertible positive edge matrices and positive endpoint weights. Marginalizing intervening sites multiplies transitions. Flatten along alternating selected sites. Its rank is $2^floor(k/2)$ by Snyman, Fox and Bryant, Theorem 8, or by the following elimination. In applying the tree result use the unconditioned path with positive uniform root and positive nonsingular transitions. Endpoint conditioning only scales rows and columns. Even sites form a cut and the disjoint odd-even edges force its size. For odd length fix the last site, which only changes a positive factor. For even length take a putative dependence of columns indexed by even-site values. Vary the first odd site. Invertibility separates the sums for each fixed second site. Divide out the nonzero factor linking sites two and three and recurse. Thus columns are independent. Across holes ranks multiply. Conditioning on the even sites achieves the same product count, since the remaining odd sites are independent.

With $b=floor(log_2 K)$, a batch must therefore satisfy $sum floor(k/2)<=b$ over holes. With $a$ sites already filled at most $a+1+2b$ new sites are possible. Iteration gives Theorem 1. Conversely build an ordered list by inserting $2b+1$ sites into one gap and one into every other gap at each stage, including exterior gaps. Label all sites in final order. Restrict to a prefix for shorter lengths. Within each retained gap the count can only decrease, since removed sites are all to the right. Recompute the exact kernels for that shorter path.

*Independent optimum.* Let $A_0$ be the number initially chosen and $g_i$ the lengths of the remaining holes, including both ends and zeros. Let $W=sum_i floor(g_i/d)$. Then $M<= A_0+W$ by $n+1=sum_(i)(g_i+1)<=(A_0+1+W)d$ (if equality in the last bound holds, the same floor conclusion follows). At least $M-1-2W$ first-round edges have length at most $d$, since at most $W$ internal gaps are long. Their cost is at least $J(delta)$ each. For $R>=2$ the $W$ disjoint later windows of length $d$ force cost at least $c^2 delta/2$ each by the pair argument with no label. This proves the independent claim. The case $M=0$ is exact by bisection and $R=1$ is direct.

For finite precision at any $K$, dynamic programming over visible assignments minimizes current batch KL plus target-averaged future cost. Enumerate batches and rational kernels with simplex denominators at most $N+max(K,2)$. Rounding each probability upwards in units of $1/N$ then normalizing loses at most $R log(1+K/N)+n log(1+2/N)$ nats, giving convergent bounds. This exponential procedure does not decide every exact tie.

#pagebreak()
= 6. The sharp converse

*Reducing the first round to bounded correlations.* Work along a subsequence with $log K=O(M delta)$, since larger unbounded ratios need no lower bound. The first batch is deterministic. Apply Sections 3–4 to the $W$ disjoint length-$d$ windows in the remaining holes, now weighting by $sqrt(delta)/rho^(2^(R-t))$ for $t>=2$. Thus
$ c W sqrt(delta) <= 2B_rho log K+sqrt(2W epsilon). $
Young's inequality gives $W=O(M sqrt(delta)+epsilon/delta)$, so $d W=o(M)$ as $d delta^(1/2) -> 0$. Missing first-round anchors are controlled by $M<=A_0+W$. Excess anchors require a separate check.

Write $s_i$ for the successive first-round spacings including exterior distances from virtual endpoints $0,n+1$. The total excess above $d$ is at most $d W$, by $s_i=g_i+1$. This controls gaps longer than $d$. It leaves the possibility of shorter spacings. For example, choosing every $(d-1)$st site would leave enough time for bisection and destroy every exact length-$d$ run.

#boxnote[
*Short spacings.* For all real edges with $s_i<d$, apply the pair bound separately to each parity of edges. On either matching the sum of $rho^(s_i)$ is $O(log K+sqrt(A_0 epsilon))$. Summing over both matchings bounds $delta$ times the number of short real edges, say $J_0$. The remaining real edges have total length at least $(A_0-1-J_0)d$, so $A_0<=M+1+J_0$. Dividing by $M delta$ gives $A_0/M <= O(1+sqrt(A_0/M))$, using $epsilon=O(M delta^2)$. Thus $A_0=O(M)$.
]

We keep shorter edges within a fixed correlation range. Cut at every edge longer than $d$ and every edge with correlation above $C delta$, for fixed large $C>1$. The first kind causes at most $W$ cuts. The matching bound gives $O(M/C)$ cuts of the second kind. Since $A_0 >= M-o(M)$, for every fixed block length $l>=3$ we can keep disjoint consecutive blocks of $l$ sites whose internal correlations lie in $[delta,C delta]$, covering at least $M(1-O(l/C)-o(1))$ sites. In fact, the cuts create at most $1+W+O(M/C)$ runs. Each run loses fewer than $l$ sites to rounding. If necessary trim the number of blocks to $floor(M/l)$. For the next step use blocks of length $l+2$ and retain their middle $l$ sites. For each fixed $l$ take $C$ large enough that a positive fraction remains. Neither selection uses any sampled value.

#pagebreak()
== 6.1 The matrix constraint

For the selected sites of round one let $Z$ use the posterior extension of Section 3. Let $mu_i=bb(E)[X_i | Z]$. For each retained block with conditional law $r_Z$ write $u_Z$ for the product of its conditional marginals. The sum over blocks of $bb(E) D(r_Z || u_Z)$ is at most $epsilon$. Indeed, given the label, divergence to the reference product pays the dependence between blocks, the dependence within each block, and the discrepancies of the individual marginals. On the selected sites, entropy subadditivity gives
$ 1/2 sum_i bb(E) mu_i^2 <= sum_i I(X_i; Z) <= log K + "TC"(X_"selected"). $
Here total correlation is the sum of marginal entropies minus joint entropy. Dependencies between blocks could cross a cut. Discarding the outside sites as above costs a fraction $O(1/l)$ and makes every inter-block correlation at most $C delta$. The selected subsequence is a Markov chain, so total correlation is $O_(C)(M delta^2)$.

Write $N$ for the retained site count. Average over the $N/l$ blocks and over the label, denoting this average by brackets. Put $S=⟨mu mu^T⟩ /delta$, where $mu$ now denotes a block vector. Then $S$ is positive semidefinite and
$ "tr"(S)/(2l) <= (log K)/(N delta)+o(1). $
Let $T$ have zero diagonal and off-diagonal entries equal to the average unconditional correlations divided by $delta$. It is a path adjacency matrix with weights at least one and at most $C$, up to $O_(l,C)(delta)$ entries at larger distances. For fixed $l,C$, $S$ and $T$ stay bounded.

Write $"off"$ for deletion of the diagonal. We claim
$ 1/(4l) norm("off"(T-S))_F^2 <= epsilon/(N delta^2)+o(1). $
For bounded coefficients $v_(i j)$ test each conditional divergence with
$ f=delta sum_(i<j) v_(i j)(X_i-mu_i)(X_j-mu_j). $
The inequality $D(r || u)>=bb(E)_r f-ln bb(E)_u exp(f)$ follows by tilting $u$. Under $u$ the summands without their coefficients are centered, pairwise orthogonal and have variance at most one. Taylor expansion with uniform remainder gives $ln bb(E)_u exp(f)<= delta^2 sum v_(i j)^2/2+O(delta^3)$. The averaged linear term is $delta^2 sum v_(i j)(T-S)_(i j)$. Choose $v_(i j)=(T-S)_(i j)$ and sum. No smallness assumption on individual posterior means is needed.

#pagebreak()
== 6.2 Why the uniform cycle gives a lower bound

Unequal spacings need not converge to equal spacings. To remove their effect, let $G$ be the correlation matrix of an auxiliary symmetric sign chain on $l$ sites, with edge correlations $1/T_(i,i+1)$. Entrywise multiplication by $G$ preserves positivity of $S$, as it averages conjugation by diagonal sign matrices. It preserves trace and contracts the Frobenius residual. The transformed target tends to the unit path. Thus the same two bounds hold for that path. Adding the closing edge to form a cycle changes the normalized residual norm by at most $sqrt(2/l)$.

Average the transformed matrix over cyclic shifts. This preserves positivity and trace and cannot increase the squared error to the cycle. A real symmetric circulant has constant diagonal and is diagonal in the discrete Fourier basis. Write $b_j>=0$ for its eigenvalues, $a_j=2 cos(2 pi j/l)$ for the cycle eigenvalues, and use a bar for the average over $j=0,...,l-1$. The normalized cost and error are now
$ overline(b)/2, quad overline((a+overline(b)-b)^2)/4. $
Deleting the diagonal subtracts a scalar matrix, which accounts for the mean in this formula.

*Projection certificate.* Set $v_j=min(a_j,t)$, $c_j=(a_j-t)_+$ and $u=overline(c)$. Then $overline(v)=-u$. For every nonnegative $b$,
$ overline((a+overline(b)-b)^2) >= overline((v+u)^2)+2(t+u)(u-overline(b)). $
Expand around $v+u$, discard the nonnegative squared difference and use $(v_j-t)c_j=0$, $(v_j-t)b_j<=0$. This proves optimality at the clipping point whenever $t+u>0$.

First let $delta -> 0$ with $l,C$ fixed, then send $C$ to infinity and finally $l$ to infinity. The retention fraction tends to one in this order. More explicitly, if the original ratios tend to $h,e$, the two reduced quantities are bounded above in the iterated limit by $h,e$, respectively. This follows from $N/M >= l/(l+2)-O(l/C)-o(1)$ and the closing-edge norm bound. Riemann sums in the certificate converge to the expectations in Theorem 2. For each interior $t$, $t+bb(E)(A-t)_+=bb(E)(t-A)_+>0$. The derivative of the error with respect to $t$ is
$ 1/2 bb(P)(A>t) bb(E)(t-A)_+ > 0. $
This proves the lower bound at every interior error. At zero error take $t$ down to $-2$ in the bound for positive errors. At and beyond $1/2$ use nonnegativity.

#pagebreak()
= 7. Achievability at the sharp rate

We give the details of converting a distribution of product laws into a short list. Write $W=bb(E)_Z W_Z$ on $M$ signs and $i=ln(W_(Z)(X)/W(X))$ under $Z$ followed by $X$ from $W_Z$. Put $s=M delta$. Suppose $s -> infinity$, $M delta^2$ is bounded below and
$ bb(P)(i>h) <= exp(-c_0 s), quad sum_x P_0(x)^2/W(x) <= C_0 $
for constants $c_0>0$, $C_0<infinity$. Draw $k=ceil(exp(h+alpha s))$ independent components for fixed $alpha>0$, with empirical average $V$. For each $x$ truncate $W_(Z)(x)/W(x)$ at $exp(h)$ by setting larger terms to zero. Its second moment is at most $exp(h)$ times its original mean, which is one. The integrated bias is the displayed tail. Thus
$ bb(E)_V bb(E)_W (1-V/W)_+ <= exp(-c_0 s)+exp(-alpha s/2). $
Choose a list attaining this bound. For $gamma=exp(-c_1 s)$ with sufficiently small $c_1>0$, the set $V/W<1-gamma$ has exponentially small $W$ mass by Markov's inequality, hence exponentially small $P_0$ mass by Cauchy-Schwarz. Mix $V$ with uniform mass $gamma$ to obtain $Q$. On the good set $ln(W/Q)<=-2 ln(1-gamma)$, and elsewhere it is at most $M ln 2+c_1 s$. Since $M=O(s^2)$, we get
$ D(P_0 || Q) <= D(P_0 || W)+o(1). $
The additive term is exponentially small in $s$ up to polynomial factors.

== 7.1 Vanishing normalized error

Use the exact target $W=P_0$. Insert a hidden sign $Y_i$ between each pair of adjacent anchors in a longer symmetric chain with correlation $sqrt(delta)$. The visible subsequence has law $P_0$. Given the hidden signs the visible signs are independent. With $U_j$ the $2M-2$ independent increments of the longer chain,
$ i = sum_j ln(1+sqrt(delta) U_j) - sum_(j=1)^(2M-3) ln(1+delta U_j U_(j+1)). $
The second sum includes both visible and hidden marginal chains. Thus
$ bb(E)i=2(M-1)J(sqrt(delta))-(2M-3)J(delta)=(1+o(1))s. $
Changing one increment changes $i$ by $O(sqrt(delta))$. The bounded differences inequality gives the required tail at $h=(1+alpha)s$. Let $alpha$ decrease to zero. This covers fixed positive budgets and also $epsilon$ with $ln^+(1/epsilon)=o(s)$ when $e=0$.

#pagebreak()
== 7.2 Positive normalized error

Take any interior clipping point with error strictly below $e$. Fix $l>=3$ and use the positive semidefinite circulant $S$ whose eigenvalues are $b_j=(a_j-t)_+$. On each full block take $l$ independent fair signs $Y$, independently across blocks, and use a conditional product with mean vector
$ mu=sqrt(delta) S^(1/2) Y. $
Use independent uniform signs on the final incomplete block. The means are feasible for all sufficiently small $delta$ at fixed $l$. Write $W$ for the resulting marginal law before list reduction. If $P_l$ denotes the true block law and $U_l$ uniform, the density ratios are
$ P_l/U_l=1+delta sum_(i<l) x_i x_(i+1)+O_(l)(delta^2), $
$ W_l/U_l=1+delta sum_(i<j) S_(i j) x_i x_j+O_(l)(delta^2). $
The second expansion follows by multiplying out the conditional probabilities and using sign symmetry. For densities $1+delta f+O(delta^2)$ and $1+delta g+O(delta^2)$ on a fixed uniform space, normalized to mass one, the forward divergence is $delta^2 bb(E)(f-g)^2/2+O(delta^3)$ by Taylor expansion. With $A_l$ the unit path adjacency, orthogonality of distinct sign products therefore gives
$ D(P_0 || W)/(M delta^2)=norm("off"(A_l-S))_F^2/(4l)+1/(2l)+o(1). $
Each cut pays $J(delta)$, by subtracting the sum of block entropies from the product cross entropy and using the chain entropy. The remainder contributes $O_(l)(delta^2)$ before normalization. The right side tends to the desired clipping error as $l -> infinity$.

For one block the mean information is $sum_i bb(E)J(mu_i)-D(W_l || U_l)=delta "tr"(S)/2+O_(l)(delta^2)$. This follows by evaluating conditional product divergence to uniform in two ways. Each block information density is $O_(l)(sqrt(delta))$. Under $W$ the blocks are independent, giving the required tail at $h=s("tr"(S)/(2l)+alpha)$ by Hoeffding's inequality.

For finite positive $e$ with fixed budget, $M delta^2$ stays bounded. Under $P_0$ every block conditional on the past differs from $W_l$ by a density ratio $1+O_(l)(delta)$ uniformly, including the possible incoming edge. Its second moment under $W_l$ is $1+O_(l)(delta^2)$ by normalization. Iterating backwards yields the required bounded second moment for the whole word. If $M delta^2$ diverges the bound is $exp(O_(l)(M delta^2))=exp(o(s))$, still sufficient in the same proof. For varying budgets this also covers all positive finite $e$ under the stated lower bound on $M delta^2$.

Take first the weak limit, then large $l$, arbitrarily small slack and finally clipping error increasing to $min(e,1/2)$. Strict slack absorbs list reduction. If $e>1/2$ independent anchors already suffice. This finishes Theorem 2.

#pagebreak()
= 8. The value of overlapping local choices

All distances here are in anchor indices. Assume $L$ fixed. The lower bound uses only independence between any two sets at mutual distance at least $L$. This follows whenever independent shared sources have spans at most $L$ and private coins are independent.

*Lower bound.* Fix $l>L$. On $l$ sites the forward loss is at least
$ (l-L) delta^(2L) /2 + o_(l)(delta^(2L)). $
It suffices to prove this along sequences of competitors with loss $O_(l)(delta^(2L))$. By Pinsker their probabilities differ from the target by $O_(l)(delta^L)$ and both laws tend to uniform. In particular their site means are $O_(l)(delta^L)$. At distance $L$ the competitor moment is therefore $O_(l)(delta^(2L))$, whereas the target moment is $delta^L$. Taylor expansion of divergence about the target gives one half the uniform squared norm of the difference of their densities relative to uniform, up to $o_(l)(delta^(2L))$. Projecting on the $l-L$ orthogonal pair monomials gives the claim. Keep blocks of length $l$ separated by $L-1$ omissions. The competitor now factors across blocks, so their divergences add as a lower bound. Let $l$ tend to infinity after taking the joint limit in $M,delta$.

== A two-input implementation

For $L=2$ draw independent fair edge signs $Y_i$ and put $Y_0=Y_M=0$. Given them, draw independent signs with means
$ sqrt(delta) (Y_(i-1)+Y_i). $
This is feasible for $delta <= 1/4$. Write $b_i$ for the filtered mean of $Y_i$ after observing $x_1,...,x_i$. Bayes' rule gives $b_0=0$ and, for $i<M$,
$ b_i=sqrt(delta) x_i/(1+sqrt(delta) x_i b_(i-1)). $
Thus $abs(b_i)<=2 sqrt(delta)$ by induction. The next conditional mean $sqrt(delta)b_i$ differs from $delta x_i$ by at most $4 delta^2$. For $i>=2$ it equals $delta x_i-delta^2 x_(i-1)+O(delta^3)$ uniformly. The first two sites, when present, match exactly. A binary mean difference $h$ near uniform costs $(1+o(1))h^2/2$ in KL by Taylor expansion. This proves the matching constant here. Also, the chi-square bound gives at most $16(M-2)_+ delta^4/(1-4 delta^2)$ at finite length.

The filter is for evaluating the law. Generation can draw every edge bit in parallel, then all site values in parallel from local inputs. This uses a different resource from a single global index. Neighboring disjoint groups cannot share the edge bit across a cut. The best product of group laws uses true marginals and loses exactly the chain mutual information at each cut.

#pagebreak()
== 8.1 A construction for any fixed span

We give the details because approximation at each fixed length alone would not establish a uniform rate. For a finite set $S$ of distinct sites let $m_S=bb(E) product_(i in S) X_i$ under the true chain. Define cumulants $k_S$ recursively by
$ m_S=sum_(pi in cal(P)(S)) product_(B in pi) k_B, $
where the sum runs over set partitions and $m_emptyset=1$. Odd cumulants vanish by symmetry. For two sites $k_({i,j})=delta^(j-i)$ for $i<j$. For even $abs(S)>=4$,
$ k_S=O_(S)(delta^("diam"(S)+1)). $

To see this, temporarily use separate transition means on every intervening edge. The moment of ordered even sites is the product of edge means over the intervals pairing successive sites, by independent increments. Every monomial in the cumulant expansion crosses each cut with parity equal to the number of selected sites on its left, since it comes from products of moments on disjoint subsets. Moreover every intervening variable divides the cumulant. Setting it to zero splits the variables into independent groups, forcing the mixed cumulant to vanish by induction in the partition identity. At least one interior cut has even parity, between the second and third selected sites. This proves the extra degree.

Keep cumulants with diameter below $L$ and set the others to zero. This prescription defines a real sampling law for all sufficiently small $delta$ uniformly in $M$. For each retained nonzero cumulant on $S$ independently draw a vector of signs, one per member, uniform subject to their product equaling the sign of $k_S$. Any proper nonempty subproduct has mean zero. At site $i$ sum the received signs weighted by $abs(k_S)^(1/abs(S))$. Use the sum as the conditional mean of a private sign. There are boundedly many terms per site depending only on $L$, and each tends to zero. All means are feasible. Expanding products shows that the only surviving terms are whole sets forming partitions. This realizes exactly the prescribed moments.

*First differing coefficient.* For any fixed word length the true and constructed densities relative to uniform have the respective moments as coefficients of the monomials $product_(i in S) x_i$. A missing cumulant has degree at least $L$. At degree $L$ only a single pair at distance $L$ can be missing. Every additional nonzero block has positive degree. The difference of densities, target minus construction, thus starts with
$ delta^L sum_(j>L) x_(j-L) x_j. $
For a prefix conditional, divide by the preceding prefix density. Both denominators have constant coefficient one and previous terms cancel, leaving only the last pair. We next justify that this expansion has uniform remainder even on very long prefixes.

#pagebreak()
== 8.2 Uniformity in the prefix length

For the constructed law let $F_S$ be the density on an arbitrary subset of sites relative to uniform, evaluated at a fixed sign assignment. It is the sum over all collections of disjoint retained subsets $B subset.eq S$, each weighted by $k_B product_(j in B) x_j$. This follows by summing the preceding partition identity over all monomials. The empty collection has weight one. For $i in S$ put $R_(i)(S)=F_S/F_(S without {i})$. Splitting collections by whether they use $i$ gives
$ R_(i)(S)=1+sum_(B subset.eq S, i in B) k_B (product_(j in B) x_j) F_(S without B)/F_(S without {i}). $
Here the sum uses only retained nonzero blocks. Each quotient in the sum is a product of at most $L-1$ inverse ratios on smaller sets, obtained by deleting the other members in any fixed order.

All $R_(i)(S)$ are within $1/2$ of one for sufficiently small positive $delta$, uniformly in the assignment and the set. Indeed by induction the smaller inverse products are at most $2^(L-1)$, and the sum of absolute weights involving $i$ is $O_(L)(delta)$. This proves the claim and a uniform degree-zero approximation $1+O_(L)(delta)$. Induct on the expansion degree. If the ratios have expansions through degree $p$ with uniformly bounded coefficients and uniform $O_(L)(delta^(p+1))$ remainder, their reciprocals have the same property by the finite geometric formula. Multiplication by the weights in the recurrence raises the precision by one degree. All degrees through $L$ are therefore uniform.

For $i$ the last site of a prefix the ratio is twice the conditional probability. The true ratio is $1+delta x_(i-1)x_i$ after the first site. The conditional means differ by $delta^L x_(i-L)+O_(L)(delta^(L+1))$ for $i>L$, and coincide for shorter prefixes. Summing the uniform binary divergence expansion proves the upper bound in Theorem 3.

== Scope of the comparison

A fixed grid isolates the coordination mechanism. It also gives a legal construction for the full chain after exact bisection. For $M delta^2 -> infinity$ and $M delta^4 -> 0$ just one sign per edge suffices to make the total error vanish. With disjoint groups of bounded length the error diverges. One cannot use the local lower bound unchanged after optimizing the schedule, as additional rounds could use local bits again. The higher-span construction has a potentially large constant in $L$. Its role is to identify the dependence on range.

A distribution generated from one hidden fair sign followed by independent noisy copies needs at most two global components at any length. When at least two copies are informative their covariance rules out exact independence. Thus the Markov assumption matters even qualitatively.

#pagebreak()
= 9. A finite separation and its limits

#boxnote[
*Corollary 4.* Take $n=32,768$, $rho=1/2$ and $epsilon=0.1$ nat. With three rounds the global model requires $K>2^127$. Overlapping fair edge bits at the first batch achieve error below $0.083$ with three rounds. Independent batches with four rounds achieve error below $0.032$.
]

*Proof.* Use the $m=4096$ witnesses from Section 3. In the first round process pairs from left to right. There is no conditioned right boundary, so the covariance floor improves to $a=(1-rho^2)delta=3/64$. In later rounds put $r_t=rho^(2^(R-t))$. The bridge formula gives a floor of
$ a_t= (1-rho^2)^2 r_t/(1+rho^2 r_t)^2 $
since $r/(1+rho^2 r)^2$ increases for $0<=r<=1$. Weight the rounds by $1,a/a_2,a/a_3$, equal to $1,289/768,27/128$. Each weight is at most one. The proof in Section 4 now yields
$ log K >= (4096 a-sqrt(2 dot 4096 dot 0.1))/(2(1+289/768+27/128)) > 74 ln 2. $
Here $sqrt(819.2)<28.63$ and $ln 2<0.694$. Section 9.1 strengthens this preliminary bound.

For the edge-bit head take $v=(1-sqrt(1-4 delta))/2$, so $delta=v(1-v)$ and $v<0.067$. The filter in Section 8 preserves $abs(sqrt(delta)b_i)<=v$, since $delta/(1-v)=v$. Its conditional mean error is at most $delta v/(1-v)=v^2$. For binary means in $[-v,v]$ the KL divergence is the Bregman divergence of $J$, hence at most the squared mean difference divided by $2(1-v^2)$. Thus the error is at most $8190 v^4/(2(1-v^2))<0.083$. The fourth round permits spacing eight. Use $J(x)<=x^2/(2(1-x^2))$ with $x=1/256$. The file #raw("finite.py") checks these comparisons using fractions.

== What this rules out

Even an unrestricted router that adapts positions to all visible signs cannot compress the local choices into a menu of 127 bits per round here. The local construction draws 8,191 independent shared signs in the first batch. It may itself be written as a huge global mixture. The bits are cheap to draw in parallel and the conditional probabilities use only two neighboring inputs. A small program can therefore describe a large support. The bound alone implies no lower bound on parameters, memory or clock time.

If the budget instead scales as $n tau$, independent anchors already suffice whenever $J(delta)/d <= tau$. If the schedule has private randomness, a completed word need no longer identify its path. If latent memory persists, the next conditional kernel may have a larger effective menu. Both changes affect the accounting.

#pagebreak()
== 9.1 A sharper charge for a binary bridge

Fix the public history and all previously examined pairs. Write $p$ for the resulting pair law, $r=rho^s$ for its edge correlation parameter at distance $s$, and $S=X+Y$. Tilt $p$ by $exp(lambda S)$. This replaces each boundary parameter $b$ in Section 3 by $(b+tanh lambda)/(1+b tanh lambda)$, leaving $r$ fixed. Each new parameter has absolute value less than one. For any such parameters $u,v$,
$ (1-u^2)(1-v^2) <= (1-(u^2+v^2)/2)^2 <= (1+u v r)^2. $
By the bridge formula the tilted covariance is at most $r$. The log moment generating function of $S$ has second derivative equal to the tilted variance, hence at most $2(1+r)$. Integrating from zero gives
$ ln bb(E)_p exp(lambda (S-bb(E)_p S)) <= (1+r)lambda^2. $

For a pair law given the label let $x,y$ be the changes in the two means from $p$. The variational inequality of Section 6.1 gives divergence to $p$ at least $lambda(x+y)-(1+r)lambda^2$ for every real $lambda$. Maximizing yields $(x+y)^2/(4(1+r))>=x y/(1+r)$. Averaging over labels bounds the covariance of conditional means by $(1+r) I$. Thus Section 4 improves to
$ "Cov"_p(X,Y) <= (1+r)I+sqrt(2 C). $

Write $A_1(r)=3r/4$ and $A_2(r)=A_3(r)=9r/(16(1+r/4)^2)$ for the floors in Section 9 at the actual distance. Multiply by $a/A_t(r)<=1$. The signal is at least $a$, and the coefficient of $I$ is at most
$ max_(r_t <= r <= 1/2) (a(1+r))/A_t(r) = (a(1+r_t))/A_t(r_t), quad r_t=(1/16,1/4,1/2)_t. $
Indeed $(1+r)/r$ decreases, as does $(1+r)(1+r/4)^2/r=1/r+3/2+9r/16+r^2/16$ on this interval. The three maxima sum to $17/16+(5/4)(289/768)+(3/2)(27/128)=5681/3072$. The information charges are nonnegative and sum to at most $log K$ per round. The pooled residual bound is unchanged. Consequently
$ log K >= (192-sqrt(819.2))/(5681/3072) > 127 ln 2. $
This proves Corollary 4. The numerical certificate checks every admissible distance. The estimate concerns the largest menu across the three rounds.

#pagebreak()
= 10. Small output heads as a diagnostic

The following experiments ask whether changing the reach of a random label changes a fitted distribution. They do not assume natural text is a binary Markov chain. All heads use a 16-symbol prefix, a 16-dimensional embedding, two width-96 SiLU layers and layer normalization. They predict 8 or 16 symbols. For the matched arms a linear readout emits four symbol-logit vectors with four routing scores per site. It has identical shape, initialization and training examples at a given seed. Scores are pooled before group routing. Group size one makes the generated sites independent.

For TT the four channels represent a two-by-two matrix. A fair initial state, two-state transitions and emissions conditional on both endpoint states form a nonnegative tensor train. The edge variant averages the transition logits across incoming states. Its independent state draws can all run in parallel. Both train by summing over hidden paths. This is a small restricted implementation. The single, chain and two-stage heads use one vector per site. The chain adds a learned table row for the previous output. The two-stage head draws odd sites first, then adds learned left and available right neighbor rows to even logits. Each arm evaluates the prefix network once. The edge variant was added after the other designs.

AdamW uses learning rate 0.003, batch size 96, 600 updates and three seeds. Checkpoints every 100 updates compete on validation loss. Reported losses average the test scores of the winners, in bits per symbol. There was no separate hyperparameter search. We ran 216 fits across four sources, two lengths and nine heads. Test windows are shared, so these are paired diagnostics, not independent corpora.

== A controlled reversal

In one task draw an independent uniform symbol from four possibilities for each consecutive pair and duplicate it. In the second, repeat one uniform symbol everywhere. Prefixes are constant. At length 16 the two target entropies per symbol are 1 and 0.125 bits. For the matched heads below the parameter count is 65,280. Consistency is the fraction of 2,048 sampled strings per fit satisfying every required equality, averaged across seeds.

#set table(stroke:none,inset:5pt)
#table(columns:(1fr,1fr,1fr,1fr,1fr),align:(left,right,right,right,right),
 table.hline(stroke:0.7pt+accent),
 [Head],[Pairs, bits],[All pairs],[Style, bits],[All equal],
 table.hline(stroke:0.35pt),
 [Global],[1.887],[0.0%],[0.284],[82.8%],
 [Pairs],[1.056],[62.1%],[1.053],[0.0%],
 [Fours],[1.534],[0.4%],[0.596],[1.0%],
 [Edge],[1.539],[0.5%],[1.108],[0.0%],
 table.hline(stroke:0.7pt+accent))
A single label works well for the shared style. Its test loss still ranged from 0.126 to 0.601 across seeds. The paired head can exactly represent the paired target, yet it missed many complete strings after training. Its all-pairs score was 99.7% at length eight. Likelihood, support and successful sampling are different measurements.

#pagebreak()
== 10.1 Held-out byte prediction

We used two Project Gutenberg files, #link("https://www.gutenberg.org/ebooks/2009")[Darwin (2009)] and #link("https://www.gutenberg.org/ebooks/25852")[Dickens (25852)], with identifiers in parentheses. They were new to this experiment and already available locally. Raw bytes at least 128 map to zero. Split each file by byte position 80/10/10. Sample overlapping training windows and take the first 2,048 nonoverlapping windows from each later split. This includes boilerplate. The comparisons concern these files, without a claim about unseen authors.

#table(columns:(1.25fr,1fr,1fr,1fr,1fr,1fr),align:(left,right,right,right,right,right),
 table.hline(stroke:0.7pt+accent),
 [Head],[Params, 16],[Darwin 8],[Darwin 16],[Dickens 8],[Dickens 16],
 table.hline(stroke:0.35pt),
 [Single],[234,880],[4.324],[4.636],[4.232],[4.395],
 [Independent],[837,056],[4.288],[4.623],[4.207],[4.379],
 [Global],[837,056],[4.119],[4.506],[4.030],[4.295],
 [Pairs],[837,056],[4.023],[4.356],[3.936],[4.118],
 [Fours],[837,056],[3.998],[4.353],[3.926],[4.102],
 [TT],[837,056],[4.047],[4.354],[3.953],[4.123],
 [Edge],[837,056],[4.038],[4.371],[3.968],[4.148],
 [Chain],[251,264],[3.626],[3.809],[3.557],[3.639],
 [Two stages],[267,648],[3.683],[3.877],[3.623],[3.709],
 table.hline(stroke:0.7pt+accent))
The four-site groups beat the global four-way mixture in all 12 paired comparisons by 0.065 to 0.206 bits per mapped byte. Chain and two-stage heads did better still, with fewer parameters. Each group has four possible labels, so four groups together allow 256 label patterns. The comparison holds output shapes fixed, not total latent support.

*Costs.* On Darwin at length 16 the global, four-site, two-stage and chain runs took median update totals of 10.34, 9.48, 6.29 and 5.62 seconds. Complete batch-one sampling from the prefix took 0.99, 1.09, 1.04 and 2.36 ms. At batch 64 the corresponding times per batch were 7.45, 7.48, 6.80 and 11.55 ms. These include the prefix pass and all draws, excluding data loading. They are medians of per-seed medians over 30 calls after five warmups, on a shared two-thread CPU setup. Treat small differences as unresolved.

For each source, length and seed we also cut all training histories at the smallest final update time in that cell, selecting by validation within the cut. On the same Darwin task the means were 4.637, 4.490, 4.108 and 3.974. This retrospective check excludes evaluation overhead. On Darwin at length eight the matched edge head lost narrowly to global under that cut, reversing the fixed-step comparison. No large-model latency or downstream accuracy was measured.

*Repeated windows.* In column order 69, 18, 127 and 100 entire prefix-plus-output test windows were present verbatim in training after mapping. We reran 48 fits for global, fours, chain and two stages, dropping these test windows. The 288 validation values matched. Fours still beat global in 12 of 12 comparisons by 0.068 to 0.209 bits. This check leaves partial matches and within-file correlations intact.

#pagebreak()
= 11. Relation to previous results

*Parallel schedules.* #link("https://arxiv.org/pdf/2608.25505v2")[Wen, Liang, Lu and Lin, Serial Depth of Adaptive Parallel Sampling, v2], Theorem 11 and Lemmas 27–28, study exactly this source with independent predictions. They obtain depth $log_2 log_2 n+O(1)$ at fixed positive error, an exact zero-error depth, the bridge covariance and an interval argument. We use these ideas. Their depth includes an average-over-target notion. Our cap is hard, our distance bound depends on the round of discovery and we charge a finite shared index. #link("https://proceedings.mlr.press/v336/chen26e.html")[Chen, Cong and Li, COLT 2026] analyze schedule-dependent divergence. #link("https://arxiv.org/pdf/2610.03335v2")[Li, Jin and Wei, Theorem 3] separate randomized and deterministic scheduling. #link("https://arxiv.org/abs/2611.21285")[Wen, Liang and Lu] study planning on broadcast trees. These resources should be distinguished from a new label after a public batch choice.

*Finite mixtures.* #link("https://arxiv.org/pdf/2607.27529v1")[Ahmed et al., Latent-Kernel Discrete Flow Maps, Theorem 1 and Appendix D.4] already lift the target by the mixture posterior and charge conditional total correlation. On $M>=2$ anchors, their Eq. 14 gives only $log K >= J(delta)-epsilon/(M-1)$. Their Theorem 2 gives an exponential lower bound for parity in total variation. Here the chain has full support. Conditioning on earlier pairs avoids spending the full label entropy on every edge. The #link("https://openreview.net/forum?id=qB1qJv3woK")[Dependence Cost of Independent Updates] #link("https://acceptodds.com/papers/iclr2027-46248")[public abstract] reports an exponential exact mixture cost and two-round sampling for independent correlated pairs. We verified the abstract only.

*Joint predictions.* The #link("https://mansoor181.github.io/docs/mld3/index.html")[MLD3 project by Ahmed et al.] describes finite routed mixtures for distillation. We verified the web description, without locating a separate paper via its paper link. See also #link("https://arxiv.org/abs/2609.37533")[Ivanov et al., E-MoE] and #link("https://proceedings.mlr.press/v306/grivas26a.html")[Grivas et al., ICML 2026] on expressive joint heads. #link("https://arxiv.org/pdf/2607.03788v2")[Kim and Sung, Eq. 12 and Appendix B] explicitly contrast exponential canonical decomposition rank with train rank two. #link("https://arxiv.org/pdf/2611.18645")[Ahmed et al., Domino, Proposition 2] relate chain approximation error to adjacent information. #link("https://arxiv.org/pdf/2612.06600")[Li and Shen, Theorems 3.1–3.4] distinguish coordination from conditioning. Our law is fixed. Improving coordination need not correct stale predictions.

*Information and rank.* #link("https://link.springer.com/article/10.1007/s00285-023-01875-y")[Snyman, Fox and Bryant, Theorem 8] give the tree flattening result. The exact batch calculation and gap recurrence are benchmarks. Common information already lower-bounds nonnegative rank, as in #link("https://eccc.weizmann.ac.il/report/2013/056/")[Braun and Pokutta]. For synthesis and relaxation see #link("https://arxiv.org/abs/1208.4415")[Cuff], #link("https://arxiv.org/abs/1701.08362")[Yagi], #link("https://arxiv.org/abs/1709.02168")[Yu and Tan] and #link("https://arxiv.org/abs/2002.00779")[Gastpar and Sula]. We use the standard random-list method with a forward-loss check under a different target.

*Closest optimization.* #link("https://sia.mit.edu/dev_site/wp-content/uploads/2020/11/2020-huang-xu-zheng-wornell-isit.pdf")[Huang, Xu, Zheng and Wornell, A Local Characterization for Wyner Common Information], Definition 10, Proposition 11 and Eqs. 42–43, already give a local multivariate Gram objective and a quadratic penalty on pair errors. They require local conditional distributions in their information problem. The penalty is an optimization relaxation. Our contribution is an operational equality with a fixed whole-word loss, arbitrary posterior components, growing dimension, a hard per-round support cap and adaptive schedules. The cycle limit makes that equality explicit.

*Local sampling.* #link("https://arxiv.org/abs/1403.2448")[Holroyd and Liggett] distinguish finite dependence from block factors. #link("https://arxiv.org/abs/1702.00142")[Feng, Sun and Yin] address distributed local sampling. Theorem 3 exploits both viewpoints to obtain a forward-error constant for weak binary paths.

#pagebreak()
= 12. Checks, boundaries and implications

*From the mass table.* Enumerating small histories independently of the bridge calculation detects a failure of the grid at strong correlation. With four signs, two rounds and $rho=0.9$, independent anchors at 2 and 4 lose 0.37919 nat. The adaptive optimum is 0.11544. Revealing site 2 alone and then the other three attains it. The conditional loss is $J(0.9)-J(0.81)$ by the chain rule. Any singleton first batch leaves at least one adjacent pair on the same side, starting next to that singleton, with this conditional mutual information. Choosing no site costs $3 J(0.9)$. Choosing at least two costs at least $J(0.9^3)>=0.9^6/2$ in round one alone.

*Finite lists can fail.* At ten sites and correlation 0.16, five lists of eight hidden paths from Section 7.1, smoothed by one percent uniform mass, had forward errors from 0.203 to 0.335 nat. Uniform sampling alone costs 0.116. With 128 paths plus smoothing the range fell to 0.017–0.027. These are draws from one construction. They provide no lower bound for optimized lists.

*Formal scope.* The accompanying Lean code proves the round-sensitive window statement, an abstract exact schedule capacity, finite posterior and information identities, a sharp bounded-test divergence inequality, the weighted bound from a family of pair laws, smoothing, a spectral projection inequality and selected local and numerical estimates. The information results use explicit logarithm laws, and the sharp test uses unboundedness of natural numbers in the reals. The code does not formalize the entire reduction from adaptive samplers, the rank argument, the limiting analysis or the general cumulant construction. See the formalization inventory for exact interfaces.

*Interpretation.* A practical comparison should include a shared global label for document-level choices, local sharing for multiple nearby decisions, a cheap extra feedback stage and a sequential or structured head. Evaluate the joint log score and whole-output constraints at matched resources, and measure time through the final draw. Our controlled reversal warns against choosing one design solely from sequence length. The text tests favor a simple conditional head for log loss despite its smaller parameter count. They leave the costs of backbone calls in a deployed model open.

The exact finite menu for positive error outside the independent region, lower-order behavior at the clipping endpoints, and the optimum over adaptive local schedules remain open here. Tiny error budgets approaching exact generation can leave the rate regime in Theorem 2. Negative constant correlation of magnitude below one is handled by alternating sign flips, which preserve the admissible kernels and divergence. The same holds for known edge signs with fixed magnitude by a cumulative sign change. There is no general reduction for arbitrary transition magnitudes or language data.

#v(6pt)
#boxnote[*Disclosure.* The problem was developed through human direction and AI-assisted exploration. OpenAI Codex contributed to derivations, code, experiments, formal checks and writing. Numerical checks are internal replications. There has been no external peer review. The accompanying code records versions, data identifiers and limitations.]
