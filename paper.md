# Random-cluster connectivity on chains of vertex pairs

Working paper · v1.0 · 16 December 2026

**Research direction:** Steve Altes and Remy Altes. **Mathematics, computation, code, writing, and initial self-review:** Perplexity Computer.

## The result

For a graph with positive edge activities $z_e$ and cluster parameter $q>0$, let $w(A)=q^{k(A)}\prod_{e\in A}z_e$, counting isolated vertices. Write $Z=\sum_A w(A)$ and $Z_F=\sum_A w(A)F(A)$. The question in [Çiçeksiz and Ravichandran, Conjecture 6.3](https://arxiv.org/html/2610.00549v1#S6) concerns the sign of

$$
 D=Z Z_{FH}-Z_F Z_H=Z^2\operatorname{Cov}(F,H)
$$

for two pair-connectivity indicators, particularly when $0\lt q\lt 1$. We prove a special case with arbitrary activities and unbounded cycle rank, not the [general problem](https://lefttosolve.com/physics/p/random-cluster-connectivity-positive-correlation).

**Theorem.** Replace each node of a finite tree by a pair of distinct vertices, with different pairs disjoint. Allow an edge within each pair and any subset of the four edges between pairs at neighboring nodes. Choose two distinct nodes. Let $F$ and $H$ test connectivity of the two members of the first and second chosen pair respectively, by paths in the whole graph. Then every coefficient of $D$ in the edge activities is nonnegative for each $q>0$. More precisely, $D$ can be written as a polynomial with nonnegative rational coefficients in the activities, $q$, and $(1-q)^2$.

The two terminals of each event must belong to one designated pair. The result does **not** assert the inequality for arbitrary pairings of four vertices of such a graph. Edges can be omitted by setting their activities to zero. With all possible edges present, each neighboring pair of nodes forms a complete graph on four vertices. Thus the theorem includes configurations outside the [previously investigated class without a complete four-vertex minor](https://gist.github.com/Magicalliuning/2412fa142b27e27f355875c6e261ff3c/6a8fd53e4983d06d2f5e01a5768e553ed10a00b7).

We start with the path between the two chosen nodes. The last step incorporates every off-path branch.

## The two-state calculation

Number the pairs along a path from 0 to $m$, with $m\ge1$. Call a transition between neighboring pairs a link and a within-pair edge a rung. The active pair has state 0 if its vertices are separate and 1 if connected through the processed graph. Count a factor $q$ for each component as soon as it loses contact with the active pair. No such component can later reconnect to the rest of the path.

In a link give the four edges activities in the array

$$
 \begin{pmatrix}a&b\\c&d\end{pmatrix},
$$

with rows indexed by the old pair and columns by the new. Put

$$
\begin{aligned}
 u&=a+b+c+d, & x&=ad+bc,\\
 r&=ab+cd, & t&=ac+bd,\\
 v&=abc+abd+acd+bcd+abcd.
\end{aligned}
$$

The transfer matrix, with input states indexing rows, is

$$
 M=\begin{pmatrix}
 q^2+qu+t+x & qr+v\\
 q+u+t & r+x+v
 \end{pmatrix}.
$$

Indeed, with separate inputs and no edge both old components close. A single edge closes one. Two edges in a column leave the outputs separate, two in a row connect the outputs and close the unused input, and a matching leaves the outputs separate. For connected inputs a matching instead connects the outputs and no nonempty selection closes an input component. Three or four edges always connect the outputs. A rung of activity $y$ has matrix

$$
 N=\begin{pmatrix}1&y\\0&1+y\end{pmatrix}.
$$

Use the identity matrix for each missing rung. Let $P$ be the ordered product of the matrices, starting with the leftmost rung and ending with the rightmost. Write $e_0=(1,0)^T$, $e_1=(0,1)^T$. To finish the partition function, close either two components or one:

$$
 Z=e_0^T P (q^2,q)^T.
$$

### A determinant identity and its correction term

Let $Z^L,Z^R,Z^{LR}$ denote the partition functions when the left, right or both end pairs are wired, meaning that the two vertices in each wired pair are identified. Keep all original edges with their activities, even if a loop or parallel edges result. Then

$$
 \begin{pmatrix}Z&Z^R\\Z^L&Z^{LR}\end{pmatrix}
 =P\begin{pmatrix}q^2&q\\q&q\end{pmatrix}.
$$

Let $X$ be the weight of subgraphs in which the four endpoints lie in two distinct components, each containing one left and one right endpoint. Other components are allowed. For one wire the weight multiplier is $[1+(q-1)F]/q$, or its analogue for $H$. The product of the two multipliers is correct for simultaneous wiring except on the states counted by $X$. There both pairs start separate, but the first wire also connects the other pair. The correct factor is $1/q$ rather than $1/q^2$. Consequently

$$
 q^2 Z^{LR}=Z+(q-1)(Z_F+Z_H)+(q-1)^2 Z_{FH}+(q-1)X.
$$

Taking determinants, the transfer side gives $q^2(q-1)\det P$. Substituting the wire formulas on the other side and cancelling the common factor yields the polynomial identity

$$
 (1-q)D=XZ-q^4\det P. \qquad (1)
$$

The correction term is essential. Wiring two pairs independently without it gives an incorrect identity.

In a state counted by $X$, two distinct components must pass through every pair. Each occupies exactly one vertex of each pair. No rung is open and every link must be one of its two perfect matchings. Conversely such choices work, so

$$
 X=q^2\prod_{\text{links }i}x_i .
$$

## A local sign certificate

For every factor $M_i$ of $P$, including rungs, let $R_i$ be its first row sum, $\Delta_i=\det M_i$ and $W_i=x_iR_i$, taking $x_i=1$ for rungs. Write $\mathbf{1}=(1,1)^T$. We claim three identities or sign conditions:

$$
 M_i\mathbf{1}=R_i\mathbf{1}+(1-q)B_i e_1,\qquad
 W_i-\Delta_i=(1-q)A_i,\qquad
 W_i+\Delta_i=C_i,
$$

where $A_i,B_i,C_i$ all have nonnegative coefficients jointly in $q$ and the activities. For a rung these are $0,0,2(1+y)$, respectively.

For a link, subtraction gives $B=q+u+r$ and

$$
\begin{aligned}
 A&=(q+u)v-(t+x)r\\
  &=qv+uabcd+4abcd+a^2cd+abc^2+abd^2+b^2cd .
\end{aligned}
$$

For the sum, write $p=abcd$ and $s=abc+abd+acd+bcd$. Direct expansion gives

$$
\begin{aligned}
 \Delta={}&q^2(x+v)+q\big(u(x+v)-rt-v\big)\\
 &+(ad-bc)^2+(ad)^2(b+c+bc)+(bc)^2(a+d+ad).
\end{aligned}
$$

In this expansion, the coefficient of $q$ is the sum of $ux-s$ and $uv-rt-p$. Both have nonnegative coefficients: the first product contains each squarefree triple, while $us$ contains all four terms of $rt$ and four copies of $p$. The only possible negative term in the constant coefficient is $-2abcd$ from the square. This is cancelled by $+2abcd$ in $x^2$, which occurs in $W=xR$. This proves the local claims by hand.

## From a link to a path

Set $U=\prod_i x_i$ and let $\ell$ be the number of factors, including rungs. First,

$$
 E=\frac{Z/q^2-\prod_i R_i}{1-q}
$$

has nonnegative coefficients apart from a possible power $q^{-1}$. To see this, use $(1,1/q)^T=\mathbf{1}+(1-q)e_1/q$ and telescope successively from the right:

$$
 E=\frac{e_0^TPe_1}{q}
 +\sum_{i=1}^{\ell} B_i\left(\prod_{j>i}R_j\right)
 e_0^T M_1\cdots M_{i-1}e_1.
$$

Second, expanding the difference of two products gives

$$
 \frac{\prod_i W_i-\prod_i\Delta_i}{1-q}
 =2^{1-\ell}
 \sum_{\substack{S\subseteq\lbrace 1,\ldots,\ell\rbrace\\ |S|\ \mathrm{odd}}}
 (1-q)^{|S|-1}\prod_{i\in S} A_i\prod_{i\notin S} C_i.
$$

Indeed $2W_i=C_i+(1-q)A_i$ and $2\Delta_i=C_i-(1-q)A_i$. Even subset sizes cancel. All surviving powers of $1-q$ after division are even.

Combining these formulas with (1) gives

$$
 D=q^4\left[UE+\frac{\prod_i W_i-\prod_i\Delta_i}{1-q}\right].
$$

The factor $q^4$ clears the possible negative power in $E$. The resulting expression is a polynomial with nonnegative rational coefficients in the activities, $q$, and $(1-q)^2$. Cancellation was algebraic, so the identity also holds at $q=1$. This proves the path case.

### Branches and other two-terminal attachments

An off-path network meets the rest only in the two vertices of one pair. In that network alone, including both attachment vertices, let $Z_0,Z_1$ be the weights when they are separate or connected. Set $U_0=Z_0/q^2$ and $U_1=Z_1/q$. They are polynomials with nonnegative coefficients because the two states require at least two and one components respectively.

Gluing the network is equivalent to multiplying each relevant partition sum by $U_0$ and adding a parallel rung of activity $U_1/U_0$. For a separate state the two boundary components must be removed from its component count. For a connected state remove one, with the rung implementing the required identification in the rest. No marked vertex lies in the interior of the added network. For $D$, a term of rung degree $j\in\lbrace 0,1,2\rbrace$ becomes the same coefficient times $U_0^{2-j}U_1^j$. This preserves the stated certificate. Parallel rungs can be combined by $y_1+y_2+y_1y_2$.

Every off-path branch is such an attachment, proving the theorem. The same argument permits arbitrary two-terminal networks at these pairs, provided their interiors are disjoint from the rest and contain no marked vertices.

## Why the adjacent-coefficient idea fails

Take the path with all four cross edges at each link and no rungs. Write $C_m(q)$ for the coefficient in $D$ of the product of all $4m$ activities, each to the first power. The full four-edge coefficient in a single $\Delta$ is $q^2+3q-2$. In the term $XZ$, selecting a perfect matching for $X$ forces the complementary matching for $Z$ at every link. There are $2^m$ choices, each contributing $q^4$. Equation (1) therefore gives

$$
 C_m(q)=q^4\frac{(q^2+3q-2)^m-2^m}{q-1}. \qquad (2)
$$

At $q=1$ the quotient means the polynomial continuation, giving $5m2^{m-1}$. For $0\lt q\lt 1$, the base $q^2+3q-2$ lies strictly between $-2$ and $2$, so the numerator and denominator are both negative. For $q>1$ both are positive. Thus $C_m(q)>0$ throughout the positive axis, independently of the more general proof.

An eight-vertex example arises at $m=3$, with successive pairs $(0,7),(1,3),(2,4),(5,6)$. Its single negative coefficient can be handled by completing a square. But at $m=4$, with ten vertices and sixteen edges, we obtain

$$
 C_4(q)=q^5(96-88q-16q^2+95q^3+59q^4+13q^5+q^6).
$$

The two consecutive negative entries rule out a universal argument that each negative coefficient sits between two positive immediate neighbors. They do **not** refute the probability inequality. The odd-subset expansion explains why the chain is positive without requiring any such local pattern.

## Verification and scope

The [companion script](check_chain.py) enumerates the sixteen possible link configurations for each input state, checks the symbolic matrix and local identities, and expands the two required nonnegative polynomials. It independently enumerates complementary edge subsets through five links and checks (2). It also sums actual graph weights at unequal integer activities with all rungs present through three links, retaining $q$ symbolically. These tests complement the general algebraic proof. They do not replace it.

This is an AI-assisted working argument, not an independently refereed result. The general four-terminal conjecture on arbitrary graphs remains outside the scope of the proof. No priority claim is made.

