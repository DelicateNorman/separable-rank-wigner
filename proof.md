# Separable rank at the Wigner bound

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

19 December 2026 UTC. Equal contributions as problem proposers. Proof for review.

**Question.** Consider resonant two-body $s$-wave scattering with a Gaussian-regulated contact potential at total derivative order $2n$. Require exactly one unit Weinberg eigenvalue at zero energy and keep all the others in $[-1/2,1/2]$. Write $M_{n,k}$ for the supremum of the dimensionless effective range $\Lambda r_{\rm eff}$ at separable rank at most $k$, and $M_n=M_{n,n+1}$. Does
$$
                  \lim_{n\to\infty}\sqrt n\,
                  \big(M_n-M_{n,2\lfloor n^{1/3}\rfloor}\big)             \tag{1}
$$
exist in $(0,\infty)$? If so, determine it. This compares two optima, not the performance of a prescribed truncation algorithm.

**Results for review.** We first obtain the two unrestricted coefficients conjectured by Beck, Bazak and Barnea [1, Eqs. (29)–(30)] in the high-cutoff, scattering-length-only optimization. The distinction between a supremum and an attained value matters. Then with the spectral restriction we give an exact feasibility test and, for the Gaussian, derive
$$
 W_n-M_{n,k_n}=2\sqrt2\,\mathcal I\, n^{-1/6}+o(n^{-1/6})
                   \quad\text{for every } k_n\to\infty .                \tag{2}
$$
Here $W_n$ is the unrestricted resonant supremum and $0<\mathcal I<\infty$ is a continuum variational constant. No bounded rank sequence achieves this coefficient. In (1) the whole term in (2) cancels. We do not know the next scale of the difference.

![The exact example in section 8 uses the same zero-energy polynomial with two different constraints on the rank. The zero staircase is fixed by the total number of derivatives.](rank.png){width=92%}

\newpage

## 1. Normalization and scattering observable

Use nonrelativistic units $\hbar=1$, reduced mass $\mu$, cutoff $\Lambda>0$, $x=p/\Lambda$, $y=p'/\Lambda$, and $t=x^2$. Let $f(x)=e^{-x^2}$, or for comparison $f(x)=\mathbf1_{x<1}$. Write $w(t)=f(\sqrt t)^2$. Choose real polynomials $p_j(t)$ of exact degree $j$ orthonormal for $f(x)^2\,dx$ on $x\ge0$, with $p_j(0)>0$. Let $v(t)=(p_0(t),\ldots,p_n(t))^T$. Take
$$
 V(p,p')=-\frac{\pi^2}{\mu\Lambda} f(x)f(y)\,v(x^2)^T A v(y^2),
 \qquad A=A^T\in\mathbb R^{(n+1)\times(n+1)},\quad
 A_{ij}=0\ \text{if }i+j>n.                                               \tag{3}
$$
This is precisely the span of the monomials $x^{2i}y^{2j}$, $i+j\le n$, times the regulators, with symmetric coefficients. Either triangular basis change preserves this restriction and rank. Separable rank is $\operatorname{rank} A$.

For on-shell momentum $k$ put $s=k^2/\Lambda^2$. In the real reactance equation use
$$
 H(s)={\rm PV}\int_0^\infty
            \frac{x^2 f(x)^2}{s-x^2} v(x^2)v(x^2)^T\,dx,\qquad
 \tau(s)=C+C H(s)\tau(s),\quad C=-A .
$$
This follows from the radial measure $q^2dq/(2\pi^2)$ and propagator $2\mu/(k^2-q^2)$, as in [1, Eqs. (7)–(14)]. Thus $H(0)=-I$ and $A$ is the dimensionless zero-energy iteration matrix, with the attractive sign positive. The nonzero eigenvalues agree with the Weinberg eigenvalues [2, Sec. 2] by interchanging the two finite-rank factors, or by taking the limit from negative energy. At zero we use just this finite matrix, not a square-integrable bound state at threshold.

Set
$$
 F(s)=[w(s)v(s)^T\tau(s)v(s)]^{-1},\quad
 k\cot\delta_0(k)=-\frac{2\Lambda}{\pi}F(s)
                =-1/a+\tfrac12 r_{\rm eff} k^2+O(k^4).
$$
Indeed restoring the outgoing prescription adds $-i\pi\sqrt{s}\,w(s)v(s)v(s)^T/2$ to $H$. The rank-one update adds $i\pi\sqrt{s}/2$ to the reciprocal scalar, giving the usual $-ik$ in the scattering denominator. These identities are understood by continuation at a pole. In particular
$$
               \eta=F(0)=\frac{\pi}{2\Lambda a},\qquad
               \Lambda r_{\rm eff}=-\frac4\pi F'(0).
$$

The **rank question** uses only the Gaussian, $\eta=0$, a simple eigenvalue 1 of $A$, its eigenvector not orthogonal to $v(0)$, and every other eigenvalue in $[-1/2,1/2]$. This is an explicit margin for the other zero-energy modes, not a positive-energy convergence assumption. There are no negative-energy bound states under these conditions: at negative energy $-H$ is strictly between $0$ and $I$ by the integral formula, so $(-H)^{1/2} A(-H)^{1/2}$ has largest eigenvalue strictly below 1. Rank one on the constant polynomial is already feasible.

\newpage

## 2. The threshold polynomial

For comparison we also consider either regulator without a spectral margin. At finite nonzero scattering length require $I-A$ invertible; at resonance retain the simple, visible eigenvalue 1. No inverse of a singular coupling matrix on the entire space is needed.

Let $U$ have orthonormal columns spanning the range of $C$. Put $D(s)=(U^T C U)^{-1}-U^T H(s) U$, $z(s)=U^T v(s)$. Solve
$$
 D(s)y(s)=g(s)z(s),\qquad z(s)^T y(s)=1.
$$
The bordered system is nonsingular near zero: at finite length this follows from $D(0)$ invertible and a finite nonzero threshold amplitude. At resonance $D(0)$ has a one-dimensional kernel pairing nontrivially with $z(0)$, which gives the same conclusion by testing the homogeneous system against that kernel. Thus $F=g/w$, also at resonance, by the reciprocal formula or the bordered determinant identity. Equivalently one may start with the outgoing equation: the imaginary rank-one term just adds $i\pi\sqrt{s}\,w(s)/2$ to the bordered scalar $g$ for that equation, whose imaginary part then prevents a zero for small $s>0$. For the two regulators the real principal values are smooth in $s$ near $0$ from the right. For example on $0\le x<b<1$ subtract the analytic numerator evaluated at $x^2=s$ in the simple pole integral and use
$$
 {\rm PV}\int_0^b\frac{dx}{s-x^2}
    =\frac1{2\sqrt s}\log\frac{b+\sqrt s}{b-\sqrt s}.
$$
The remaining integral beyond $b$ is regular.

Write $q=Uy(0)$, $Q(t)=v(t)^Tq$. The zero-energy equations are
$$
                 Q(0)=1,\qquad q=A(q-\eta v(0)).                           \tag{4}
$$
At resonance this just normalizes the eigenvector. Differentiate $g=y^TDy$ and $z^Ty=1$ to obtain $g'(0)=-q^T H'(0)q-2\eta Q'(0)$. Since $\mathrm{PV}\int_0^\infty (s-x^2)^{-1}dx=0$ for $s>0$, subtract 1 in the integral for $q^T(H(s)-H(0))q/s$. Passing to zero as above gives
$$
 \Lambda r_{\rm eff}=\frac4\pi\left[
        \int_0^\infty\frac{1-f(x)^2 Q(x^2)^2}{x^2}\,dx
        +\eta\{w'(0)+2Q'(0)\}\right].                                    \tag{5}
$$
All polynomial derivatives are in the squared variable. At resonance the expression uses no off-resonant eigenvalues; they still matter for realizability.

**Density for the unrestricted optimization.** For $n\ge1$ and generic normalized $q$, take $h=q-\eta v(0)$ with $h_0\ne0$. Use only row and column zero of $A$:
$$
             A_{j0}=A_{0j}=q_j/h_0\quad(j>0),\qquad
             A_{00}=(q_0-\sum_{j>0} A_{0j}h_j)/h_0 .
$$
This gives (4). At $\eta=0$ the eigenvalue 1 is simple because the trailing block of $I-A$ is identity and its kernel is nonzero. For $\eta\ne0$ any null vector of $I-A$ would be proportional to $(1,A_{10},\ldots,A_{n0})^T$, and by (4) would have to be orthogonal to $v(0)$. The pairing of this candidate is $(1-\eta p_0(0)^2)/h_0$, nonzero for sufficiently small $|\eta|$. This is enough for the high-cutoff limit at fixed $a\ne0$. The missing hyperplane $h_0=0$ does not affect suprema. These constructions do **not** impose the half-unit margin.

\newpage

## 3. The two unrestricted coefficients

Write $Q_j=p_j/p_j(0)$, $h_j=p_j(0)^2$ (from here on $h_j$ denotes a scalar normalization, not a component of the vector in section 2). For $\eta=0$ the unconstrained extremal polynomial of degree at most $j$ with value 1 at zero is $Q_j$. Indeed a variation $tR(t)$ has zero linear term in (5) by orthogonality. Its quadratic cost is $(4/\pi)\int f(x)^2 x^2 R(x^2)^2\,dx$, strictly positive unless $R=0$. Denote the extremal value by $W_j$.

At fixed order, the supremum of (5) for small nonzero $\eta$ tends to $W_j$ as $\eta\to0$: by section 2 one maximizes over the full affine space, with a fixed negative definite Hessian and a continuous linear term. Order zero is immediate from $Q=1$ and the scalar equation (4). Thus this also computes the high-cutoff coefficient at fixed finite nonzero scattering length with no other matching. At resonance $W_n$ for $n>0$ is a supremum only: $Q_n$ would require $Ae_n=e_n$, impossible since $A_{nn}=0$.

Let $d_j=W_{j+1}-W_j$. Orthogonality and leading coefficients give
$$
 d_j=\frac4\pi\int f(x)^2\frac{(Q_j(x^2)-Q_{j+1}(x^2))^2}{x^2}\,dx
     =\frac4{\pi h_j}\frac{-{\rm lead}(Q_{j+1})}{{\rm lead}(Q_j)}.         \tag{6}
$$
Indeed $(Q_j-Q_{j+1})/t$ has degree $j$, so only the $Q_j$ component contributes to the pairing. The differences for distinct $j$ are mutually orthogonal for the divided weight in (6) by the same argument.

- Gaussian: $Q_j(t)=L_j^{-1/2}(2t)/L_j^{-1/2}(0)$, $h_j=(2\sqrt2/\pi)\Gamma(j+1/2)/j!$. The negative leading ratio is $2/(j+1/2)$.
- Sharp: $Q_j(x^2)=P_{2j}(x)/P_{2j}(0)$ for Legendre polynomials, $h_j=(4j+1)[\binom{2j}j/4^j]^2$. The negative leading ratio is $(4j+3)(4j+1)/(2j+1)^2$.

For verification, use $L_j^{-1/2}(z)=z^{1/2}e^z(d/dz)^j(e^{-z}z^{j-1/2})/j!$. The leading and constant coefficients are $(-1)^j/j!$ and $\Gamma(j+1/2)/(\sqrt\pi j!)$. Integrating by parts $j$ times gives orthogonality and squared norm $\Gamma(j+1/2)/j!$ for $z^{-1/2}e^{-z}dz$; $z=2x^2$ adds the factor $1/(2\sqrt2)$. Likewise $P_m(x)=(d/dx)^m(x^2-1)^m/(2^m m!)$ has leading coefficient $2^{-m}\binom{2m}m$ and for $m=2j$ constant $(-1)^j\binom{2j}j/4^j$. The same integrations give the norm squared on $[-1,1]$ as $4^{-m}\binom{2m}m\int_{-1}^1(1-x^2)^m dx=2/(2m+1)$.

At order zero (5) gives $4\sqrt{2/\pi}$ and $4/\pi$ respectively, using integration by parts for the Gaussian. Substitution in (6) proves by induction
$$
 W_n^{\rm G}=4\sqrt2\frac{\Gamma(n+1)}{\Gamma(n+1/2)},\qquad
 W_n^{\rm S}=4\left(\frac{\Gamma(n+1)}{\Gamma(n+1/2)}\right)^2.            \tag{7}
$$
These are the patterns in [1]. This argument concerns a supremum over regular threshold fits as specified above. It does not prove simultaneous fitting of shape parameters, convergence of a particular running of couplings, or removal of a regulator from all observables.

Write $Q=\sum_{j=0}^n \alpha_j Q_j$, so $\alpha_j=p_j(0)q_j$, and let $S_i=\sum_{j=0}^i\alpha_j$, $S_{-1}=0$, $S_n=1$. Then $Q-Q_n=\sum_{i<n}S_i(Q_i-Q_{i+1})$. Equation (6) gives the exact loss
$$
                     W_n-\Lambda r_{\rm eff}=\sum_{i<n} d_i S_i^2 .        \tag{8}
$$
For the rest of the note take the Gaussian only. In particular
$$
 d_i=2\sqrt2\,\frac{\Gamma(i+1)}{\Gamma(i+3/2)},\qquad
 d_i h_i=\frac{8}{\pi(i+1/2)},\qquad q_i^2=\alpha_i^2/h_i .               \tag{9}
$$

\newpage

## 4. Which resonant vectors are possible?

Let $z=q/\|q\|$ and write $P=I-zz^T$. The spectral requirement is equivalent to $A=zz^T+R$ with $R=R^T$, $Rz=0$, $\|R\|\le1/2$. Before imposing symmetry of $R$ one can instead require
$$
                     \begin{pmatrix} P/2 & R\\ R^T & P/2\end{pmatrix}
                                \succeq0.                                 \tag{10}
$$
Indeed positivity annihilates the null vectors on both diagonal blocks and then bounds the contraction on $z^\perp$. We can symmetrize $R$ at the end since the prescribed entries $R_{ij}=-z_i z_j$ for $i+j>n$ are symmetric.

**Test.** With no rank constraint, $q$ normalized by (4) at $\eta=0$ in the sense $v(0)^Tq=1$ is realizable exactly when, for each $j=0,\ldots,n-1$,
$$
 H_j=\sum_{i=0}^j z_i^2,\quad B_j=\sum_{i=n-j}^n z_i^2,\qquad
                        H_j\ge\frac{4 B_j}{1+3 B_j}.                       \tag{11}
$$
Equivalently $4(1-H_j)B_j\le H_j(1-B_j)$, a condition unchanged by replacing $j$ with $n-1-j$.

For necessity, restrict (10) to first-copy indices $j+1,\ldots,n$ and second-copy indices $n-j,\ldots,n$. The entire cross rectangle is fixed. Along the two restricted $z$ directions the diagonal entries in unit coordinates are $H_j/2,(1-B_j)/2$ and the cross entry is $-\sqrt{(1-H_j)B_j}$. The determinant gives the test; orthogonal directions are automatic, including by direct inspection when either vector vanishes. This argument applies also to any rectangle where $A$ vanishes for additional reasons.

For sufficiency, realize the second copy as Gram vectors of $P/2$, then insert the first copy in order $n,n-1,\ldots,0$. The already prescribed neighbors of index $i$ are the previously inserted first-copy vectors and the second-copy vectors with index $>n-i$. All their mutual products are fixed. The enlarged Gram matrix on this set and the new vector is positive semidefinite by the rectangle test for $j=i-1$, or by $P\succeq0$ when $i=0$. A realization extends the existing one: identify the equal Gram systems by the isometry of their spans and add a fresh orthogonal direction as needed. This also handles singular submatrices. The resulting Gram matrix completes (10). Symmetrizing proves sufficiency.

**Using the test.** The inputs in the accompanying checker are nonnegative integer weights proportional to $z_i^2$. Taking positive square roots guarantees visibility because every $p_i(0)>0$. With signs prescribed, nonzero overlap must also be checked. Feasibility is independent of the signs, but (8) is not. The test alone is not sufficient for a given rank.

**Block version.** Suppose there are $r$ mutually orthogonal low packets and $r$ high packets, each a unit vector on disjoint index sets. Allow all low-low entries, no high-high entries, and the $l$th high packet to couple only to low packets $1,\ldots,l$. For a unit vector in their span use sums of its squared components over the first $l$ low and first $l$ high packets in (11), for $1\le l\le r$. These tests suffice and are necessary: order the low packets first and the high packets in reverse order, and apply the test in dimension $2r$. Extending by zero gives rank at most $2r$; we will place the packets so all allowed entries respect (3).

\newpage

## 5. A continuum constant for the first loss

Take $u$ locally absolutely continuous on $[0,\infty)$ with $u(0)=1$. Define
$$
 B(x)=\int_0^x |u'(s)|^2\,ds,\quad B_*=\lim_{x\to\infty} B(x),\qquad
 \Phi(b,t)=\frac{bt}{b+t},\quad \Phi(b,\infty)=b,\quad\Phi(0,0)=0 .
$$
Define the constant in (2) by
$$
 \mathcal I=\inf_u \mathcal J(u),\qquad
 \mathcal J(u)=\int_0^\infty\left[u(x)^2+\frac{\Phi(B(x),B_*)}{x^2}\right]dx. \tag{12}
$$
Admit only finite costs, allowing $B_*=\infty$. Since $b/2\le\Phi(b,t)\le b$ for $0\le b\le t$, Tonelli gives
$$
 \tfrac12\int_0^\infty |u'|^2/x\,dx
 \ \le\ \int_0^\infty \Phi(B(x),B_*)/x^2\,dx
 \ \le\ \int_0^\infty |u'|^2/x\,dx .
$$
In particular the infimum is finite by taking a function constant near zero then descending linearly to zero. It is at least $1/4$: if the weighted derivative integral is less than $1/2$, Cauchy–Schwarz gives $|u(x)-1|\le1/2$ for $0\le x\le1$.

### The lower bound

Set $L=n^{1/3}$, $a_0=2\sqrt2/\pi$, $m=\lfloor(n-1)/2\rfloor$. Define rescaled masses
$$
 A_j=a_0 n^{-1/6}\sum_{i=0}^j q_i^2,\qquad
 D_j=a_0 n^{-1/6}\sum_{i=0}^j q_{n-i}^2,\qquad N=a_0 n^{-1/6}\|q\|^2
$$
for $0\le j\le m$. At $m$ the two groups are disjoint. Equation (11) gives $D_m\le N/3$ by solving the inequality with $A_m\le N-D_m$. Thus
$$
           A_j\ge \frac{4D_j}{1+3D_j/N}\ge4\Phi(D_j,D_m).                \tag{13}
$$

Multiply (8) by $n^{1/6}/(2\sqrt2)$ and consider any sequence of bounded scaled loss. As $d_i$ decreases,
$\sum_{i\le m}d_i(S_i-S_{i-1})^2\le4\sum_{i\le m}d_i S_i^2$.
Using (9), the scaled low part is bounded below by
$$
 \frac L4\sum_{i=0}^m\frac{A_i-A_{i-1}}{i+1/2}
   =\int_0^\infty \frac{\mathcal A_n(x)}{4x^2}\,dx ,                     \tag{14}
$$
where $A_{-1}=0$ and $\mathcal A_n$ is the cumulative step function with jumps $A_i-A_{i-1}$ at $(i+1/2)/L$, held constant after the last jump. Thus $A_j\lesssim (j+1/2)/L$ and the same holds for $D_j$ by (13).

Interpolate $u_n(j/L)=S_{n-j}$ linearly starting at $u_n(0)=1$, through $j=m+1$. On every bounded $x$ interval,
$$
 D_j=(1+o(1)) L\sum_{i=0}^j (u_n(i/L)-u_n((i+1)/L))^2
     =(1+o(1))\int_0^{(j+1)/L}|u_n'|^2 ,
$$
uniformly for $j=O(L)$ since $h_{n-i}\sim a_0/\sqrt n$ there. The local bounds give a subsequence converging uniformly on compact intervals with derivatives weakly convergent in local $L^2$. Call its limit $u$. For $j=\lfloor Lx-1/2\rfloor$ at any fixed $x>0$, weak lower semicontinuity (first on shorter intervals) gives $\liminf D_j\ge B(x)$; by monotonicity $\liminf D_m\ge B_*$. Both arguments of $\Phi$ enter monotonically. Thus at every $x>0$,
$$
                  \liminf \mathcal A_n(x)\ge4\Phi(B(x),B_*).
$$
Fatou in (14) gives the second term of (12). On the disjoint high indices $i=n-j$ for $1\le j\le XL$ with fixed $X$, $n^{1/6}d_{n-j}/(2\sqrt2)\sim 1/L$ uniformly, so the scaled high sum there tends to $\int_0^X u^2$. Sending $X$ to infinity proves the lower bound $\mathcal I$ for every subsequential lower limit, including for unrestricted rank under the spectral constraint.

\newpage

## 6. Recovery with finitely many separable terms at any fixed precision

First, (12) has the same infimum over compactly supported piecewise linear functions equal to 1 near zero. To check this, cut off $u-1$ near zero (zero on $[0,\epsilon]$, original beyond $2\epsilon$ with a linear transition multiplier). The extra derivative cost tends to zero since
$$
                 |u(x)-1|^2\le \tfrac{x^2}{2}\int_0^x |u'(s)|^2/s\,ds.
$$
Cut off $u$ beyond $R$ by a multiplier decreasing linearly to zero at $2R$. The extra squared weighted derivative from the multiplier is bounded by $R^{-3}\int_R^{2R} u^2$. These approximations converge in $L^2$ and for derivatives in $L^2(dx/x)$. They also converge for derivatives in unweighted $L^2$ if $B_*<\infty$, and otherwise the new terminal masses tend to infinity by local convergence. Piecewise linear approximation on the remaining compact interval away from zero gives the same properties, for instance by averaging the derivative on fine cells. To check convergence of the nonlinear term, the integrated absolute difference of the cumulative masses with weight $x^{-2}$ is at most $\int |(u_{\rm new}')^2-(u')^2|/x$, tending to zero. Use that $\Phi$ is 1-Lipschitz in its first argument, and dominated convergence for the change of the terminal mass with first argument fixed.

Fix such a piecewise linear $u$. Partition its nonconstant pieces into finitely many intervals $[a_l,b_l]$, $l=1,\ldots,r$, in increasing order with $a_1>0$. Ignore constant pieces. Set
$$
          B_l=B(b_l),\quad G_l=4\Phi(B_l,B_*),\qquad G_0=0 .
$$
We construct vectors of rank cost at most $2r$ with limiting scaled loss
$$
               \int_0^\infty u^2\,dx+
                            \frac14\sum_{l=1}^r\frac{G_l-G_{l-1}}{a_l}.   \tag{15}
$$
As the partition is refined, the sum tends to $\int x^{-1}\,d\Phi(B(x),B_*)=\int \Phi(B(x),B_*)x^{-2}dx$. Here the strictly positive initial constant interval and compact derivative support remove endpoint difficulties.

**High packets.** Round the partition nodes to multiples of $1/L$, keeping the values at them and joining linearly. Call the result $\tilde u$; distinct nodes stay distinct for large $n$. Use $\alpha_{n-j}=\tilde u(j/L)-\tilde u((j+1)/L)$ on each rounded interval, one packet per interval. These increments sum to 1. Let $D^{(l)}$ be the scaled high mass through packet $l$, in the units of (13). As in section 5, $D^{(l)}\to B_l$, and the scaled high cost converges to the integral in (15).

**Low packets.** Set $G_l^{(n)}=4\Phi(D^{(l)},D^{(r)})$ and $G_0^{(n)}=0$. Put a low packet with scaled mass $G_l^{(n)}-G_{l-1}^{(n)}$ just to the left of $L a_l$. Specifically take $\lfloor\sqrt L\rfloor$ consecutive low indices on which $S_i$ alternates between $c_l$ and $-c_l$, starting and ending next to zeros outside this run. The corresponding $\alpha_i=S_i-S_{i-1}$ include the last return to zero. End the packet, including that return, at or before the first $j$ of the corresponding high packet, with distance at most two indices from $L a_l$. For fixed partition the packets are disjoint for large $n$. Choose $c_l>0$ by the mass equation, possible by homogeneity. Each low packet has total increment zero. Put zero increments elsewhere. This defines consistent partial sums, since all low packets finish at zero and the reversed high increments run from 1 back to zero.

On a low packet the vast majority of increments have magnitude $2c_l$, with two end increments of magnitude $c_l$. Since $d_i$ is asymptotically constant in ratio there, (14)'s first inequality is asymptotically an equality on that packet. All its jump positions tend to $a_l$. This proves the low-cost term in (15).

**Admissibility.** The scaled low mass is $G_r^{(n)}=2D^{(r)}$, hence the total is $3D^{(r)}$. The low and high packet prefixes satisfy (11) with equality after normalization. Use the block version of section 4 on the unit directions of the $q$ packets. Every permitted low-high product has index sum at most $n$ by the placement rule. Low-low products are also allowed. This gives an actual real symmetric matrix of rank at most $2r$, with the required spectrum and the chosen resonant vector. There is no rank hidden in the matrix completion outside the packet span.

For any tolerance first choose $u$ and a finite partition, then let $n\to\infty$. Any $k_n\to\infty$ eventually suffices, proving the upper bound in (2). There is no uniform rate here when the number of packets grows with $n$.

\newpage

## 7. Why bounded rank is insufficient

For every fixed positive integer $K$,
$$
 \liminf_{n\to\infty}\frac{n^{1/6}}{2\sqrt2}(W_n-M_{n,K})>\mathcal I .     \tag{16}
$$
Indeed in the high rows $n,n-1,\ldots,n-m$ mark each row which increases the dimension of the span so far. There are at most $\lfloor K/2\rfloor$ such marks: the high-high block is zero, so a nonsingular $d$-row minor of the high-to-low block supplies a nonsingular $2d$-row principal submatrix, by pairing those row and column indices.

For $0\le j\le m$ let $l(j)$ be the last marked position at or before $j$ in this list, counting the row $n$ as position 0, or $-1$ if none. Every row through position $j$ is supported in columns $0,\ldots,l(j)$: this holds for the marked rows by (3), and for their linear combinations. Consequently the rectangle argument for (11) gives
$$
                       A_{l(j)}\ge4\Phi(D_j,D_m),                           \tag{17}
$$
including the case $A_{-1}=0$. Here $A_i$ denotes the scaled cumulative mass of section 5. This is a stronger test than (13).

If (16) failed we could take a subsequence and feasible nearly minimizing losses with scaled value tending to $\mathcal I$. Repeat section 5, replacing the step function in the lower bound (14) by the smaller one with values $A_{l(j)}$ and the same mesh. By (17) its pointwise lower limit still dominates $4\Phi(B(x),B_*)$. But now the step functions have a uniformly bounded number of jumps and are locally bounded by (14). Pass to a further subsequence on which jump positions converge in $[0,\infty]$ and the functions converge off these limiting positions to a step function. This follows, for example, by also extracting convergence at positive rational points by monotonicity and local bounds.

There must be equality of the limiting step function almost everywhere with $4\Phi(B(x),B_*)$: any strict integral excess in (14) over that term would force a scaled limit strictly above $\mathcal J(u)\ge\mathcal I$. The latter function of $x$ is continuous and nonconstant, being zero at zero and positive somewhere because $u(0)=1$ and $u\in L^2$. It cannot equal a finite step function almost everywhere. This proves (16) without assuming uniqueness of a continuum optimizer.

**A finite rank certificate.** Start with last index $-1$ and cumulative low mass zero. Scan the cuts through $m$. Whenever the last retained low mass fails (11) against the current high mass, record the current index and retain its low mass instead. Each such event forces at least one mark strictly after the preceding recorded index and no later than the present one, by (17) or its stronger normalized rectangle form. These windows are disjoint. Twice the number of events is therefore a rank lower bound. This is the obstruction implemented in verify.py.

\newpage

## 8. Exact checks and the unresolved scale

Take $n=3$ and
$$
 z=\tfrac13(\sqrt3,\sqrt3,\sqrt2,1)^T,\qquad
 A=\begin{pmatrix}
 1/4&1/4&\sqrt6/12&\sqrt3/3\\
 1/4&1/4&\sqrt6/4&0\\
 \sqrt6/12&\sqrt6/4&0&0\\
 \sqrt3/3&0&0&0
 \end{pmatrix}.
$$
Then $Az=z$, the eigenvalues are $1,1/2,-1/2,-1/2$, and $v(0)^T z>0$. Normalize $q=z/(v(0)^Tz)$. The first two tests in (11) are equalities with $(B_j,H_j)=(1/9,1/3),(1/3,2/3)$. But for rank at most 3 the first high row must be nonzero since $z_3\ne0$, leaving no second mark. The rectangle through the two high rows would require $H_0\ge2/3$, impossible. Thus the **same polynomial** is allowed at rank four and excluded at ranks one through three. This is not an assertion of optimality for that polynomial.

As a separate check, at rank one (3) forces the eigenvector to be supported in $0,\ldots,\lfloor n/2\rfloor$ since $A=zz^T$. Conversely every visible vector so supported is allowed. Thus $M_{n,1}=W_{\lfloor n/2\rfloor}$ by section 3.

**One-packet check.** Let $u$ be 1 to $x=1$, linear down to 0 at $x=2$, and zero thereafter. Then $\int u^2=4/3$ and on $(1,2)$ we have $\Phi(B(x),B_*)=1-1/x$. The continuum value of this trial function is $4/3+\int_1^2 x^{-3}dx=41/24$. But (15) with this single packet gives $4/3+1/2=11/6$. For integer $L\ge4$ with $n=L^3$, use $\alpha_{n-j}=1/L$ for $L\le j<2L$, a low alternating run of $\lfloor\sqrt L\rfloor$ partial sums ending at $L-1$, and set its mass to twice the high mass. A rank-two realization in the two packet directions has diagonal $(1/2,0)$ and off-diagonal $1/\sqrt2$. The script packet.py evaluates these trial losses. Neither trial value is claimed optimal.

**Why (1).** In sections 5–6 the high part of the loss comes from the last $O(L)$ indices in a trial profile, each carrying cost on the scale $1/\sqrt n$. A rank budget of $2\lfloor L\rfloor$ allows $\lfloor L\rfloor$ independent high rows. It is natural to test the price of reducing rank on the scale of one such index. This is a motivation, not an error estimate. To settle (1) one has to compare two discrete optima to relative precision $1/L$ in their scaled losses. The fixed-partition proof uses low packets of growing width to approach equality in (14); simply using it with order $L$ packets fails because those packets overlap. Conversely the finite-step obstruction in section 7 need not be uniform when the number of jumps diverges.

## References

1. S. Beck, B. Bazak, N. Barnea. [Removing the Wigner bound in non-perturbative effective field theory](https://doi.org/10.1016/j.physletb.2020.135485). Physics Letters B 806, 135485 (2020). [Published PDF](https://inspirehep.net/files/f3611498da257104ed4f943c1c08f1f2) and [preprint](https://arxiv.org/abs/1907.11886v1), especially Sec. II, Table 1 and Eqs. (29)–(30). We distinguish the coefficient at fixed scattering length from the additional matching in Sec. IV.
2. S. K. Bogner, R. J. Furnstahl, S. Ramanan, A. Schwenk. [Convergence of the Born Series with Low-Momentum Interactions](https://arxiv.org/abs/nucl-th/0602060v2), Secs. 2–3, especially Eqs. (6), (10) and the rank discussion around Eqs. (11)–(14). We impose a specific zero-energy spectral restriction and optimize the potential itself.
3. S. R. Beane, R. C. Farrell. [Causality and dimensionality in geometric scattering](https://arxiv.org/abs/2112.02733v2), discussion following Eq. (4.5). The coordinate range inequality and a regulator-specific contact bound are distinct.
4. L. Contessi, M. Schäfer, U. van Kolck. [Improved action for contact effective field theory](https://arxiv.org/abs/2310.15760v2), comparison with Ref. [43]. We are not using perturbative range insertions.
