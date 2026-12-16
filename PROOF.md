# Optimal square-root rounding for almost-commuting two-local qubit Hamiltonians

Bo Chen · University of Hong Kong · Physics Commons PC-236

## 1. Statement and prior work

Write $H_{\rm sum}=\sum_{e=1}^m h_e$ and $H=H_{\rm sum}/m$, with $m>0$.
Each $h_e$ is a Hermitian contraction on a distinct set $S_e$ of at most two
qubits, extended by identity. Assume $\|[h_e,h_f]\|\le\delta$ for all pairs,
where all operator norms are spectral norms and $\delta\ge0$.

**Rounding theorem.** There are pairwise commuting Hermitian $g_e$ supported
within $S_e$, with $\|g_e\|\le\|h_e\|$, preserving positivity when present, such that

$$
\|h_e-g_e\|\le |S_e|\sqrt{3\delta},\qquad
\|H_{\rm sum}-G_{\rm sum}\|\le 2m\sqrt{3\delta},\qquad G_{\rm sum}=\sum_e g_e.
$$

The bound is independent of vertex degree. Even allowing arbitrary new edges,
the worst-case total error is at least $m\sqrt\delta/4$ for every even $m$
and $0<\delta\le 1/2$ (Section 4). Thus the exponent and linear dependence on
$m$ are optimal. For average energy, the sufficient NP promise gap is
$4\sqrt{3\delta}$ plus inverse-polynomial slack (Section 3).

**Prior work.** Faisal–Natarajan–Poremba (FNP), [*Rounding Almost Commuting
Hamiltonians*](https://arxiv.org/abs/2605.26096v4), arXiv:2605.26096v4,
November 30, 2026, Theorem 5.1, give a degree-independent rounding algorithm
with total error $200m\delta^{1/3}$ for $0\le\delta\le1$. Their Corollary 6.2
gives NP containment for relative gap at least $400\delta^{1/3}$ plus
inverse-polynomial slack. Section 1.5 explicitly proposes the square-root
improvement as open. Their Appendix A, Theorem A.1 and Corollary A.2, already
give the three-qubit Pauli obstruction and the $\sqrt\delta/2$ **termwise**
lower bound. We prove the proposed upper rate by pivoting on the second
strongest group, and derive a **total-sum** obstruction by testing two global
states. The comparison concerns error bounds, not FNP's running time.

## 2. A common axis at each shared qubit

We prove a slightly more general local statement. Partition the terms into
groups. Require only that terms from distinct groups overlap on at most one
qubit and obey the commutator bound. We obtain commutation **across** groups
and the same individual error estimate. Singleton groups give the theorem.
Repeated copies of a pair can instead be grouped, with no conclusion about
commutation inside that group.

Fix a qubit $v$. For an incident term $T$, write

$$
T=I\otimes B_0+\sum_{j=1}^3\sigma_j\otimes B_j,\qquad \sigma=(X,Y,Z).
$$

The coefficients are Hermitian by the Pauli expansion. Compress the other
sites against a unit vector $\psi$ and put $p_j=\langle\psi,B_j\psi\rangle$.
Define the strength at $v$ by

$$
q_v(T)=\max_\psi |p|=\max_{|u|=1}\left\|\sum_j u_j B_j\right\|.
$$

Indeed $|p|=\max_u|u\cdot p|$ over real unit vectors; interchange the compact
maxima and use the Hermitian variational formula. A one-site field has a
one-dimensional remainder. Erasing $v$ by averaging conjugation by $I,X,Y,Z$
retains only $I\otimes B_0$, at cost at most $\sum_j\|B_j\|\le3q_v(T)$.

Rank incident groups by their maximum incident strength, breaking ties in a
fixed order. Make **all** choices at **all** sites on the original terms.
Leave a site with fewer than two groups alone. Otherwise call the top two
groups $A,B$, with strengths $M\ge s$ respectively.

**Weak case.** If $s\le\sqrt{\delta/3}$, erase $v$ in every group except $A$.
Each affected term pays at most $3s\le\sqrt{3\delta}$. This includes $s=0$.

**Strong case.** Choose attaining terms and compressions in $A,B$ with
vectors $Mu,sw$ for unit $u,w$. Write $U=u\cdot\sigma$, $W=w\cdot\sigma$.
At this site apply the **second** group's dephasing
$D_w(T)=(T+WTW)/2$ to every incident term.

For any term $T$ outside $B$ incident at $v$, let $P$ be the pivot in $B$.
The isometry $V$ inserting its attaining vector on $S_P\setminus\{v\}$
intertwines $T$ with its restriction to the remaining sites, since $T$ acts
trivially on that remainder. Thus, suppressing identities,

$$
V^*[P,T]V=[\alpha I+sW,T],\qquad
\|T-D_w(T)\|=\tfrac12\|[T,W]W\|\le\frac{\delta}{2s}.
$$

The first pivot similarly gives $\|T-D_u(T)\|\le\delta/(2M)$ for every
incident $T$ in $B$. The two pivot remainders are disjoint, so compressing
both in their commutator gives $Ms[U,W]=2iMs(u\times w)\cdot\sigma$.
Consequently $2Ms|u\times w|\le\delta$.

**Why the second pivot works.** For $T$ in $B$,
$D_u(T)=I\otimes B_0+U\otimes C$ with $C=\sum_j u_j B_j$ and
$\|C\|\le q_v(T)\le s$. The map $\mathrm{Id}-D_w$ is contractive, being
half the difference of two isometries, and $D_w(U)=(u\cdot w)W$. Therefore

$$
\begin{aligned}
\|T-D_w(T)\| &\le \|(\mathrm{Id}-D_w)(T-D_u(T))\|
 +\|(\mathrm{Id}-D_w)D_u(T)\|\\
&\le \frac{\delta}{2M}+s|u\times w|
\le \frac{\delta}{M}\le\frac{\delta}{s}\le\sqrt{3\delta}.
\end{aligned}
$$

The angle cost multiplies $s$, not a unit norm or the largest strength.
No term needs a commutator estimate against a pivot in its own group.

**Assembly.** For each term compose its chosen site maps $F_1,\ldots,F_d$.
They commute on different sites and are averages of unitary conjugations.
They preserve the order bounds, contract the norm and introduce no sites.
In $\mathrm{Id}-F_1\cdots F_d=\sum_j F_1\cdots F_{j-1}(\mathrm{Id}-F_j)$
each summand on the original term costs at most $\sqrt{3\delta}$.
Summing proves the stated estimates. At a shared site either only one group
still acts nontrivially or all actions are diagonal in the same basis.
Distinct groups therefore commute. Scalars are unchanged.

## 3. NP containment at square-root relative gap

Return to singleton groups and set $G=G_{\rm sum}/m$. Fixing the common
diagonal labels decomposes $G$ into sectors. Within each sector the remaining
qubits of different terms are disjoint. Choose a minimizing sector and a
ground vector independently on each remaining support, adding singleton
states for fixed and unused qubits. The resulting ground vector $\phi$ of
$G$ is a product of blocks of size at most two. Hence

$$
\langle\phi,H\phi\rangle\le\lambda_{\min}(G)+\|H-G\|
\le\lambda_{\min}(H)+4\sqrt{3\delta}.
$$

For explicitly listed rational complex terms on $n\ge1$ active qubits, let
YES mean $\lambda_{\min}(H)\le a$ and NO mean $\lambda_{\min}(H)\ge b$.
Assume $b-a\ge4\sqrt{3\delta}+\xi$ with specified rational slack $\xi>0$
at least inverse polynomial in input size. For sum thresholds divide both
by $m$ first.

Guess a partition and nonzero rational complex block vectors of polynomial
bit length. Reject malformed witnesses. Each unit block vector can be
approximated after normalization to error $\eta<\xi/(8n)$ by rounding its
constantly many coordinates to error $O(\eta)$ with a sufficiently small
constant: normalization at most doubles the initial vector error. Telescoping
the product gives vector error at most $n\eta$, so the energy changes by at
most $2n\eta$ since $\|H\|\le1$. In YES the resulting energy is below
$b-3\xi/4$. Accept below $b-\xi/2$; every NO witness has energy at least $b$.
Compute each block density exactly as $zz^*/(z^*z)$ and trace out irrelevant
sites. Each original term needs at most two block marginals; rational sums
and products here have polynomial bit length. The verifier never computes a
pivot or searches for a minimizing sector.

## 4. A lower bound for the total sum

**FNP's termwise obstruction.** On a triple $(l,c,r)$ put $P=X_lX_c$,
$Q=Z_cZ_r$ and take $(I+tP)/2,(I+tQ)/2$ with $0<t\le1$. These positive
contractions have commutator norm $\delta=t^2/2$ since $PQ=-QP$.
For clarity, the FNP Appendix A argument in this normalization is as follows.
On a common unit eigenvector of two commuting Hermitian approximants, let
$p,q$ be the expectations of $P,Q$. Since $(pP+qQ)^2=(p^2+q^2)I$,
$p^2+q^2\le1$. The sum of squared operator errors dominates the sum of
variances on that vector, at least $t^2(2-p^2-q^2)/4\ge t^2/4$.
One error is at least $t/(2\sqrt2)=\sqrt\delta/2$. This alone cannot rule
out cancellation in the sum.

**Total-sum theorem.** Take $N$ disjoint such triples, $m=2N$. For **any**
finite sum $G_{\rm sum}$ of pairwise commuting Hermitian terms on at most two
of these qubits each, with unrestricted coefficients, multiplicities and edges,

$$
\boxed{\|H_{\rm sum}-G_{\rm sum}\|\ge m\sqrt\delta/4.}
$$

*Proof.* Write $D=H_{\rm sum}-G_{\rm sum}$ and $\tau=2^{-3N}\operatorname{Tr}$.
On one triple extract the two real vectors

$$
a_j=\tau(G_{\rm sum} X_l\sigma_{c,j}),\qquad
b_j=\tau(G_{\rm sum}\sigma_{c,j} Z_r).
$$

By Pauli orthogonality only terms supported on the respective pairs can
contribute. Sum the comparison terms with exact support $\{l,c\}$ into $A$
and those with exact support $\{c,r\}$ into $B$. They commute by hypothesis.
In the endpoint Pauli expansions the $X_l$ coefficient of $A$ is
$\alpha I+a\cdot\sigma_c$ and the $Z_r$ coefficient of $B$ is
$\beta I+b\cdot\sigma_c$. The $X_l Z_r$ coefficient of $[A,B]$ is thus
$2i(a\times b)\cdot\sigma_c=0$. In particular both vectors lie on a common
line with unit direction $w$, choosing any such line in the zero cases.

The corresponding vectors for $D$ are $d_X=(t/2)e_X-a$ and $d_Z=(t/2)e_Z-b$.
Projection perpendicular to the line gives

$$
|d_X|^2+|d_Z|^2\ge(t^2/4)(2-w_X^2-w_Z^2)\ge t^2/4.
$$

Choose the larger vector $d$ and form $R_i$ on this triple using the
corresponding endpoint Pauli, $(d/|d|)\cdot\sigma_c$ at the center and
identity at the unused endpoint. Then $\tau(DR_i)=|d|\ge t/(2\sqrt2)$.
The sign is fixed by the error, independently on each triple $i$.

Each $R_i$ is a traceless Hermitian involution with two traceless factors.
Thus $(I\pm R_i)/8$ are density matrices with all one-site marginals $I/2$.
Form $\rho_\pm=\bigotimes_i (I\pm R_i)/8$, using the same sign throughout.
An edge between triples sees $I/4$ in both states, so even added cross edges
cancel in the expectation difference. Equivalently every product of two or
more distinct $R_i$ has at least four traceless sites and pairs to zero with
the two-local $D$. Expanding the densities therefore gives

$$
\|D\|\ge\tfrac12|\operatorname{Tr}((\rho_+-\rho_-)D)|
=\sum_i\tau(DR_i)\ge\frac{Nt}{2\sqrt2}=\frac{m\sqrt\delta}{4}.
$$

This proves the claim. Locality is essential: a single unrestricted term
could equal the target sum. The result fixes the optimal rounding exponent,
not the optimal complexity threshold. It does not settle the unrestricted
constant-gap Quantum PCP conjecture.
