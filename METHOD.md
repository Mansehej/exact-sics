# What the data mean and why the check is a proof

## 1. Weights and fiducials

Let $d>3$, let $m=d$ if $d$ is odd and $m=2d$ if $d$ is even, and put $\tau=-e^{\pi i/d}$ and $\omega=\tau^2=e^{2\pi i/d}$. Then $\tau$ is a primitive $m$-th root of unity. On $\mathbb C^d$ with basis $|0\rangle,\dots,|d-1\rangle$ let $X|j\rangle=|j+1\rangle$ and $Z|j\rangle=\omega^j|j\rangle$, and

$$D_v=\tau^{v_1v_2}X^{v_1}Z^{v_2}\qquad(v\in\mathbb Z^2).$$

With $\langle v,w\rangle=v_2w_1-v_1w_2$ we have

$$D_vD_w=\tau^{\langle v,w\rangle}D_{v+w},\qquad D_v^\dagger=D_{-v},\qquad D_{v+dw}=(-1)^{(d+1)\langle v,w\rangle}D_v .$$

So $D_v$ depends only on $v$ modulo $m$, and only up to a sign on $v$ modulo $d$. The $d^2$ operators with $v$ modulo $d$ are orthogonal: $\operatorname{tr}(D_vD_w^\dagger)$ is $d$ if $v\equiv w$ and $0$ if not.

A unit vector $\psi$ is a *SIC fiducial* if $|\langle\psi|D_v\psi\rangle|^2=1/(d+1)$ for all $v\not\equiv0$ modulo $d$. The lines through the $d^2$ vectors $D_v\psi$ are then equiangular and form a SIC.

**Lemma 1.** Let $W_v$, for $v\in(\mathbb Z/m)^2$, be complex numbers that change sign in the same way as $D_v$ when $v$ changes by a multiple of $d$, with $W_0=d+1$. Let $M=\sum_vW_vD_v^\dagger$, where $v$ runs over representatives modulo $d$. Suppose that

1. $W_{-v}=\overline{W_v}$ for all $v$,
2. $W_vW_{-v}=d+1$ for all $v\not\equiv0$ modulo $d$,
3. $M^2=d(d+1)M$.

Then $M/(d(d+1))=|\psi\rangle\langle\psi|$ for a unit vector $\psi$, and $\psi$ is a SIC fiducial with $\langle\psi|D_v\psi\rangle=W_v/(d+1)$.

*Proof.* Put $P=M/(d(d+1))$. By (1) it is Hermitian and by (3) it is a projector. Its trace is $W_0\cdot d/(d(d+1))=1$, so it has rank one. By orthogonality $\operatorname{tr}(PD_v)=W_v/(d+1)$, and by (1) and (2) its squared modulus is $W_vW_{-v}/(d+1)^2=1/(d+1)$. ∎

The first column of $M$ gives the vector: $\psi=M|0\rangle/\sqrt{d(d+1)M_{00}}$ if $M_{00}\ne0$.

## 2. How a data file defines the weights

**Base field.** $H=\mathbb Q[t]/(f)$ with $f$ monic, irreducible and integral. `basis` lists elements of $H$ whose integer combinations form a ring $\Lambda$ that contains 1. A ring that is finitely generated as a group consists of algebraic integers. Every coefficient in the file is a list of integers, the coordinates of an element of $\Lambda$. `root` selects a real root of $f$, and so an embedding of $H$ in $\mathbb R$, the *reference embedding*.

**Periods.** For each axis $i$ there are a monic polynomial $P_i$ of degree $n_i$ and a polynomial $S_i$ over $\Lambda$. The roots of $P_i$ form one cycle

$$r_{i,j+1}=S_i(r_{i,j})/P_i'(r_{i,j})\qquad(j\in\mathbb Z/n_i),$$

and `root` selects $r_{i,0}$.

**Labels.** Each axis also has a matrix $g_i\in GL_2(\mathbb Z/m)$, and there is a matrix $F$ (`symmetry`) of determinant 1, with $F^3=1$ in the files here. All of them commute. For $j=(j_1,j_2,\dots)$ write $g^j=\prod_ig_i^{j_i}$. The matrix $g_i^{n_i}$ is $F^k$ or $(1+d)F^k$ for some $k$; the scalar $1+d$ with $d$ even does not change any $D_v$.

**Weights.** Each entry of `orbits` has a label $b$, a set $A$ of axes, all different, and a polynomial $T$ over $\Lambda$ in the variables $x_i$, $i\in A$, of degree less than $n_i$ in $x_i$. It defines

$$W_{F^kg^jb}=\frac{T(r_{i,j_i}:i\in A)}{\prod_{i\in A}P_i'(r_{i,j_i})}\qquad\text{for all }k\text{ and }j. \tag{1}$$

If $i\notin A$ then $D_{g_ib}=D_{F^kb}$ for some $k$. The labels that arise from all orbits cover each nonzero class modulo $d$; if a label arises more than once, the values have to agree. Weights on which the Galois group acts by the matrices $g_i$ can be written as in (1) by Lagrange interpolation. If they are algebraic integers, then so are the coefficients of $T$.

**Root of unity.** `cyclotomic` is a table of the same kind. Its value $y_j$ is $2\operatorname{Re}\tau^{\det g^j}$.

In the reference embedding these data are the exact numbers $W_v$, hence an exact vector $\psi$. `fiducial.py` evaluates it.

## 3. The principle of the proof

**Lemma 2.** An algebraic integer all of whose conjugates have absolute value less than 1 is zero.

*Proof.* The product of its conjugates is an integer of absolute value less than 1. ∎

Let $L$ be the field generated over $H$ by all roots $r_{i,j}$, that is, by the $r_{i,0}$. Let $V$ be the product over $i$ of the Vandermonde products $\prod_{j<k}(r_{i,j}-r_{i,k})$, and let $\Delta=\pm V^2=\prod_i\prod_jP_i'(r_{i,j})$. Each $P_i'(r_{i,j})$ is, up to sign, the product of the differences that involve $r_{i,j}$, so it divides the $i$-th Vandermonde product in the ring of algebraic integers. The axes in $A$ are different, so by (1) $VW_v$ is an algebraic integer for each $v$. Therefore

- $\Delta\,(W-W')$, for two values that (1) gives to the same label,
- $\Delta\,(W_vW_{-v}-(d+1))$, and
- $\Delta R_v$, where $M^2-d(d+1)M=\sum_vR_vD_v^\dagger$, so $R_v=\sum_uW_uW_{u'}\tau^{\langle u,u'\rangle}-d(d+1)W_v$ with $u'=v-u$

are algebraic integers, in $L$ or in $L(\tau)$. In the last sum $u$ runs over representatives modulo $d$. A term does not change when $u$ is replaced by $u+dw$, so the choice of the representatives does not matter. We want to show that they vanish. By Lemma 2 it is enough to bound all of their conjugates.

## 4. All conjugates at once

Let $\sigma$ be an embedding of $H$ in $\mathbb C$. The program chooses any root of $\sigma P_i$ as $r^\sigma_{i,0}$, orders the others by the successor map, and computes $W^\sigma_v$ from (1) with these roots. It then makes the following checks.

**(a) Successor map.** For each root $r$ of $\sigma P_i$, the number $P_i'(r)^{n_i}P_i(S_i(r)/P_i'(r))$ is an algebraic integer in $H(r)$. All its conjugates are found by letting $\sigma$ and $r$ vary, and all are less than 1. Hence $S_i(r)/P_i'(r)$ is exactly a root of $P_i$, and the program checks that this map permutes the roots in a single cycle.

Let $\rho$ be any embedding of $L$ that extends $\sigma$. Then $\rho(r_{i,0})=r^\sigma_{i,s_i}$ for some $s_i$, and by (a) $\rho(r_{i,j})=r^\sigma_{i,j+s_i}$ for all $j$. By (1),

$$\rho(W_v)=W^\sigma_{g^sv}. \tag{2}$$

So every conjugate of a weight is one of the numbers that have been computed. Also $\rho(\Delta)=\Delta^\sigma$, which does not depend on $s$.

**(b) Labels.** All values that (1) assigns to the same label differ by less than $2^{-20}/|\Delta^\sigma|$ from the first of them. By (2) and the triangle inequality, Lemma 2 applies and they agree exactly. The rule (1) is then consistent.

**(c) Overlaps.** $|\Delta^\sigma|\,|W^\sigma_vW^\sigma_{-v}-(d+1)|<1$ for all $v\ne0$. By (2) this bounds all conjugates, so condition 2 of Lemma 1 holds exactly.

**(d) Root of unity.** Let $c_1,\dots,c_N$ be the numbers $2\cos(2\pi k/m)$ with $0<k\leq m/2$ and $\gcd(k,m)=1$. They are the roots of a monic integral polynomial. For every tuple $j$, let $Q$ be the product of the derivatives in the denominator of $y_j$. Then $Q^N\prod_k(y_j-c_k)$ is an algebraic integer, and the program checks that all its conjugates are less than 1. So $y_j$ is exactly one of the $c_k$ in each embedding, and intervals tell which one. The program finds an $h$, prime to $m$, with $y^\sigma_j=2\operatorname{Re}\tau^{h\det g^j}$ for all $j$, where $h$ depends on $\sigma$ and on the chosen starting roots. At the reference embedding $h=1$.

An axis that does not occur in the table of $y$ must have $\det g_i=\pm1$. Extend $\rho$ to $L(\tau)$. Since $\tau+\tau^{-1}=y_0$, we get $\rho(\tau)+\rho(\tau)^{-1}=y^\sigma_s$, so $\rho(\tau)=\tau^{\pm h\det g^s}$.

**(e) Projector.** Let $M^\sigma$ be the matrix that is obtained from $M$ by replacing $W_v$ with $W_v^\sigma$ and the root of unity $\tau$ with $\tau^h$. The program checks that each entry of $(M^\sigma)^2-d(d+1)M^\sigma$ has absolute value less than $1/|\Delta^\sigma|$. The coefficient $R^\sigma_v$ of $(D_v^\sigma)^\dagger$ in this matrix is $\frac1d$ times its trace against $D_v^\sigma$, which is a sum of $d$ entries times roots of unity. So $|\Delta^\sigma R^\sigma_v|<1$ for all $v$.

Now apply $\rho$ to $R_v$. By (2) and (d),

$$\rho(R_v)=\sum_uW^\sigma_{g^su}W^\sigma_{g^su'}\,\tau^{\pm h\det(g^s)\langle u,u'\rangle}-d(d+1)W^\sigma_{g^sv}.$$

Since $\det(g^s)\langle u,u'\rangle=\langle g^su,g^su'\rangle$, this is $R^\sigma_{g^sv}$ if the sign is $+$. If the sign is $-$, interchanging $u$ and $u'$ gives the same result. So all conjugates of $\Delta R_v$ are less than 1, and $R_v=0$. This is condition 3 of Lemma 1.

**(f) Reality.** The reference embedding is real, so complex conjugation permutes the roots of each $P_i$ and commutes with the successor map. It is a shift $r_{i,j}\mapsto r_{i,j+c_i}$, and $\overline{W_v}=W_{g^cv}$ by (1). The program finds $c$ and checks that $D_{g^cb}=D_{-F^kb}$ for some $k$, for each orbit label $b$. As all matrices commute, $\overline{W_v}=W_{-v}$ for all $v$. This is condition 1.

By Lemma 1 the data give an exact SIC. The proof uses no conjecture, no existence theorem and no numerical fiducial. It does rely on the correctness of Python, of python-flint and of the ball arithmetic in FLINT/Arb, which encloses every rounding error.

## 5. Where the numbers come from

The starting points were numerical fiducials of Scott ([arXiv:1703.03993](https://arxiv.org/abs/1703.03993)), refined to thousands of digits by Newton's method. It was expected from the work of Appleby, Flammia, McConnell, Yard, Kopp and others that the weights lie in an abelian extension of a small field $H$ and that the Galois group acts on them by matrices $g_i$. Sums of weights, or of their powers, over suitable orbits give the periods $r_{i,j}$; the coefficients of $P_i$, $S_i$ and $T$ are then recognized as elements of $H$ from their numerical values. This follows the approach of Appleby, Chien, Flammia and Waldron ([arXiv:1703.05981](https://arxiv.org/abs/1703.05981)). A mistake at this stage would do no harm, because the proof in Section 4 uses only the integers in the file.

## 6. File format

The entries of `base` and `root` are integers that may be written as decimal strings. All other numbers are plain JSON integers.

| Key | Content |
|---|---|
| `dimension` | $d$ |
| `base.polynomial` | coefficients of $f$, constant term first |
| `base.basis` | basis elements, each a list of at most $\deg f$ pairs `[numerator, denominator]`, for $1,t,t^2,\dots$ |
| `base.root`, `axes[i].root` | integers $[x,y]$: the root is the only one within $2^{-58}$ of $(x+iy)/2^{64}$ |
| `symmetry`, `axes[i].matrix` | $[a,b,c,e]$ for the matrix $\begin{pmatrix}a&b\\c&e\end{pmatrix}$, acting on column vectors |
| `axes[i].n`, `.P`, `.S` | $n_i$ and the coefficients of $P_i$ and $S_i$, constant term first |
| `orbits[k].base`, `.axes`, `.table` | $b$, $A$ as an increasing list, counting axes from 0, and the coefficients of $T$, the exponent of the last axis running fastest |
| `cyclotomic.axes`, `.table` | the same for $y$ |
