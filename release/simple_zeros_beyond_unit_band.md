# More than 67.388236% of the Nontrivial Zeros of the Riemann Zeta Function Are Simple and Lie on the Critical Line

**An Unconditional Bound via Spectral Analysis Beyond the Unit Band: A bounded inertia count, a common contraction and a four-variable divisor calculation**

**Yi Liu** ([ORCID: 0009-0009-7249-8489](https://orcid.org/0009-0009-7249-8489))  
[shanghaiafei61@gmail.com](mailto:shanghaiafei61@gmail.com)  
Preprint v1.1.0 · December 2026 (v1.0.0 posted December 15, 2026; DOI `10.5281/zenodo.25219261`)

## Abstract

We prove **unconditionally** that more than $67.388236\%$ of the nontrivial zeros of the Riemann zeta function are simple and lie on the critical line $\Re s=1/2$, where the denominator $N(T)$ counts all nontrivial zeros with multiplicity. Using the same bounded-inertia spectral inequality beyond the unit band $[-1,1]$, **Theorem A** establishes $\kappa_s>67.302037\%$ with a short mollifier of length at most $T^{0.499}$ (requiring no long-mollifier dispersion theorem), and **Theorem B** establishes $\kappa_s>67.388236\%$ using the shifted twisted second moment of Pratt and Robles at length at most $T^{0.570}$. On the same unconditional convention, Theorem B improves upon the unit-band bound $>67.25007\%$ of Alpöge–Furman [AF] and the beyond-unit-band bound $1669159/2478195\approx 67.35382\%$ of Knausgård [K, Theorem 1.3]. We bound the contribution of two opposite corners of a self-adjoint operator by a function of their singular values; a smooth-cutoff divisor identity, a weighted common contraction, and equal-ratio grouping reduce the estimates to integrals involving four divisor variables with atomic mass at the inner join. Neither bound assumes the Riemann hypothesis, the GUE conjecture, or a prime-pair conjecture. A zero-dependency Python script verifies all finite inequalities in Section 6 in about one second using exact integer and rational arithmetic only. *Version & AI disclosure:* v1.1.0 updates only the title, abstract, and bibliographic metadata of v1.0.0 (December 15, 2026; DOI `10.5281/zenodo.25219262`); all proofs (Sections 1–6 and Appendix) and verification code are unchanged. AI language models assisted with computation, verification, and drafting under the sole authorship and responsibility of the human author. **MSC 2020:** 11M06, 11M26.

## 1. Statements and scope

Let $N(T)$ count the nontrivial zeros of the Riemann zeta-function with $0<\Im\rho\le T$, with multiplicities. Let $N_s(T)$ count those on $\Re s=1/2$ of multiplicity **one**. Put $\kappa_s=\liminf_{T\to\infty}N_s(T)/N(T)$. Both bounds follow from the same operator inequality.

**Theorem A (short mollifier).** With a mollifier of length at most $T^{0.499}$ the argument gives
$$
 \kappa_s>0.67302037.
$$
The mean value calculation in this case uses the functional equation and separated frequencies. It needs no long mollifier dispersion theorem.

**Theorem B (longer mollifier).** Using the shifted twisted second moment of Pratt and Robles [PR, Theorem 1.2] at length at most $T^{0.570}$, the argument gives
$$
 \kappa_s>0.67388236.
$$

The comparison value in [K, Theorem 1.3] is $1669159/2478195=0.67353820018\ldots$ for the same numerator and denominator. Neither argument assumes a hypothesis on the zeros, prime pairs or random matrices. Section 6 separates the exact arithmetic checks from the analytic arguments in Sections 2–5.

We start from a self-adjoint sum over the **complex** ordinates of all zeros. Removing two opposite squares leaves differences of size at most one. On the removed square we retain a bounded cost per singular value. A divisor identity factors most of the square through one auxiliary real variable. Collecting equal ratios in the short factor forces two independent common divisors in a square. The regularity of the sieve at its inner join is essential. Finally a single contraction tests all products simultaneously.

We use the prime number theorem, the Riemann--von Mangoldt formula, the Guinand--Weil explicit formula, Stirling's formula, Plancherel, elementary trace ideal inequalities and the classical mean value inequality for Dirichlet polynomials. The auxiliary pairing at the end is independent of both theorems.

## 2. Counting and the part inside the unit band

### 2.1. Height window and inertia

Write $L=\log T$, $x_n=(\log n)/L$, $N_*=TL/(2\pi)$, $J=(T,2T]$, $N=N(2T)-N(T)\sim N_*$ and $s_J=N_s(2T)-N_s(T)$. Let $h$ be the convolution of $\mathbf1_J$ with the probability Gaussian of standard deviation $T/L^2$. For real $t$, $0\le h(t)\le1$ and $\int h(t)^jdt\sim T$ for every fixed positive integer $j$. Use
$$
 \mathcal F f(u)=\frac L{2\pi}\int_{\mathbb R}f(t)e^{iLut}dt,\qquad
 N_*^{-1}\|\mathcal F f\|_2^2=T^{-1}\|f\|_2^2.
$$
Products transform to ordinary convolutions. For fixed $j$ the transform of $h^j$ is rapidly negligible outside $|u|\le L^2/T$ in any fixed polynomially weighted supremum and integral norm. Indeed the transform of $h$ contains $\exp(-T^2u^2/(2L^2))$, and one convolves $j$ times. The Gaussian bounds also control exponentially many positive-integer frequencies grouped in intervals of $\log n$.

Put $A_0=1+\ell$, $a=A_0/2$, $m=(1-\ell)/2$. Split $I=[-a,a]$ into $I_M=[-m,m]$ and two end intervals $I_L,I_R$ of length $\ell$. Take an even, nonnegative bounded weight $g$ of bounded variation, normalized to mass one and constant $\alpha_0$ on the ends. With $z_\rho=(\rho-1/2)/i$ and $m_\rho$ the multiplicity at a distinct zero, put
$$
 Z(Lu)=\sum_\rho m_\rho h(z_\rho)^2e^{iLuz_\rho},\qquad
 A(u,v)=\sqrt{g(u)g(v)}Z(L(u-v)).
$$
The window on the zeros is $h^2$ throughout. For $v_\rho(u)=\sqrt{g(u)}e^{iLuz_\rho}$ an unweighted summand is $|v_\rho\rangle\langle v_{1-\bar\rho}|$ of trace one. Pairing the mirror zeros makes $A$ self-adjoint. The sum converges in trace norm. Each vector norm is bounded by $T^{a/2}$, and the Gaussian in the strip $|\Im z|\le1/2$ gives superpolynomial decay outside $[T-T/L,2T+T/L]$ after summation. Both boundary layers contain $o(N)$ zeros by Riemann--von Mangoldt. On the interior $h(z)^2=1+o(1)$ uniformly, so $\operatorname{Tr}A=N+o(N)$.

Set $k(t)=\max(0,\min(4t,2t+1,4))$. If $A=S+R$ with $S\ge0$, the positive eigenvalue counts above any $u>0$ satisfy $n_+(A-uI)\le n_+(S-uI)+n_+(R)$. Integrating against $dk$ gives
$$
 \operatorname{Tr}k(A)\le 2\operatorname{Tr}S+\operatorname{rank}S+4n_+(R).
$$
Apply this first to the finite height truncation. Take $S$ from the simple zeros on the line. Its trace and rank are each at most $s_J+o(N)$. Each multiple zero on the line supplies at most one positive direction. Each off-line mirror pair supplies at most one, since the two-by-two coefficient matrix has eigenvalues of opposite sign. Thus $2n_+(R)\le N-s_J+o(N)$. A trace class perturbation changes the trace of $k$ by at most four times its trace norm, by eigenvalue variation. Hence
$$
 \operatorname{Tr}k(A)\le 2N+s_J+o(N). \tag{1}
$$

### 2.2. The two opposite corners

Let $X=A_{RL}$. Let $H_0$ be obtained by zeroing $X$ and $X^*$. Write $\|\cdot\|_2,\|\cdot\|_1$ for Hilbert--Schmidt and trace norms of operators. Define
$$
 \mathcal C(X)=\sum_j\min\{4,\,2\sigma_j(X)^2-2(\sigma_j(X)-1)_+^2\}.
$$
Then
$$
 \operatorname{Tr} k(A)\ge 4\operatorname{Tr}A-\|H_0\|_2^2-\mathcal C(X). \tag{2}
$$
In fact $k(t)\ge4t-t^2+(|t-1|-1)_+^2$. The trace of the last term is the squared Hilbert--Schmidt distance of $A-I$ to its spectral clipping to $[-1,1]$. The two opposite blocks of the clipping are contractions. Testing on singular vector pairs shows that the squared distance is at least $2\sum_j(\sigma_j(X)-1)_+^2$. This proves the uncapped version. Delete all $r$ singular values greater than $3/2$ from $X$ and their adjoints from $X^*$. The change has positive and negative inertia $r$ each. By the same counting integral the cost of deletion is at most $4r$ in either direction, while $H_0$ and the trace stay fixed. This gives (2).

The uncapped cost also has the useful representation
$$
 \mathcal C(X)\le\sup_{\|Z_0\|_{\rm op}\le1,\ Z_0\in\mathcal S_2}
 \{4\Re\langle X,Z_0\rangle-2\|Z_0\|_2^2\}. \tag{3}
$$
Here $\mathcal S_2$ denotes Hilbert--Schmidt operators and the pairing is $\operatorname{Tr}(XZ_0^*)$. In the singular bases the maximizer has singular values $\min(\sigma_j,1)$. A trace error $E$ costs at most $4\|E\|_1$ in (3).

### 2.3. Evaluation of the complement

Let $S_0$ be the complement of the two squares in $I^2$. Define
$$
 W_0(w)=\int_{(v+w,v)\in S_0}g(v+w)g(v)\,dv,\qquad
 D_{\rm out}=\int g^2+\iint_{S_0}|u-v|g(u)g(v)\,du\,dv .
$$
$W_0$ is a sum of seven correlations of bounded functions of bounded variation extended by zero. The inequality $\|f(\cdot+h)-f\|_1\le |h|\operatorname{Var}f$ proves Lipschitz continuity. The maximum remaining distance is $a+m=1$, with zero overlap at equality. Therefore $W_0(\pm1)=0$ even with jumps. For smooth joins use ramps inside $I_M$ only, with uniformly bounded variation, and renormalize. Both integrals converge by dominated convergence.

We claim
$$
 N_*^{-1}\|H_0\|_2^2=N_*^{-1}\int W_0(w)|Z(Lw)|^2dw\ \longrightarrow\ D_{\rm out}. \tag{4}
$$
In our convention the explicit formula gives a gamma term $\mathcal F(h^2\Omega/L)$ with $\Omega(t)=\Re(\Gamma'/\Gamma)(1/4+it/2)-\log\pi$, negligible pole terms and
$$
 -\sum_{n\ge2}\frac{\Lambda(n)}{L\sqrt n}
    \{\mathcal F(h^2)(w-x_n)+\mathcal F(h^2)(w+x_n)\}.
$$
The pole terms include $h(\pm i/2)^2$. Stirling and Plancherel give the gamma term unit limiting normalized squared mass at zero. Away from zero by a fixed distance repeated integration by parts gives arbitrary power saving, since each differentiation costs at most $O(L^2/T)$ on the main window. On $|w|\le1$, integers $n>2T$ give a rapidly decreasing tail. For $n\le T^{1-\nu}$ with $\nu>0$ fixed, the peaks are separated by $\gg T^{-1+\nu}/L$ and the two signs are disjoint. Freezing $W_0$ at each center gives the prime number theorem measure $|w|dw$ as $\nu\downarrow0$, since $\sum_{n\le T^u}\Lambda(n)^2/(nL^2)\to u^2/2$. The omitted range through $2T$ has normalized squared mass $O(\nu)+o(1)$ by the Dirichlet polynomial mean value inequality on intervals of length $T$, summed with the Gaussian tails. Cauchy handles all cross terms. This proves (4). On the right-left square the gamma, pole and reflected terms are negligible in Hilbert--Schmidt norm to every fixed power. Combining (1)--(4) gives
$$
 \liminf_T s_J/N\ \ge\ 2-D_{\rm out}-\limsup_T \mathcal C(X)/N_* . \tag{5}
$$
This uses $N/N_*\to1$ once a finite cost bound has been supplied. The two signs are already included in (4) and the two opposite squares are already included in (2).


## 3. The arithmetic square and its frequency measures

### 3.1. Coefficients and order of limits

Fix $\eta_0\in C_c^\infty([0,\infty))$ equal to one on $[0,1]$ and zero on $[2,\infty)$. For $s=1/2+it$ write
$$
 D_0(s)=\sum_{j\ge1}\eta_0(j/T^2)j^{-s},\quad
 M_f(s)=\sum_d\mu(d)f(x_d)d^{-s},\quad
 g_f(n)=\sum_{d\mid n}\mu(d)f(x_d).
$$
The letter $D_0$ here denotes a Dirichlet polynomial. Use $C=0.499$ or $0.570$, $\beta=\min(C,1/2)$ and $\ell$ as in Section 6. Define $b=1$ up to $\ell$ and $b=0$ from $C$ onwards. In between set
$$
 b(x)=1-s_2r^2-s_3r^3-s_4r^4,\qquad r=(x-\ell)/(C-\ell).
$$
The parameters have $s_2+s_3+s_4=1$. Put $d=-b'$ and $D(u)=\int_0^u d(t)^2dt$ for $u\ge0$. In particular $D$ is constant after $C$. On $[0,C)$, $d$ is nonnegative and nondecreasing. The right derivative at $\ell$ of $b$ is zero.

Fix a small $\delta>0$. For the analytic calculations use $b_\epsilon$, obtained by moving the two joins to $\ell+2\epsilon,C-2\epsilon$ by affine rescaling of the middle polynomial and convolving with the probability density proportional to $(1-(x/\epsilon)^2)_+^{100}$. This gives a fixed piecewise polynomial of class at least $C^{80}$, equal to one up to $\ell+\epsilon$ and supported on the right below $C$. Smoothly extend to compact support on the negative side when inverting. The approximations converge in $H^1([0,C])$ and, for fixed $\delta$, in $H^2([0,\beta-\delta])$. The latter follows from bounded second derivatives there and convergence off the join. The terminal jump of $b'$ at $C$ is outside this interval. In calculations at fixed smoothing we suppress the subscript on $b,d,D$.

First take $T\to\infty$ with all auxiliary margins fixed. Then remove frequency margins, let any geometric ramp width tend to zero, let $\epsilon\downarrow0$ with $\delta$ fixed, and finally let $\delta\downarrow0$. Each estimate is for the same left side of (5). No rate uniform in the smoothing parameters is required.

Define $F=D_0M_b-1$, $G=\sum_{n\le T^2}(\Lambda(n)/L)n^{-s}$ and
$$
 Q=D_0 M_{xb}-\frac iL\partial_t(D_0 M_b).
$$
For $n\le T^2$ every factor $j\mid n$ has $\eta_0(j/T^2)=1$. The coefficients are therefore $F_n=g_b(n)-\mathbf1_{n=1}$ and
$Q_n=\sum_{d\mid n}\mu(d)b(x_d)(x_d-x_n)$. Thus, with $*$ denoting Dirichlet convolution,
$$
 Q_n+(F*G)_n=-\Lambda(n)/L. \tag{6}
$$
Indeed $\sum_{q\mid n/d}\Lambda(q)=\log(n/d)$. This includes every prime power and removes the coefficient at $m=1$ exactly.

Write $F_s,F_l$ for the short part $x_n\le\beta-\delta$ and the rest, and $G_s,G_l$ for the split at $1/2-\delta$. In right and reflected left coordinates $x,y\in(0,\ell)$ write
$$
 \mathsf X(B)(x,y)=\alpha_0\mathcal F(h^2 B)(A_0-x-y).
$$
By (6) the full square $X$ equals, up to a rapidly decreasing Hilbert--Schmidt error,
$$
 \mathsf X(Q)+\mathsf X(G_sF)+\mathsf X(F_sG_l)+\mathsf X(F_lG_l). \tag{7}
$$
All sums have polynomial length. Since $1+\ell<2$, terms beyond $T^2$ are separated from the square by a fixed frequency gap. Gaussian decay therefore makes (7) independent of the transition of $\eta_0$ up to the stated error. All finite certificate values are unchanged. The first product combines $G_sF_l$ and $G_sF_s$. For comparison, if both splits tend to $1/2$, the separate short-short square in the variable $z=1/2+t$ of Section 4 has the two local masses, apart from $\alpha_0$,
$$
 \int_0^{\ell-t}D(1/2-r)dr,\qquad
 \int_0^t(1/2-r)dr=t/2-t^2/2,\qquad 0<t<\ell.
$$
This follows by intersecting each frequency interval with $[0,1/2]$. In (7) this term is included once, even with unequal splits.

### 3.2. Frequency measure lemma

For real fixed $C^{80}$ splines $f$ supported on the right at $C$ and $j=1,2$ one has weak convergence
$$
 \frac{|\mathcal F(h^jD_0M_f)(\lambda)|^2}{N_*}d\lambda
 \longrightarrow f(0)^2\delta_0+
 \left(\int_0^C\mathbf1_{x<\lambda<x+1} f'(x)^2dx\right)d\lambda. \tag{8}
$$
The same formula holds by polarization for two splines. The atom of $D_0M_b$ disappears in $F$, since the single frequency at zero is separated by at least $\log 2/L$ from every other center.

Here are details of the moment argument. Use a fixed smooth compactly supported height weight $\phi(t/T)$ within $1/2<t/T<3$, and denote normalized integration by $T^{-1}\int\phi(t/T)\cdot\,dt$. Consider the mean of
$$
 (\zeta M_f)(1/2+it+z/(2L))\,(\zeta M_f)(1/2-it+z/(2L)).
$$
We require only fixed Taylor coefficients at $z=0$. With $q=z/L$, $a_d=\mu(d)f(x_d)$, the two main terms under the normalized integral are
$$
 \begin{aligned}
 &\zeta(1+q)\sum_{d,e} a_d a_e [d,e]^{-1-q},\\
 &(t/2\pi)^{-q}\zeta(1-q)
    \sum_{d,e}a_d a_e (d,e)^{-q}/[d,e].
 \end{aligned} \tag{9}
$$
Here $[d,e]$ and $(d,e)$ denote lcm and gcd. Their poles cancel. We justify the coefficient error $o(1)$ in each version.

**Longer version.** To extract the coefficient of degree $k$ replace each mollifier factor $e^{-zx_d/2}$ by its Taylor polynomial through degree $k+1$. The extra degree accounts for the simple poles if the main terms are taken separately. Subtracting the polynomial pieces of $x^if(x)$ successively from the right gives a finite linear combination on $x\ge0$ of $(v-x)_+^a$ with $0<v\le C$. Matching derivatives through order $80$ gives $a\ge81$ at every knot, including the right endpoint. With $N=T^v$,
$$
 \mu(d)(v-x_d)_+^a
 =v^a\mathbf1_{d\le N}\mu(d)P_1\!\left(\frac{\log(N/d)}{\log N}\right),
 \qquad P_1(u)=u^a .
$$
This has the form [PR, (1.6)] and in particular $P_1(0)=0$. Apply [PR, Theorem 1.2, last case, v3] by bilinearity. The other sequence has length $K\le T^C$ and satisfies $b_n\ll_\nu n^\nu$ for every $\nu>0$. Keep the powers of $z$ outside the moment so that both coefficient sequences are real. The shifts in [PR] are $\alpha_{\rm PR}=\beta_{\rm PR}=z/(2L)$, each of modulus $1/(16L)$ on $|z|=1/8$. Their sum $q$ has modulus $1/(8L)$. A fixed smooth partition and dilations reduce the height weight to smooth weights on $[1,2]$ with bounded derivatives. Replacing $T$ by a fixed multiple in the height scale preserves the shift bounds and $N,K\ll T^C$.

For any fixed $\nu>0$ the three error terms before normalization are bounded, up to a factor $O_\nu(T^\nu)$, by
$$
 \begin{gathered}
 N^{1/4}K^{1/2}(N^{3/4}+N^{1/2}K^{1/2}+K),\\
 T^{1/4}N^{7/8}K^{1/4},\qquad
 T^{1/2}N^{3/8}K^{1/4}(N+K)^{1/4}.
 \end{gathered}
$$
For $C=0.570$ the corresponding exponents are at most
$$
 7C/4=0.9975,\qquad 1/4+9C/8=0.89125,\qquad
 1/2+7C/8=0.99875.
$$
Take $0<\nu<0.00125$. Cauchy's coefficient formula on the fixed circle gives $o(1)$ after division by $T$. Restoring the exponentials in the main terms gives (9). In the first term the mollifier shifts supply $(de)^{-q/2}$ in addition to the zeta shifts. In the second the reflection multiplier adds $(de/(d,e)^2)^q$. This application uses only finitely many fixed polynomials.

**Short version.** We give the contour calculation to make the independence from [PR] explicit. Set $s_\pm=1/2+q/2\pm it$, $\gamma(s)=\pi^{-s/2}\Gamma(s/2)$ and
$$
 G_z(w)=e^{w^2}(1-4w^2/q^2),\qquad
 R_q(w,t)=\prod_\pm\frac{\gamma(s_\pm+w)}{\gamma(s_\pm)} .
$$
Integrate $G_z(w)R_q(w,t)\zeta(s_++w)\zeta(s_-+w)dw/(2\pi i w)$ on $\Re w=2$, move to $-2$, and apply the functional equation with $w\mapsto-w$. The residue at zero gives the product. The completed zeta poles at heights $\pm t$ are exponentially small by the Gaussian. The result is the original integral plus its version with $-q$ multiplied by $R_q(-q,t)=(t/2\pi)^{-q}(1+O(T^{-1}))$. In either integral expand the zeta factors with indices $i,j$. Stirling gives $R_q(w,t)\ll T^{\Re w}(1+|w|)^{O(1)}$ for $|\Im w|<T^{1/3}$ on fixed vertical lines used here. Each $t$ derivative saves $T^{-1}$, and the complementary Gaussian tail beats all powers. Moving right gives arbitrary saving for $ij>T^{1+\nu}$, with $\nu>0$ small. For the other pairs, when $di\ne ej$,
$$
 |\log(di/ej)|\gg (deij)^{-1/2}\gg T^{-1+c}
$$
for some $c>0$ since $2C+1+\nu<2$. Integrating by parts against $\phi$ gives arbitrary saving after summation (use $\Re w=1/L$ for the individual weights). On the diagonal $i=e k/(d,e)$, $j=d k/(d,e)$. Restore the full $k$ sum. The Mellin integrand, apart from the coefficient, gamma factor and $G_z(w)/w$, has factor
$$
 \frac{(de)^{-q/2}}{[d,e]}
 \left(\frac{de}{(d,e)^2}\right)^{\mp q/2-w}
 \zeta(1\pm q+2w).
$$
The first power comes from both mollifiers. Shift to $-1/4$. The zeros of $G_z$ remove the extra poles, and the residues at $w=0$ give (9). The normalized remainder is
$\ll L^{O(1)}(T^{2C-1})^{1/4}\sum_{d,e\le T^C}1/[d,e]=o(1)$, using gcd grouping. The $O(T^{-1})$ gamma approximation also costs $o(1)$. The circle and coefficient extraction are as above.

**Evaluation.** Extend the two weights to the left and invert in modes $e^{-ux},e^{-vx}$ with $\Re u=\Re v=1$. For the first sum the Euler factor is
$1-p^{-1-(u+z)/L}-p^{-1-(v+z)/L}+p^{-1-(u+v+z)/L}$. For the second, replace $u+z,v+z$ by $u,v$ in the two negative terms. Factoring off the three indicated zeta factors leaves local factors $1+O(p^{-2})$ tending individually to one. Uniformly for the fixed positive real parts occurring here,
$$
 |\zeta(1+w/L)|\ll L,\qquad |1/\zeta(1+w/L)|\ll (1+|w|)^2/L .
$$
Use Laurent expansion for $|w|\le cL$ with $c$ small, absolute convergence otherwise. This supplies integrable domination after inversion, also on the $z$ circle. The two limiting kernels in (9) are
$$
 \frac{(u+z)(v+z)}{z(u+v+z)},\qquad
 -\frac{e^{-z}uv}{z(u+v+z)}.
$$
The first equals $1+uv/[z(u+v+z)]$. Inverting gives, apart from $\int\phi$,
$$
 f(0)^2+\frac{1-e^{-z}}{z}\int_0^C e^{-zx}f'(x)^2dx . \tag{10}
$$

**Passage to frequencies.** Write $P=i\partial_t/L$. The $k$th negative $z$ derivative of the product mean at zero is the average of the pairings of $P^a(\zeta M_f)$ with $P^{k-a}(\zeta M_f)$ with weights $2^{-k}\binom ka$. Integration by parts makes all those pairings equal up to $o(1)$. Each differentiation of the height weight saves $1/T$, while every fixed differentiated product has normalized squared mean $\ll T^C L^{O_k(1)}$ by the classical second moment of zeta derivatives and the trivial mollifier bound. The latter zeta estimate also follows by truncating at a sufficiently large constant times $T$ and using the polynomial mean value theorem.

**Smooth truncation.** Put $Y=T^2$, $\chi=1-\eta_0$ and $s=\sigma+it$. Initially for $\sigma>1$, apply Poisson summation to $\chi(x/Y)x^{-s}$, extended by zero for $x\le0$, to represent $\zeta(s)-D_0(s)$. The zero mode continues meromorphically as
$$
 I_0(s)=\frac{Y^{1-s}}{s-1}\int_1^2 u^{1-s}\chi'(u)\,du .
$$
For each nonzero mode $m$, use a smooth dyadic partition at scales $X=2^jY$, $j\ge0$. On compact sets of $s$, repeated integration by parts against $e^{2\pi imx}$ gives locally normal convergence of the double sum, continuing the identity to $\sigma=1/2$. This avoids integrating a divergent zero mode on that line.

Uniformly for $T/2\le |t|\le3T$, integration by parts in $\log u$ gives arbitrary power saving for $I_0$ and all its fixed $t$-derivatives. For $x\ge Y$ the phase $2\pi mx-t\log x$ has derivative of modulus $\gg |m|$. After $r$ derivatives in $t$, rescaling $x=Xu$ and integrating by parts $A$ times bounds each piece by
$$
 O_{A,r}\!\left(X^{1/2}(1+\log X)^r (|m|X)^{-A}\right).
$$
Summing over $m\ne0$ and $j\ge0$ and choosing $A$ sufficiently large gives, for fixed $r\ge0$ and any $B>0$,
$$
 \partial_t^r\bigl(D_0(1/2+it)-\zeta(1/2+it)\bigr)=O_{B,r}(T^{-B}).
$$
Thus replacing $\zeta$ by $D_0$ costs $o(1)$ in the pairings above.

It follows for every fixed polynomial $p$ that the normalized mean of $|p(P)D_0 M_f|^2$ has the limit given by integrating $|p(\lambda)|^2$ against (8), times $\int\phi$, by (10). Squeeze the nonnegative mean with weight $h^{2j}$ between fixed smooth windows approaching $\mathbf1_{[1,2]}$ from within and without, using Gaussian tails outside and a factor $1-o(1)$ inside. Terms where $P$ falls on $h^j$ cost $o(1)$ by the same differentiated bounds. Plancherel and polarization now give all moments of (8). The largest frequency center is at most $2+C+(\log 2)/L$. Gaussian tails and the polynomial length localize the measures to any fixed neighborhood of $[0,2+C]$, so polynomial approximation proves (8).

On any fixed frequency range bounded strictly below one the peaks also separate directly. Consequently $\sum |F_n|^2\delta_{x_n}/n$ there tends to $D(u)du$, with no atom at zero. This applies at every fixed short split. On the square the measure of $Q$ is, by (8) and polarization,
$$
 \int_{\max(0,\lambda-1)}^C [b(x)+(x-\lambda)b'(x)]^2dx\,d\lambda.
$$
The derivative on the window is negligible as above. For independent uniform $x,y$ in $(0,\ell)$ the variable $\lambda-1=\ell-x-y$ has mean zero, second moment $\ell^2/6$ and positive-part mean $\ell/6$. The omitted portion of the plateau costs exactly this last mean. Thus $\|\mathsf X(Q)\|_2/\sqrt{N_*}\to q_0$ in ordered limits, where
$$
 q_0^2=\alpha_0^2\ell^2
 \left\{\frac{5\ell}{6}+\int_\ell^C
 \left[(b+(1-x)d)^2+\frac{\ell^2}{6}d^2\right]dx\right\}. \tag{11}
$$


## 4. Factorization and the shared contraction

### 4.1. Exact products and local norms

For a short polynomial $B_s$, a second polynomial $B'$ and $W=\omega^2>0$, use kernels
$$
 U(x,z)=\sqrt{\alpha_0}\,\mathcal F(hB_s)(z-x)\omega(z),\qquad
 V(z,y)=\sqrt{\alpha_0}\,\mathcal F(hB')(A_0-z-y)/\omega(z).
$$
Here $z\in\mathbb R$ and the other variables range over $(0,\ell)$. Extend the prescribed $W$ smoothly off the compact intervals of interest, bounded above and away from zero with bounded derivatives. Ordinary composition, with no conjugation in the integral, gives $UV=\mathsf X(B_sB')$ exactly.

Use $(B_s,B')=(G_s,F),(F_s,G_l)$ respectively. Denote the two gauges by $W_i$. Trim only the $z$ support of $V$ to the short support enlarged by $[0,\ell]$ and a further fixed margin on both sides. The omitted part of $U$ has rapidly decreasing Hilbert--Schmidt norm by the Gaussian. The full $V$ has at most polynomial growth in this norm, so this trimming costs $o(N_*)$ in trace norm. For the second channel $F_n=0$ when $x_n\le\ell+\epsilon$. Use a margin less than $\epsilon/2$. On the trimmed second support $A_0-z-y\le1-\epsilon/2$, so only separated prime peaks are used. In the first channel (8) includes the part above one. There the omitted lower interval in (8) lies inside the plateau. Thus the limiting normalized squared norms $\|V_i\|_2^2/N_*$ are bounded by
$$
 \begin{aligned}
 v_1&=\alpha_0\int_0^{1/2+\ell}\frac{1}{W_1(z)}
              \int_{1-z}^{1+\ell-z}D(u)du\,dz,\\
 v_2&=\alpha_0\int_\ell^{\beta+\ell}\frac{1}{W_2(z)}
              \int_{\max(1-z,1/2)}^{1+\ell-z}u\,du\,dz.
 \end{aligned} \tag{12}
$$
All formulas for limiting bounds below use the order of Section 3.1. A positive endpoint of a short sum carries no limiting atom. For long factors with a lower split below one, subtracting the short sum simply removes the density below the split. To see this, first stay a fixed distance from it, using peak localization, then shrink the intervening interval by (8) and the separated short measure. This also justifies sharp splits in (12).

For the last product of (7) integrate the rank-one trace norm in $z$, with $F_l$ on the left and $G_l$ on the right. The overlap is confined to $[\beta-\delta,1/2+\ell+\delta]$ up to fixed margins, whose exterior costs a rapidly decreasing trace norm as above. Both local frequencies are strictly below one. Put $w_0=1/2+\ell-\beta$. After the ordered limits, the two squared vector norms divided by $N_*$ are at most
$$
 \alpha_0 D(1/2+\ell)(z-\beta),\qquad
 \alpha_0(1/2+w_0)(1/2+\ell-z).
$$
The bounds follow by intersecting $[z-\ell,z]$ and $[1-z,1+\ell-z]$ with the long supports. Weak convergence to continuous distribution functions on these compact subintervals is uniform for interval masses. We may therefore integrate their square roots. The trace bound, divided by $N_*$, is
$$
 B_3=\frac{\pi}{8}\alpha_0 w_0^2\sqrt{D(1/2+\ell)(1/2+w_0)}. \tag{13}
$$

### 4.2. The actual diagonal

Let $c(n)$ be the real coefficients of the short polynomial, zero outside its support. Expand $UU^*=K_{\rm diag}+K_{\rm off}$ by separating exactly the terms with equal integer indices. For each diagonal term the translated convolution by $\mathcal F h$ has operator norm at most one by Plancherel. It can be restricted to $z\in[x_n-L^2/T,x_n+\ell+L^2/T]$ with rapidly decreasing error by the $L^1$ tail bound. Consequently
$$
 0\le K_{\rm diag}\le
 \left(\alpha_0\sum_n\frac{|c(n)|^2}n\max_{x_n\le z\le x_n+\ell}W(z)+o(1)\right)I .
$$
The guard width costs $O(L^2/T)$ times a bounded sum. The gauges used here decrease on the required intervals. In the limit we obtain the upper levels
$$
 \lambda_1=\alpha_0\int_0^{1/2}uW_1(u)du,\qquad
 \lambda_2=\alpha_0\int_0^\beta D(u)W_2(u)du. \tag{14}
$$
Only the operator inequality uses these scalars. We subtract the **full integer diagonal** in computing $K_{\rm off}$.

### 4.3. Two estimates from the same data

Suppose the limiting upper bounds for $\|K_{{\rm off},i}\|_2/\sqrt{N_*}$ are $K_i$, as proved below. First consider one product at finite height and any upper level $\lambda>0$ for its diagonal. Write $U=(UU^*)^{1/2}J$ by polar decomposition. Clip the square root at $\sqrt\lambda$ and denote its excess by $B$. In the eigenbasis of $UU^*$ each excess is at most the positive part of the corresponding diagonal entry of $K_{\rm off}$ divided by $2\sqrt\lambda$. Indeed for $t>\lambda$, $\sqrt t-\sqrt\lambda\le(t-\lambda)/(2\sqrt\lambda)$. Thus
$$
 \|B\|_2\le\|K_{\rm off}\|_2/(2\sqrt\lambda),\quad
 \|BJV\|_1\le\|B\|_2\|V\|_2,\quad
 \|UV-BJV\|_2\le\sqrt\lambda\|V\|_2 .
$$
Using (3), the resulting cost bound after division by $N_*$ is
$$
 2(q_0+\textstyle\sum_i\sqrt{\lambda_i v_i})^2+
 2\textstyle\sum_i K_i\sqrt{v_i/\lambda_i}+4B_3 . \tag{15}
$$
Upper levels may be enlarged beforehand. At limits, allow an arbitrarily small positive slack in each before letting the slack go to zero.

For a stronger bound keep the **same** $Z_0$ in (3). Set $r=\|Z_0\|_2/\sqrt{N_*}$. Cauchy gives
$$
 |\langle UV,Z_0\rangle|\le\|V\|_2\|U^*Z_0\|_2,\qquad
 \|U^*Z_0\|_2^2\le\lambda\|Z_0\|_2^2+\|K_{\rm off}\|_2\|Z_0Z_0^*\|_2 .
$$
Since $\|Z_0Z_0^*\|_2\le\|Z_0\|_2$, the limiting scalar majorant is $f_i(r)=\sqrt{v_i(\lambda_i r^2+K_i r)}$. It is concave on $r\ge0$ (the second derivative is $-v_i^2K_i^2/(4 f_i^3)$ for $r>0$). Its tangent at $r_*>0$ is $a_i r+b_i$ where
$$
 a_i=\frac{v_i(\lambda_i r_*+K_i/2)}{f_i(r_*)},\qquad
 b_i=\frac{v_iK_i r_*}{2 f_i(r_*)}.
$$
Use the tangent for the enlarged positive constants at finite height. Maximizing the resulting quadratic $4(q_0+\sum a_i)r-2r^2+4(B_3+\sum b_i)$ and using continuity as slack vanishes proves
$$
 \limsup_T\frac{\mathcal C(X)}{N_*}
 \le 2(q_0+\textstyle\sum_i a_i)^2+4(B_3+\textstyle\sum_i b_i). \tag{16}
$$
This procedure avoids exchanging a pointwise limit with a supremum. Rapid Hilbert--Schmidt errors can be added to $q_0$ before the maximization.


## 5. Equal ratios and the four-variable calculation

### 5.1. Removing the diagonal before grouping

Let $B$ be the short exponent, either $1/2-\delta$ or $\beta-\delta$. In the term indexed by $m,n$ of $UU^*$ freeze the weight at $x+x_m$. In Hilbert--Schmidt norm divided by $\sqrt{N_*}$ the cost per pair, before its coefficient, is $O(L^{O(1)}/T)$. Indeed on the first peak the displacement is at most $L^2/T$ up to rapid tails, $\|\mathcal F h\|_1\ll L^{O(1)}$, and $\|\mathcal F h\|_2\ll\sqrt{N_*}$. Apply Young's inequality in the other variable. The absolute coefficient sum is $\ll T^B L^{O(1)}$ by the divisor bound. The remaining convolution is $\mathcal F(h^2)(y-x+x_n-x_m)$.

Distinct reduced ratios $r/s$ have log frequencies separated by $\gg T^{-2B}/L$, since the cross products are integers at most $T^{2B}$. Only equal ratios survive squaring, because $2B<1$. With $u=x_r$, $v=x_s$, we obtain
$$
 \begin{aligned}
 \frac{\|K_{\rm off}\|_2^2}{\alpha_0^2N_*}
 ={}&\sum_{\substack{(r,s)=1\\r\ne s}}\frac1{rs}
 \int_{\substack{0<x<\ell\\0<x+u-v<\ell}}
 \left|\sum_{a\ge1}\frac{c(ar)c(as)}a W(x+u+x_a)\right|^2dx+o(1).
 \end{aligned} \tag{17}
$$
The short cuts are inside $c$. To justify the normalization with these moving endpoints, first retain the factor $T^{-1}\int h^4=1+O(L^{-2})$ on the right. The edge strip of width $O(L^2/T)$ costs $o(1)$ by a polylogarithmic absolute bound on the grouped square. Indeed dropping coprimality and using $\tau(ar)\le\tau(a)\tau(r)$ gives a product of four harmonic divisor-square sums. Distinct peaks have rapidly small cross terms even summed with polynomially many coefficients. The grouped square is bounded for each fixed smoothing by the calculations below, so the mass factor can then be removed. The same bound and the norm triangle inequality justify the earlier freezing after squaring.

For $G_s$ the powers $p^k$, $k\ge2$, may be discarded here. In a grouped square with two coefficient sequences $c_1,c_2$, dropping signs and using $m_1n_2=m_2n_1$ bounds the energy up to fixed factors by
$$
 \sum_j\frac1j\left(\sum_{ab=j}|c_1(a)c_2(b)|\right)^2
 \le\prod_{i=1}^2\left(\sum_n\frac{\tau(n)|c_i(n)|^2}{n}\right).
$$
For higher powers the factor is $O(L^{-2})$ by absolute summation, for the full prime-power coefficients it is bounded. For distinct primes $a=1$ only. Use the prime number theorem twice, $W(x+u)\le W(u)$ and $W(x+u)\le W(v)$ since $x+u=y+v$. Changing $v$ to $y=x+u-v$ and applying Cauchy to translated functions extended by zero gives
$$
 K_1=\alpha_0\ell\left(\int_0^{1/2}u^2W_1(u)^2du\right)^{1/2} . \tag{18}
$$
In (18) and below $K_i$ denotes an upper bound.

### 5.2. A four-variable measure with atoms

In (17) for $F_s$ expand the square with row divisors $a,c$ and columns $r,s$. There are four vertices $ar,as,cr,cs$ with weights $g_b$ and four edges indexed by the integers $a,c,r,s$. An edge joins the two vertices containing that integer. The harmonic weight is $1/(acrs)$. Only the columns have the coprimality condition $(r,s)=1$. Keep every common divisor in the two rows.

**Measure rule.** With fixed smooth profiles, each edge is either inactive, with exponent zero and integer exactly one, or active, with exponent $E>0$ and integration $dE\,dh$ over $0<h<E$. At a vertex of active degree $j$, insert
$$
 (-1)^j b^{(j)}\left(\sum_{\text{incident active edges}} h\right). \tag{19}
$$
All continuous external weights act on the exponents $E$. A vertex of degree zero is deleted from the admissible configurations for $F$, since its integer is one. Exclude the configuration with both columns inactive. Short cutoffs at positive sums of incident exponents are allowed.

**Proof.** Start with $g_b$ at each vertex and use four independent inverse Laplace representations with modes $e^{-z_i x}$, $\Re z_i=1$. On a mode the divisor sum is $\prod_{p\mid n}(1-p^{-z_i/L})$. Test the exponents by $\prod_e e^{-w_e E_e}$ with positive real parts. For an edge joining $i,j$, a prime occurring once and on that edge only contributes
$$
 p^{-1-w_e/L}(1-p^{-z_i/L})(1-p^{-z_j/L}).
$$
All other nonconstant local terms are $O(p^{-2})$ uniformly, including effects of column coprimality. Factor for this edge the zeta ratio
$$
 \frac{\zeta(1+w_e/L)\zeta(1+(w_e+z_i+z_j)/L)}
 {\zeta(1+(w_e+z_i)/L)\zeta(1+(w_e+z_j)/L)} .
$$
The residual Euler product tends to one by the summable bound and its primewise limit. The limiting edge factor is
$$
 1+\frac{z_i z_j}{w_e(w_e+z_i+z_j)}
 =1+z_i z_j\int_0^\infty e^{-w_e E}\int_0^E e^{-(z_i+z_j)h}dh\,dE .
$$
Inversion at each vertex gives (19). Fixing any subset of edge integers to one before the calculation simply omits their factors. Subtraction therefore identifies the atom with the exact integer one. In particular $r=s$ under coprimality means exactly $r=s=1$. Excluding vertices equal to one is also finite inclusion-exclusion. The product of all derivative signs is positive.

We give the convergence details because the original arithmetic measures can have signs. For fixed modes, first damp all edges by $e^{-E}$. The Euler product of absolute local weights is bounded by a polynomial in $M=2+\max |z_i|$, uniformly in $T$. For a single edge the logarithm is bounded, up to $O(1)$, by
$$
 \sum_p p^{-1-1/L}\min(4,M^2 x_p^2)\le 4\log M+O(1).
$$
For $x_p\le 1/M$ use partial summation of Chebyshev's estimate, for $1/M<x_p\le1$ use Mertens' estimate (start at 2 if needed), and above one use exponential damping. The terms of total prime exponent at least two have summable absolute bound. Thus the four-edge bound is $O(M^{16})$. The inverse transforms of the four splines absorb this bound. Convergence on smooth compact tests of $E$ follows by Fourier inversion after damping, and on continuous compact tests by uniform total variation there.

For a jump at $E_e+E_{e'}=B>0$ the absolute mass of a strip of width $\eta<B/4$ is $O_{B,b}(\eta+1/L)$. Indeed one edge in the sum has $E\ge B/4$. Multiply its weight by $4E/B$ and mark one prime via $E=\sum_{p^k\parallel n}kx_p$. Marked terms with total prime exponent at least two, including shared primes, cost $O(1/L)$ by $\sum_p(\log p)/p^2<\infty$ and the preceding product bound. For a single marked prime, hold the remaining integers fixed. Its exponent lies in an interval of length $O(\eta)$, and $\sum x_p/p\ll\eta+1/L$ there by partial summation. Dropping the coprimality exclusions in this absolute estimate only enlarges it. Integrate the mode bounds as before. This permits every required sharp cutoff. The $x$ integral over the moving overlap in (17) is continuous in the exponents. This proves the rule.

**Small reduced integers.** For clarity, for fixed coprime $r,s$ the inner row in (17) is $O_{r,s,b,W}(L^{-j})$ where $j=\mathbf1_{r>1}+\mathbf1_{s>1}$. To see this, invert the two profiles in modes as above. Every prime dividing $r$ forces the first vertex factor $1-p^{-z_1/L}$ even if it also divides $a$. For $r>1$ keep one such factor bounded by $|z_1|\log p/L$ and do likewise for $s$. At the finitely many primes dividing $rs$ the remaining geometric sums are bounded for fixed $r,s$. At all other primes the absolute harmonic sum over $a$ is bounded polynomially in the modes as in the preceding proof. Invert to obtain the claim. A fixed pair with one unit therefore costs $O(L^{-2})$ after squaring. A fixed pair with neither a unit costs $O(L^{-4})$. There is no uniform deduction of this size for the growing family $r,s\le T^\ell$. Its positive-exponent contribution in (20) is retained. For example with $u,v$ in $(\ell/3,\ell/2)$ the active-row integral is strictly positive on an open set, by choosing $t$ just above $\ell$ in the increasing part of $d$.

### 5.3. Bound with both columns active

Use $W=W_2$, temporarily $B=\beta-\delta$. For active columns of exponents $u,v$ write $0<h<u$, $0<k<v$, $R=B-\max(u,v)$, $w=x+u=y+v$. The two identical row integrals multiply to the square of
$$
 M_{u,v}(h,k;w)=W(w)d(h)d(k)+
 \int_0^R W(w+a)\int_0^a d'(h+t)d'(k+t)\,dt\,da . \tag{20}
$$
Here $a$ inside the integral is an exponent. The first term is the inactive row. The second includes the entire family of common divisors. In particular when both exponents are small, the first term vanishes on the plateau, but the second can survive.

For $0\le t\le B$ write
$$
 H(t)=\int_0^t(t-s)d'(s)^2ds,\qquad
 G_B(u)=W(u)D(u)+\int_u^B W(y)[H(y)-H(u)-H(y-u)]dy .
$$
Regard (20) as a scalar product of one scalar and a function on the triangle $0<t<a<R$, using the square roots of the weights. By Cauchy, its squared modulus integrated in $h,k$ is bounded by $G_B(u)G_B(v)$. In fact one squared norm integrated in $h$ is at most
$$
 W(u)D(u)+\int_0^{B-u} W(u+a)
        \int_0^u\int_0^a d'(h+t)^2dt\,dh\,da .
$$
The inner double integral is $H(u+a)-H(u)-H(a)$. We used $w\ge u,v$ and decreasing $W$. Now fix $x,y$ and put $v=u+x-y$. Cauchy on this translate bounds the remaining integral by $\int_0^B G_B(u)^2du$. Integration in $x,y$ contributes $\ell^2$.

### 5.4. Exactly one active column

Let the inactive column have exponent zero. Then $0<v<\ell$, $0<h<v$, $w=x=y+v\ge v$ and both rows must be active. Up to sign the row factor is
$$
 \int_0^{B-v}W(w+a)\int_0^a d(t)d'(t+h)dt\,da .
$$
For fixed $\delta$ and sufficiently small $\epsilon$, $d$ is nonnegative and nondecreasing on $[0,B]$. This follows by convolving an increasing function away from the terminal join. The inner integral is at most $d(a+h)^2/2$ by $d(t)\le d(t+h)$. Since $w\ge h$, the row is bounded in absolute value by $S_B=\frac12\int_0^B W(t)d(t)^2dt$. Both orientations together contribute at most $2S_B^2\int_0^\ell v(\ell-v)dv=\ell^3 S_B^2/3$. These terms are kept even though one reduced integer equals one.

For fixed $\delta$, convergence of the differentiated expressions follows from $H^2$ convergence in Section 3.1. Now take $\delta\downarrow0$ using the left-hand polynomial on $[0,\beta]$. There is no differentiation across the terminal jump in this limit. Write $G_\beta,S_\beta$ for the resulting expressions. We have proved
$$
 \boxed{K_2=\alpha_0\ell\sqrt{J_2},\qquad
 J_2=\int_0^\beta G_\beta(u)^2du+\ell S_\beta^2/3.} \tag{21}
$$
For the two profiles Section 6 certifies $J_2<\frac95\int_0^\beta W_2^2D^2$. The same constant works if the comparison integral is extended to $1/2$. The shorter endpoint for A is used in the operator itself.

### 5.5. Necessity of the inner join condition for this limit

Consider $b=1-\sum_{j=1}^4 p_j r^j$ with the old coefficients $(0.2641,0.5198,0.0196,0.1965)$ or $(0.1516,0.5108,-0.1775,0.5151)$, respectively. Take $W(z)=\exp(2(Az+B'z^2))$ with $(A,B')=(-5.1387,3.6432)$ or $(-5.9124,4.2373)$. Use the smoothing of Section 3.1, $0<\epsilon<\ell/100$ and short exponent $B=1/2-\delta$, $0<\delta<0.03$. Formula (20) is exact before any monotonicity estimate. In (17) restrict to
$$
 \begin{gathered}
 .101<u<.109,\quad |v-u|<\ell/16,\quad \ell/4<x<3\ell/4,\\
 \ell/4<h<\ell/2,\quad |k-h|<\epsilon/16.
 \end{gathered}
$$
The overlap constraints hold. Both descending pieces are concave by the discriminant test. Before convolution $d$ jumps up by at least $1/4$ at $\ell+2\epsilon$. In this region the terminal join is out of reach throughout the row, since $h+t,k+t<0.41$. Thus the derivative product has no negative part. Restrict further to $.05<a<.09$ and $|h+t-\ell-2\epsilon|<\epsilon/16$. The two smoothing densities are at least $1/(16\epsilon)$ by $(63/64)^{100}>1/8$. Each derivative is at least $1/(64\epsilon)$ there and $W(w+a)\ge1/32$ since $w+a<.21$. Consequently
$$
 M_{u,v}\ge \frac{1}{25\cdot32}\frac{\epsilon}{8}(64\epsilon)^{-2}
 =\frac{1}{26214400\,\epsilon}.
$$
The first region has volume $\ell^3\epsilon/64000$. Its contribution to the limit of (17) is at least $\ell^3/(64000\cdot26214400^2\epsilon)$ and all other configurations grouped by columns are squares. On $[0,1/2]$ we have $0<W\le1$, $0\le d_\epsilon\le6$ and $D_\epsilon\le18$. Thus at $\epsilon=\ell/10^{24}$ the ratio to $\ell^2\int_\ell^{1/2} W^2D_\epsilon^2$ exceeds
$$
 \frac{10^{24}}{162\cdot64000\cdot26214400^2}>100.
$$
The same lower bound diverges as $\epsilon\downarrow0$ with the numerator $10^{24}$ replaced by $\ell/\epsilon$. This disproves a fixed multiplier in this smoothing limit. It says nothing adverse about the counting lemma, finite experiments, or a different regularization with a separate proof.

## 6. Directed rational verification

The raw middle weight is $g_M(u)=\sum_{j=0}^3 c_j\cos(j\pi u/(2m))$ with $c_0=1$. The raw end value is $\alpha$. Let $M=\int_{-m}^m g_M$, $J_g=M+2\ell\alpha$, so $\alpha_0=\alpha/J_g$. Use $W_i(z)=\exp(2(A_i z+B_i z^2))$. Every decimal in the input table is exact.

| Input | A | B |
|:--|:--|:--|
| $\ell$ | 0.0053 | 0.0098 |
| $\alpha$ | 0.6154 | 0.6500 |
| $c_1,c_2,c_3$ | 0.3772, −0.0300, 0.0009 | 0.3727, −0.0293, 0.0006 |
| $C$ | 0.499 | 0.570 |
| $s_2,s_3,s_4$ | 1.54, −1.35, 0.81 | 1.26, −1.34, 1.08 |
| $A_1,B_1$ | −3, 2.9 | −3, 2.9 |
| $A_2,B_2$ | −6.4, 5.5 | −6.6, 5.5 |
| $r_*$ | 0.028 | 0.0365 |

The middle weight is positive by $\sum_{j>0}|c_j|<1$. On the descending interval $d'$ has numerator $2s_2+6s_3r+12s_4r^2$, positive by its discriminant. The gauge derivatives are negative up to $1/2+\ell$ and $\beta+\ell$ respectively.

For clarity, the middle-middle integral of $|u-v|$ against the raw weights is
$$
 mM^2-4m^3\int_0^1\left(t+\sum_{j=1}^3c_j\frac{\sin(j\pi t/2)}{j\pi/2}\right)^2dt.
$$
This follows by integrating twice the product of left and right cumulative masses. Add $2\alpha^2\ell^3/3$ for the same-end terms and $2\alpha\ell M$ for the two orders of middle-end terms, then the raw squared norm. Divide by $J_g^2$. Products of sines or cosines reduce to integer half-periods. The certificate uses $\pi=16\arctan(1/5)-4\arctan(1/239)$ with the next alternating remainder.

Write $W=e^{-p}$, where $0\le p<5$ on the integration range. Let $E_n(t)=\sum_{j=0}^n t^j/j!$. Use
$$
 E_{33}(-p)\le W\le E_{32}(-p),\qquad
 W^{-1}\le E_{32}(p)+2p^{33}/33!.
$$
Taylor's formula and a geometric tail give these bounds. The lower polynomial is positive, since $e^{-5}>1/243$ and $5^{33}/33!<1/243$. All uses of the upper polynomial have nonnegative kernels, in particular $H(y)-H(u)-H(y-u)$ is an integral of a square. Integrate the polynomials over rational pieces exactly. In (21) the split points are $\ell,\beta-\ell$. In (12) split when either inner endpoint crosses $C$ or $1/2$ as appropriate. For a rational $x\ge0$ set $a=\lfloor\sqrt{\lfloor10^{36}x\rfloor}\rfloor$. Use $[a,a+1]10^{-18}$ for the root. In (16) both the slope and the intercept have positive formulas. Enlarge $\lambda_i,v_i,K_i$ first, then round the denominators of those tangent formulas down. For (15) take the enlarged $\lambda_i$ themselves as the clipping levels squared.

The following entries are rounded up except the rows explicitly giving lower bounds. The last rows are computed before display rounding.

| Quantity | A | B |
|:--|--:|--:|
| $D_{\rm out}$ | 1.325031082354 | 1.322571183177 |
| $\alpha_0$ | 0.496332935307 | 0.525143514062 |
| $q_0$ | 0.003771333772 | 0.006910005847 |
| $\lambda_1$ | 0.018320261432 | 0.019383695465 |
| $\lambda_2$ | 0.006930946294 | 0.002796697257 |
| $v_1$ | 0.010888268495 | 0.020430980874 |
| $v_2$ | 0.013108457890 | 0.029828297216 |
| $K_1$ | 0.000143952055 | 0.000281626155 |
| $K_2$ | 0.000079637775 | 0.000063126879 |
| $B_3$ | 0.000009010763 | 0.000017565148 |
| $\ell S_\beta^2/3$ | 0.000009147526 | 0.000002876639 |
| $\int G_\beta^2$ | 0.000907369008 | 0.000147583159 |
| $\int_0^\beta W_2^2D^2$ lower | 0.000550450024 | 0.000084858613 |
| $J_2/\int_0^\beta W_2^2D^2$ | 1.665031323400 | 1.773064520821 |
| $\sum b_i$ | 0.000095144056 | 0.000203293749 |
| $\sum a_i$ | 0.023904698469 | 0.029579811099 |
| Cost (16) | 0.001948544794 | 0.003546449066 |
| Lower via (15) | 0.672987434756 | 0.673784031606 |
| Lower via (16) | 0.673020372852 | 0.673882367758 |

For example the exact rational lower endpoints for (5) and (16) are
$$
 \frac{336510186426398389403664213710102591}{500000000000000000000000000000000000},
 \qquad
 \frac{84235295969786888843313015946892319}{125000000000000000000000000000000000}.
$$
For every fixed positive slack the dyadic inequality therefore holds for every sufficiently large real $T$. Sum it on the successive half-open intervals $(X/2^{j+1},X/2^j]$ until the lower endpoint is less than that threshold. The omitted initial count is bounded independently of $X$. Divide by $N(X)$, let $X$ tend to infinity, and then let the slack decrease to zero. This proves the stated implications for $\kappa_s$.

**Reproduction.** From the extracted verification directory run **python3 verify.py** with assertions enabled. The rational implementation is in **cert_geo815g.py**. Its outputs certify the finite consequences of the estimates. An optional numerical implementation uses independent quadrature and plays no role in the inequalities.


## Appendix. A signed pairing for the short divisor factor

This appendix is independent of (5)--(21). We use a **different** width $l=3/25$. Put $A'=1+l$, take a smooth $b$ equal to one up to $l+\epsilon$ and vanishing from $0.57$ onwards, and take a smooth real test $f$ vanishing from $C_f<1/2$ onwards. For $\psi\in C_c^\infty(1,A')$ set
$$
 P_{\rm II}(t)=
 \sum_{1<m\le T^{1/2},\, T^{1/2}<q\le T^2}
 \frac{g_b(m)\Lambda(q)}{L(mq)^s},\qquad V_f=D_0M_f .
$$
The upper bound $T^2$ on $q$ just ensures a finite sum. Then
$$
 \begin{aligned}
 &\lim_T\frac1{N_*}\int\psi(\lambda)\mathcal F(hP_{\rm II})(\lambda)
       \overline{\mathcal F(hV_f)(\lambda)}\,d\lambda\\
 &=\int_1^{A'}\psi(\lambda)\int_{l}^{1/2}(1/2-x)b'(x)f'(x)\,dx\,d\lambda. 
 \end{aligned}\tag{22}
$$
The method uses Poisson summation, Siegel--Walfisz and the multiplicative large sieve. We give details including the hard upper edge on $m$.

### A.1. Reduction and the nonprincipal characters

On the support of the pairing, $x_m>l+\epsilon$, $x_q>1/2$ by a fixed margin and $x_q<1-\epsilon/2$ up to negligible tails. Insert smooth cutoffs $R(x_m),S(x_q)$ equal to one on the effective ranges, supported respectively inside $(l+\epsilon/2,1/2+\eta)$ and $(1/2-\eta,1-\epsilon/3)$, with $\eta<1/2-C_f$. Keep the hard upper cutoff on $m$. Write $H_0^t(v)=h(Tv)^2$ times a smooth cutoff supported in $(1/2,3)$ equal to one near $[1,2]$. The change is rapidly small. Freeze $\psi$ at $x_{mq}$. Only $|n-dk|\ll nT^{-1+\nu}$ with $n=mq$ matters, by the peak bounds. Here $\psi$ has compact support in $(1,1.12)$, so $k\le dk\ll T^{1.12}$ and $\eta_0(k/T^2)=1$ on the effective range of $V_f=D_0M_f$. The total absolute normalized weight of these pairs is $O(T^{l+\nu+o(1)})$ by divisor bounds. Replacing $\log(n/(dk))$ by $(n-dk)/n$ and the square-root denominator by $n$ costs $O(T^{l-1+3\nu+o(1)})$. The freezing error is smaller. Extend the $k$ sum to the whole integer lattice after linearization, using rapid decay of the Fourier transform of $H_0^t$, whose derivative bounds are powers of $L$. Poisson summation now gives, with $e(u)=e^{2\pi iu}$,
$$
 \frac{2\pi}{TL}\sum_d\frac{\mu(d)f(x_d)}d
 \sum_{r,m,q\ge1}g_b(m)R(x_m)S(x_q)\Lambda(q)
 \psi(x_{mq})H_0^t(2\pi rmq/(dT))e(-rmq/d)+o(1). \tag{23}
$$
Here and below $x_m\le1/2$. Higher prime powers cost $o(1)$ by summing $r\ll dT/(mq)$ and using $\sum_{q=p^j>T^{1/2-\eta},\,j\ge2}\Lambda(q)/q\ll T^{-c}$ for some $c>0$. Remaining primes are coprime to $d$.

Write $g_0=(m,d)$, $j=(r,d/g_0)$, $m=g_0m'$, $r=ja$, $d=g_0jQ_0$. Then $(am',Q_0)=1$. Since $d$ is squarefree, retain $(m',j)=1$. The principal character term is $c_d(rm)/\varphi(d)$ with $c_d$ the Ramanujan sum. For the others take dyadic sizes $Q_0\asymp Q$, $q\asymp P$, $m'\asymp M$, $a\asymp R_0$, and primitive conductor $F_0\asymp F$. Thus $R_0MP\asymp QT$. For $F\le L^B$ use Siegel--Walfisz in $q$, with arbitrarily large logarithmic saving after partial summation. For each modulus the number of such induced characters is polynomial in $L$ and the absolute weights after the $r$ sum are logarithmic powers.

For $F>L^B$ the Gauss sum is bounded by $\sqrt{F_0}$ since $Q_0$ is squarefree. Fix $g_0,j,Q_0/F_0$, retaining coprimalities with the inducing multiple in the coefficients. Resolve smooth weights in logarithmic coordinates on each dyadic box by Fourier inversion at an $L^{O(1)}$ cost, keeping the cutoff on $m$ in its own coefficient. Conditions on $F_0$ alone can be imposed in the conductor sum. Combine $am'$ on one side, with divisor-bounded coefficients up to $\tau(g_0)$, and use primes on the other. The primitive multiplicative large sieve and Cauchy give the factor
$$
 L^{O(1)}\tau(g_0)\sqrt{(F^2+R_0M)R_0M(F^2+P)P}.
$$
Multiply by $O((Q/F)\sqrt F L^{O(1)}/(Tg_0jQ^2))$ for the inducing multiples, Gauss coefficients and denominators. The resulting bound is
$$
 \frac{L^{O(1)}\tau(g_0)}{g_0j}
 \sqrt{\frac{(F^2+R_0M)(F^2+P)}{TQF}}.
$$
The radicand is $\ll Q^2/T+(R_0M+P)/T+1/F$. Here $Q\le T^{C_f}$, $P\ll T^{1-\epsilon/3}$, $R_0M\ll T^{C_f+1/2+\eta}$. The strict margins give power savings in the first two terms. Summation in $g_0,j$ costs logarithmic powers. Choose $B$ large. This explains both the length restriction on $f$ and the need to keep $\epsilon$ fixed during the height limit.

### A.2. Inverting the principal character

Replace the principal prime sum by integration by the prime number theorem with logarithmic savings. Change variables $\xi=2\pi rmq/(dT)$, $y=x_m$, $\Delta=x_d-x_r$, $\gamma_\xi=\log(\xi/(2\pi))$. Against $H_0^t(\xi)d\xi$ the resulting expression is
$$
 \frac1L\sum_{d,r,m}\frac{\mu(d)g_b(m)c_d(rm)}{\varphi(d)rm}
 f(x_d) R(y) S(1+\Delta-y+\gamma_\xi/L)\psi(1+\Delta+\gamma_\xi/L).
$$
First take smooth cutoffs in $y$. For modes $e^{-zx},e^{-ux}$ of $b,f$ and $e^{-wy+t\Delta}$ of the last weights take fixed positive real parts of $z,w,t,u-t$. Put $a=p^{-1}$, $M=p^{-w/L}$, $R_p=p^{-t/L}$, $U=p^{-(u-t)/L}$ and $Z_p=p^{-z/L}$. Summing separately over $p\nmid m$ and $p\mid m$ gives the local factor
$$
 \frac{1+Ua(1-R_p)/(1-a)}{1-aR_p}+
 \frac{(1-Z_p)aM(1-U)}{(1-aM)(1-aR_p)} .
$$
The coefficient of $a$ is $R_p+U-UR_p+(1-Z_p)M(1-U)$. Removing the corresponding seven zeta factors leaves a product tending to one, since the local remainder is uniformly $1+O(p^{-2})$ and tends to one primewise. As in (10), the normalized limiting kernel is
$$
 \frac{w+z}{w}\frac{u}{t(u-t)}\frac{w+u-t}{w+u-t+z}
 =\frac{u}{t(u-t)}+\frac{uz}{tw(w+u-t+z)} .
$$
Domination from the same zeta estimates permits removal of $\gamma_\xi/L$, and $\int H_0^t\to1$. The first term is supported at $y=0$. For the second use
$$
 \frac1{w(w+u-t+z)}=\int_0^\infty e^{-wy}\int_0^y e^{-(u-t+z)x}dx\,dy,
 \qquad \frac{e^{tx}}t=\int_{-\infty}^x e^{t\Delta}d\Delta.
$$
The factors $u,z$ give $-f',-b'$. Before the hard cutoff the answer is the integral of
$\psi(\lambda)R(y)S(\lambda-y)\int_0^y\mathbf1_{\lambda-1<x}b'(x)f'(x)dx$ in $y,\lambda$.

To justify the hard $y$ edge, invert the smooth part in $\Delta$ only, retaining smooth bounded functions of $y$ with rapid decay in the dual variable. After summing $d,r$ in modes, the local coefficient with $p\nmid m$ is the first term of the local factor above. Its product for $p\ge5$ divided by $L$ is polynomially bounded in $u,t$, by extracting the first three zeta factors. Dividing the coefficient of a positive $p$ power in $m$ by this constant term leaves, apart from $p^{-k}$,
$$
 \frac{(1-Z_p)(1-U)}{1+Ua(1-R_p)/(1-a)} .
$$
For $p\ge5$ this is at most $4\min(2,|z|x_p)$ in modulus. The two smaller primes can be left uncombined, with bounded local geometric sums. On compact $y$ intervals the absolute product for the $m$ coefficients is therefore polynomially bounded in $2+|z|$ by splitting at $x_p=1/(2+|z|)$ and applying Mertens. Marking a prime in $y=\sum kx_p$ as in Section 5.2 shows that the mass in $|y-1/2|<\sigma$ is $O(\sigma+1/L)$ after inversion. This proves the required passage by approximation, with a hard $m$ cutoff already on the nonprincipal side. Since $\lambda-1<l$ and $b'$ vanishes through $l+\epsilon$, the remaining $y$ length is $1/2-x$. This proves (22).

### A.3. Two exact pairings

Take the height limit first. Then approximate the continuous ramp $b_0=(0.57-x)/0.45$ on $(l,0.57)$, extended by one and zero, in $H^1$ with the plateau as above. Approximate $\psi(1+t)=(1-t/l)^{5/3}$ on $0<t<l$ in $L^1$ by smooth interior cutoffs. Approach the test derivatives in $L^2$ from supports $C_f<1/2$. The two moments of $\psi$ in $t$ are $I_0=9/200$, $I_1=I_0\,3l/11$. For $f_1(x)=(0.48-x)_+$, (22) gives
$$
 I_0\frac{0.38^2-0.02^2}{2(0.45)}=\frac9{1250}.
$$
For the second test take $f'_\lambda(x)=(1.57+t-2x)/0.45$ on $(l,1/2)$, where $\lambda=1+t$. This is the derivative of $(x-\lambda)b_0(x)$ there. Normalize its primitive to zero at $1/2$ before extending it by zero. The dependence on $t$ is affine, so (22) applies by linearity with two separate smooth frequency weights. We obtain
$$
 -\int_l^{1/2}\frac{(1/2-x)((1.57-2x)I_0+I_1)}{0.45^2}\,dx
 =-\frac{1321621}{74250000}.
$$
The endpoint is a limit in the derivative test space. Multiplying a primitive with nonzero terminal value by a sharp indicator would introduce an additional distributional derivative. No estimate from this appendix enters the two main bounds.

## References

- [AF] Levent Alpöge and Ralph Furman (2026). *More than two-thirds of the zeros of the Riemann zeta function are simple and on the critical line*. [arXiv:2608.13637](https://arxiv.org/abs/2608.13637).
- [K] Kristian Muri Knausgård (2026). *More than 83.9% of the zeros of the Riemann zeta function are distinct and more than 67.35% are simple and on the critical line*. [arXiv 2610.08965](https://arxiv.org/abs/2610.08965), Theorem 1.3.
- [PR] Kyle Pratt and Nicolas Robles. *Perturbed moments and a longer mollifier for critical zeros of $\zeta$*. [Research in Number Theory **4**, article 9 (2018)](https://doi.org/10.1007/s40993-018-0103-4). We use [arXiv:1706.04593v3](https://arxiv.org/abs/1706.04593v3) (1 June 2018), (1.6), Theorem 1.2 (last case, pp. 3–4) and Remark 1.3. The acknowledgments on p. 21 credit Roger Heath-Brown for identifying a misprint in the earlier theorem statement.
- E. C. Titchmarsh, revised by D. R. Heath-Brown, *The Theory of the Riemann Zeta-Function*, second edition. Classical zeta estimates and zero counting.
- H. Iwaniec and E. Kowalski, *Analytic Number Theory*. Explicit formula, estimates for primes in progressions and the multiplicative large sieve.

