# The cost of a fluctuating capture front

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal proposers. Research note for review, 26 December 2026.

## A Brownian persistence question

Let $B_0,\ldots,B_N$ be independent standard Brownian motions starting at zero. A prey at $1+B_0(t)$ survives until it first meets a pursuer $B_i(t)$, $1\le i\le N$. The pursuers may cross each other. Define
$$
 \beta_N=-\lim_{T\to\infty}
 \frac{\log\Pr\{1+B_0(t)>\max_{1\le i\le N} B_i(t),\ 0\le t\le T\}}{\log T}.
$$
For independent standard normals $Y_i$ write $M=\max_{1\le i\le N}Y_i$ and $m_N=\mathbb E M$. The mean front at time $t$ is $m_N\sqrt t$. The deterministic-wall exponent $\rho(c)$ is the lowest Dirichlet eigenvalue of
$$
 -\tfrac12\frac{d^2}{dx^2}+\frac{x^2}{8}-\frac14
 \quad\text{on }(c,\infty)
$$
in Lebesgue measure. All logarithms are natural.

**Does $\beta_N-\rho(m_N)$ tend to a limit as $N\to\infty$? If so, determine it.** A characterization which fixes the value uniquely without the original sequence, for instance a limiting variational problem with a convergence proof, would suffice. The long-time limit is taken first. All diffusivities are equal and fixed.

## Partial result

We give the following bounds for review, with $D_N=\beta_N-\rho(m_N)$:
$$
 \underbrace{\int_0^\infty\frac{z e^{-z}}{2(1+5z/8)}\,dz}_{\displaystyle L}
 \ \le\ \liminf D_N\ \le\ \limsup D_N\
 \le\ \underbrace{\frac{\pi}{4\sqrt6}}_{\displaystyle U}. \tag{1}
$$
Numerically $L\simeq0.2528154$ and $U\simeq0.3206375$. Thus the mean wall misses a strictly positive order-one term. The two constants do not coincide.

\newpage

# 1. The joint energy

The time change $t=e^s$ and scaling of positions by $e^{-s/2}$ transform all coordinates to independent Ornstein–Uhlenbeck processes with generator $(\partial^2-x\partial)/2$ per coordinate. The resulting joint process is killed outside
$$
 \Omega=\{(x,y)\in\mathbb R\times\mathbb R^N: x>M(y)\}.
$$
At time one in the original variables, the surviving subprobability has density relative to standard Gaussian measure bounded by $\exp(x-1/2)$, hence in $L^2$, and is nonzero by continuity and the positive probability of small path fluctuations. The survival probability at $T\ge1$ pairs this density against the killed semigroup at time $\log T$ applied to the constant one.

The generator with Dirichlet condition has discrete spectrum: conjugating all variables to Lebesgue measure gives a confining harmonic oscillator on the cone (compactness by the quadratic potential and local Rellich compactness after zero extension). Its lowest eigenfunction is simple and positive in the connected domain by positivity improvement of the killed heat kernel. The leading projection has positive coefficient, proving the exponent formula. The same argument applies to $1+B_0(t)>c\sqrt t$ for the single coordinate and yields $\rho(c)$.

## Transform only the prey coordinate

Keep Gaussian probability measure $\gamma_N$ in $y$ and multiply by the square root of the Gaussian density in $x$. Write $V(x)=x^2/8-1/4$. For real functions $f$ with $\int f^2 dx\,d\gamma_N=1$,
$$
 \beta_N=\inf_f\int_\Omega\left(\tfrac12 f_x^2+V f^2+
                          \tfrac12|\nabla_y f|^2\right) dx\,d\gamma_N . \tag{2}
$$
Use the Dirichlet form domain (zero boundary trace and finite oscillator energy); functions are extended by zero. The cone is Lipschitz. Standard truncation followed by local Sobolev approximation gives the same infimum on smooth compactly supported functions in $\Omega$. This formulation permits both slicing and trials depending on the random maximum.

For context, the leading law is $\beta_N\sim(\log N)/4$ [1–4]. The dimension-independent estimates on a **critical diffusivity ratio** in [4] concern a regime where that ratio grows. Here the wall height itself diverges in prey units. We use neither the critical-ratio expansion nor its error term.

\newpage

# 2. Extreme positions and wall heights

Let $\phi,\Phi$ be standard normal density and distribution function and $\overline\Phi=1-\Phi$. Use $b=b_N$ given by $N\overline\Phi(b)=1$, for $N>2$, and $T_N=b(M-b)$. Write $T_*$ for a standard Gumbel variable, $\Pr(T_*\le t)=\exp(-e^{-t})$. Gaussian tail asymptotics give
$$
 \begin{aligned}
 N\overline\Phi(b+t/b)&\longrightarrow e^{-t},&
 T_N&\Rightarrow T_*,\\
 b^2&=2\log N-\log\log N-\log(4\pi)+o(1).
 \end{aligned}
$$
The first convergence is uniform for $t$ in compact intervals.

## Tail bounds used below

For $t\ge0$ shifting the Gaussian tail integral gives
$\Pr(T_N>t)\le N\overline\Phi(b+t/b)\le e^{-t}$.
For $0\le t\le b^2$ the reverse shift gives
$N\overline\Phi(b-t/b)\ge e^{t-t^2/(2b^2)}\ge e^{t/2}$,
so $\Pr(T_N<-t)\le\exp(-e^{t/2})$.
For $t>b^2$ put $v=(t-b^2)/b$. Then
$$
 \Pr(T_N<-t)=\overline\Phi(v)^N\le 2^{-N} e^{-Nv^2/2}.
$$
Consequently all fixed polynomial moments converge. Moreover the negative parts $T_N^-$ admit uniform exponential moments at every fixed rate along the sequence: in the last range integrate the displayed Gaussian bound against $b\exp(a b^2+a b v)\,dv$ for fixed $a>0$, completing the square. These statements also give uniform integrability at each such rate.

Since $e^{-T_*}$ is unit exponential, the first two cumulants from $\log\Gamma(1-s)$ are Euler's constant $\gamma_E$ and $\sigma^2=\pi^2/6$. In particular
$$
 b(m_N-b)\to\gamma_E,\qquad b^2\operatorname{Var}(M)\to\sigma^2. \tag{3}
$$
The size of the random displacement is only $1/b$. But the derivative of the wall eigenvalue at height $b$ has size $b$, which makes this scale relevant for additive rather than relative errors.

\newpage

# 3. The oscillator at a high wall

Let $\rho_j(c)$, $\psi_{j,c}$ be the ordered eigenvalues and real normalized eigenfunctions for the wall on page one. Take $\psi_{1,c}=\psi_c$ positive and $\rho_1=\rho$. For $c>0$ set $z=c^{1/3}(x-c)$. Subtracting $V(c)$ and dividing by $c^{2/3}$ gives the Dirichlet operator on $z>0$
$$
 -\tfrac12\partial_z^2+\tfrac14 z+\frac{z^2}{8c^{4/3}} .
$$
Let $a_j$ be the eigenvalues with the quadratic term deleted. They are simple, positive and tend to infinity by confinement. Its eigenfunctions have finite moments of all orders by Airy decay. Min-max, using the first $j$ such eigenfunctions for the upper bound, gives for fixed $j$
$$
 \rho_j(c)=V(c)+a_j c^{2/3}+O_j(c^{-2/3}). \tag{4}
$$
In particular for bounded $t$,
$\rho(b+t/b)-\rho(m_N)=(t-\gamma_E)/4+o(1)$ uniformly.

## Boundary normalization

Multiplying the eigenvalue equation by $\psi_{j,c}'$ and integrating gives
$$
 \psi_{j,c}'(c)^2=2\int_c^\infty V'(x)\psi_{j,c}(x)^2\,dx
 =c/2+O_j(c^{-1/3}).
$$
Indeed $V(x)-V(c)\ge c(x-c)/4$, so (4) bounds the first moment of the displacement. The integration by parts can be stopped along radii where both boundary energy terms go to zero by integrability.

For $c=b+O(1/b)$ and fixed bounded $s\ge0$ it follows that
$$
 \sqrt b\,\psi_c(c+s/b)\longrightarrow s/\sqrt2. \tag{5}
$$
For any fixed $j$ the analogous profiles remain bounded there. The scaled ODE has coefficient $2(V(c+s/b)-\rho_j(c))/b^2=O_j(b^{-4/3})$ on bounded intervals, giving uniform convergence of the ground profile and its first derivative in $s$.

We will also need $|\psi_c'|\le C\sqrt b$ on the whole half-line. Up to the turning point $V=\rho$ the derivative decreases, with magnitude bounded by its initial value since $\psi_c'^2+2(\rho-V)\psi_c^2$ is nonincreasing. Thereafter $\psi_c$ is positive, convex and decays, so the magnitude cannot increase.

\newpage

# 4. A trial that responds only near contact

Fix $a>0$ and a real shift $s$. Put $c=m_N+s/b$, $k=ab$. Extend $\psi_c$ linearly to $x<c$ using its derivative at $c$, and call this extension $p$. For $x>M$ use
$$
 f(x,y)=p(x)-p(M)e^{-k(x-M)} ,
$$
setting $f=0$ otherwise. The exponential cancels the boundary trace without moving the entire prey profile. The a.e. gradient of $M$ has norm one. Thus in the cone
$$
 |\nabla_y f|^2=(p'(M)+k p(M))^2e^{-2k(x-M)} .
$$
This continuous, piecewise smooth trial has finite form integrals by Gaussian moments and Section 3. Its squared norm tends to one: deleting or adding the interval between $M$ and $c$ changes the squared norm of the first term in expectation by at most $C b\,\mathbb E|M-c|^3=O(b^{-2})$, and the second term has expected squared norm $\mathbb E p(M)^2/(2k)=O(b^{-2})$.

## Subtract the wall energy before dividing

Write $e_M=e^{-k(x-M)}$, $W=V-\rho(c)$ and
$B_M(v,w)=\int_M^\infty (v'w'/2+Wvw)\,dx$.
Integration by parts, using continuity of $p'$ at $c$, gives
$$
 B_M(p,w)=-p'(M) w(M)/2+\int_M^{\max(M,c)} Wpw\,dx .
$$
For $w=p$ or $p(M)e_M$ the last integral is $o(1)$ in mean absolute value. Indeed, with $H=b|M-c|$, on this interval
$$
 |W|\le C(b^{2/3}+H+H^2/b^2),\qquad
 |p|+|p(M)e_M|\le C H/\sqrt b .
$$
Use the length $H/b$ and the moment bounds from Section 2.

Similarly $p(M)^2 B_M(e_M,e_M)=k p(M)^2/4+o_{L^1}(1)$: for the potential term replace $H$ in the bound on $W$ by $H+b(x-M)$ and integrate against the exponential. The subtracted prey energy is therefore
$$
 B_M(f,f)=\tfrac12p'(M)p(M)+\tfrac{k}{4}p(M)^2+o_{L^1}(1). \tag{6}
$$

\newpage

# 5. Optimizing the upper bound

The additional energy from the pursuers is $(p'(M)+k p(M))^2/(4k)$ at each $y$. By (3) and (5), with $D=T_*-\gamma_E-s$,
$$
 (p'(M)/\sqrt b,\sqrt b\, p(M))\ \Rightarrow\
 (1/\sqrt2,D/\sqrt2)
$$
with convergence of second moments by the derivative and tail bounds. Combining with (6) and $\rho(c)-\rho(m_N)\to s/4$ yields
$$
 \begin{aligned}
 \limsup D_N
 &\le s/4+\mathbb E\left[D/4+aD^2/8+(1+aD)^2/(8a)\right]\\
 &=\frac1{8a}-\frac{s}{4}+\frac a4(\sigma^2+s^2).
 \end{aligned}
$$
First take $s=1/(2a)$ and then $a=1/(2\sigma)$. The bound is $\sigma/4=U$.

## Setup for the lower bound

Take normalized nonnegative near minimizers of (2) with energy $\beta_N+o(1)$. Write $\mathbb E$ for integration in $y$ and set
$$
 q(y)=\int f^2\,dx,\qquad
 A=\tfrac12\mathbb E\int|\nabla_y f|^2 dx,\qquad
 B(y)=\int_M^\infty\left[\tfrac12 f_x^2+(V-\rho(M))f^2\right]dx.
$$
Then $B\ge0$ by the wall variational principle. We have
$$
 D_N+o(1)=\mathbb E[q(\rho(M)-\rho(m_N))]+\mathbb E B+A. \tag{7}
$$
Here $\mathbb E q=1$ but $q$ is **not** fixed. Differentiating the fiber norm by the Hilbert-space chain rule (or using differences of translates) gives
$\mathbb E|\nabla\sqrt q|^2\le 2A$.
The Gaussian log-Sobolev inequality therefore yields $\mathbb E q\log q\le4A$. This estimate holds in all dimensions.

The tasks are to exclude a gain in (7) by favoring unusually low fronts, and to show that $A$ and $\mathbb E B$ cannot both be small. The latter will use the absorbing condition in the pursuer variables as well as in the prey coordinate.

\newpage

# 6. The energetic cost of biasing the front

Put $W_N=\rho(M)-\rho(m_N)$. Monotonicity and nonnegativity of $\rho$ follow from its original Gaussian Dirichlet form. For $M\ge b/2$ use (4) and monotonicity to get $W_N^-\le C(1+T_N^-)$. For $M<b/2$ the same follows from $\rho(m_N)=O(b^2)$ and $T_N^-\ge b^2/2$. Thus $W_N^-$ has uniform exponential moments of every fixed order.

The entropy inequality (Jensen under $q\,d\gamma_N$) gives for any $a>0$
$$
 \mathbb E[q W_N^-]\le (4A+\log\mathbb E e^{a W_N^-})/a.
$$
Take $a=8$ in (7) and use the upper bound to see that $A+\mathbb E B$ stays bounded. Taking arbitrarily large fixed $a$ and applying the same inequality to $W_N^-$ restricted to $|T_N|>R$ now proves uniform integrability there under the tilted laws as $R\to\infty$.

## Decorrelation at a fixed noise level

For any bounded continuous function $h$, set $H_N=h(T_N)$. We claim
$$
 \mathbb E[q H_N]\longrightarrow\mathbb E h(T_*). \tag{8}
$$
Let $P_s$ denote the Gaussian averaging operator with correlation $e^{-s}$, i.e. evaluate at $e^{-s}y+\sqrt{1-e^{-2s}}\,Y'$ with independent $Y'$ and average. At each fixed $s>0$,
$$
 \|P_s H_N-\mathbb E H_N\|_2^2
 =\operatorname{Cov}(H_N(Y),H_N(\widetilde Y))\to0
$$
for copies with coordinate correlation $r=e^{-2s}$. Indeed for fixed normalized thresholds the probability a single pair exceeds both is bounded by the Gaussian tail of its sum at $2b+O(1/b)$. This is at most $C\exp(-b^2/(1+r))=o(1/N)$. The joint nonexceedance probability raised to the $N$th power therefore converges to the product of the two Gumbel probabilities. This proves the covariance claim.

\newpage

# 7. Recovering the Gumbel law and charging the pursuers

By bounded entropy, the densities $q$ are uniformly integrable under the original Gaussian laws. Consequently the bounded smoothed functions in Section 6 have the same limiting means under $q$ by splitting at a large fixed density. To remove the smoothing couple $Y,Y_s$ with correlation $e^{-s}$. Then
$$
 \begin{aligned}
 |\mathbb E q(H_N-P_s H_N)|
 &\le \|h\|_\infty\,\mathbb E|q(Y)-q(Y_s)|\\
 &\le 2\|h\|_\infty\sqrt{2s\,\mathbb E|\nabla\sqrt q|^2}.
 \end{aligned}
$$
For the first bound interchange the two copies in the cross term. For the second factor the difference of squares and use Cauchy–Schwarz. For the squared difference of $\sqrt q$ use the Hermite expansion and $1-e^{-ks}\le ks$ on degree $k$. The bound tends to zero uniformly as $s\downarrow0$, proving (8). By the compact wall expansion, the negative-tail control and truncation of positive terms,
$$
 \liminf\mathbb E[qW_N]\ge\mathbb E(T_*-\gamma_E)/4=0. \tag{9}
$$

## Killing each pursuer at $x$

At fixed $x$, each pursuer variable is restricted to $(-\infty,x)$. For a scalar test $v$ vanishing at $x$, extended by zero, integration by parts gives $\int v\,d\gamma_1=-\int_{-\infty}^x v'(t)\Phi(t)\,dt$. Gaussian Poincaré and Cauchy–Schwarz give
$$
 \|v\|_2^2\le J(x)\|v'\|_2^2,\qquad
 J(x)=1+\int_{-\infty}^x\frac{\Phi(t)^2}{\phi(t)}\,dt\sim\frac1{x\phi(x)}
$$
as $x\to\infty$, by Gaussian tails and l'Hôpital's rule. Applying on each coordinate and summing yields
$$
 A\ge\mathbb E\int_M^\infty\frac{N}{2J(x)} f(x,y)^2\,dx. \tag{10}
$$

For $x=M+s/b$ with $T_N=t$, uniformly on compact sets of $t,s$, the coefficient in (10) divided by $b^2$ tends to $e^{-t-s}/2$ since $N\phi(b)/b\to1$.

\newpage

# 8. A boundary estimate for excited prey profiles

Fix $R,L_1>0$ and restrict attention to $|T_N|\le R$ and $0\le s\le L_1$. On a fiber write
$$
 f(x,y)=d_1(y)\psi_M(x)+r(x,y),\qquad r\perp\psi_M.
$$
Then $d_1^2+\|r\|_2^2=q$ and by the spectral gap from (4),
$\|r\|_2^2\le C b^{-2/3}B(y)$ on this window.

We need to control the local derivative more precisely. For each $\eta>0$ and all sufficiently large $N$ uniformly in these fibers,
$$
 \int_M^{M+L_1/b}|r_x|^2\,dx\le(2+\eta)B(y). \tag{11}
$$
To prove this, split $r$ into modes $2$ through $J_0$ and all higher modes. For the high part $v$, monotonicity of $V$ above $M>0$ gives
$$
 \|v'\|_2^2\le 2\left(1+
 \frac{\rho(M)-V(M)}{\rho_{J_0+1}(M)-\rho(M)}\right)B(y).
$$
The excess inside parentheses tends to $a_1/(a_{J_0+1}-a_1)$ for fixed $J_0$. Take $J_0$ sufficiently large. The squared derivative integral of each fixed low mode on the short interval is bounded by a constant depending on $J_0,L_1,R$, by Section 3. The sum of squared low coefficients is at most $C b^{-2/3}B(y)$. The triangle inequality on the interval now proves (11), by first leaving a strict margin in the high-mode estimate.

## A scalar test for the discrepancy

Set $p(s)=\sqrt b\, f(M+s/b,y)$ and $v(s)=\sqrt b\,r(M+s/b,y)$. By (11), $v(0)=0$ and $\int_0^{L_1}|v'|^2 ds\le(2+\eta) B(y)$. Thus
$$
 \left|\int_0^{L_1}s e^{-s}v(s)\,ds\right|^2\le
 (2+\eta) B(y)\int_0^\infty (s+1)^2 e^{-2s}\,ds
 =\tfrac54(2+\eta)B(y).
$$
Indeed integrate $v'$ first and bound the resulting kernel by $(s+1)e^{-s}$.

\newpage

# 9. Combining the costs

Put $I=\int_0^{L_1}s^2 e^{-s}\,ds$, $z=e^{-t}$ for $t=T_N$, and
$$
 H=I^{-1/2}\int_0^{L_1}s e^{-s}p(s)\,ds,\qquad
 H_0=I^{-1/2}\int_0^{L_1}s e^{-s}(p(s)-v(s))\,ds .
$$
For any $0<\eta<1$ and sufficiently large $N$, the contribution of the window in (10) is at least the expectation there of $k H^2$, with $k=(1-\eta)z/2$. Indeed, the change of variables absorbs the $b^2$ factor and Cauchy–Schwarz gives $H^2\le\int e^{-s}p^2 ds$ on this interval.

Section 8 gives $(H-H_0)^2\le C B(y)$, $C=5(2+\eta)/(4I)$. By (5), $H_0^2=(I/2+o(1))d_1^2$ uniformly in the window. Completing the square,
$$
 B(y)+kH^2\ \ge\ \frac{k H_0^2}{1+Ck}.
$$
On taking expectations restricted to $|t|\le R$, we can replace $d_1^2$ by $q$ with error $o(1)$ because $\mathbb E B$ is bounded. Use (8); there is no limiting mass at either endpoint of the window. Hence
$$
 \liminf(\mathbb E B + A)\ge
 \mathbb E\left[\mathbf1_{|T_*|\le R}\frac{k_* I/2}{1+C k_*}\right],
 \qquad k_*=(1-\eta)e^{-T_*}/2.
$$
Let $\eta\downarrow0$, $L_1\to\infty$ so $I\to2$ and $C\to5/4$, then $R\to\infty$. Using the exponential law of $e^{-T_*}$ gives $L$ in (1). Together with (7) and (9) this proves the lower bound.

## Why this does not give convergence

We used one projected test of the excited profile, and charged each pursuer by a scalar killed inequality. The upper bound instead imposes a specific exponential response to the maximum. The bounds do not identify the optimal joint response in the contact layer.

\newpage

# 10. Interpreting the additive scale

By (3) and (4), for $l=\log N$ and $a_1$ as in Section 3,
$$
 \rho(m_N)=
 \frac l4+a_1(2l)^{1/3}
 -\frac{\log l+\log(4\pi)}8+\frac{\gamma_E}4-\frac14+o(1).
$$
Thus convergence in the question would fix the constant in an expansion after three diverging terms. Retaining only $\log N/4$ in the deterministic-wall problem would itself introduce an unbounded error.

For independent chasers [4, Theorem 1.2] gives a relative asymptotic at fixed diffusivity ratio and a finer expansion if the prey-to-pursuer diffusivity ratio divided by $\log N$ stays in a compact subset of $(0,\infty)$. In our question that quotient tends to zero. We ask for the additive limit at ratio one. The critical-ratio problem, the small-drift problem and the arithmetic nature of individual low-dimensional eigenvalues are different questions.

## Sources and normalization

[1] P. L. Krapivsky and S. Redner, [Kinetics of a Diffusive Capture Process: Lamb Besieged by a Pride of Lions](https://arxiv.org/pdf/cond-mat/9603176), Sections II–III (1996). Moving-front motivation.

[2] W. V. Li and Q.-M. Shao, [A normal comparison inequality and its applications](https://doi.org/10.1007/s004400100176) (2002). Leading Brownian asymptotic as credited in [3, Section 1] and [4, Section 1.3].

[3] G. Molchan, [Leadership exponent in the pursuit problem for 1-D random particles](https://arxiv.org/pdf/2003.01550v2) (2020). See the distinction between ordered and joint limits.

[4] Y. Yu, [Capture by many Brownian chasers: the critical diffusivity ratio to second order, for independent and for non-colliding chasers](https://doi.org/10.5281/zenodo.25546491), December 2026 manuscript. Sections 1–3 discuss the changing diffusivity ratio, the cone representation, the wall and related lower bounds.

The guide lists computational checks and further context. The estimates above are offered for review; the numbers in (1) are bounds, not a proposed value for the limit.
