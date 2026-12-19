# Endpoint bounds for the optimal Riesz Lieb–Oxford constant

## Scope and consequences

Use the ordered-pair convention of PC-9149. Set $f=N\rho$, so $\int f=N$. For a symmetric law with one-body intensity $f$, put

$$
D_s=\iint |x-y|^{-s} f(x)f(y)\,dx\,dy,
\qquad P_s=\mathbb E\sum_{i\ne j}|X_i-X_j|^{-s}.
$$

Write $C(s,d)$ for the smallest uniform upper bound on $(D_s-P_s)/\int f^{1+s/d}$ and $\sigma_d=|S^{d-1}|$. I obtain the following partial answer for each fixed $d\ge2$.

$$
\begin{aligned}
 C(s,d)&=1+O_d(s) &&(s\downarrow0),\\
 C(s,d)&=\frac{\sigma_d}{d-s}+O_d(1) &&(s\uparrow d).
\end{aligned}
$$

The bounds are uniform in the particle number. In particular, for $0<s/d\le1/128$,

$$
 C(s,d)\le 2^{128s/d}(1+s)(2d)^s\le e^{K_d s},
 \qquad K_d=128(\log 2)/d+1+\log(2d).
 \tag{1}
$$

A consequence at $s=0$ is the **logarithmic inequality**

$$
\mathbb E\sum_{i\ne j}\log|X_i-X_j|
-\iint f(x) f(y)\log|x-y|\,dx\,dy
\le \frac1d\int f\log f+K_dN.
\tag{2}
$$

Here assume $f\in L^1\cap L^{1+\epsilon}$ for some $\epsilon>0$ and $\int f(x)\log(2+|x|)\,dx<\infty$. In dimension two, division by two gives entropy coefficient $1/4$ for the unordered energy. This removes the additional density-dependent error discussed after Proposition 3.8 of [Lewin, Nam, Serfaty and Solovej](https://arxiv.org/pdf/1211.2778#page=23). Dilation forces the coefficient $1/d$ in (2). The numerical constant $K_d$ is deliberately loose. The value of $C(s,d)$ at a fixed interior exponent remains open here.

## 1. Integer counts and a bisection inequality

Let $a=s/d$, $p=1+a$, $t=2^{-a}$ and $\delta=1-t$. For a box of mass $m=\int_{\rm box} f$ let $L$ count particles in the box. Write $h(m)=\{m\}(1-\{m\})$, with $\{m\}$ the fractional part, and $g(m)=m-h(m)$. Since $(L-\lfloor m\rfloor)(L-\lfloor m\rfloor-1)\ge0$,

$$
 m^2-\mathbb E[L(L-1)]=m-\operatorname{Var}L\le g(m).
 \tag{3}
$$

The fractional-part saving in (3) allows an estimate with a linear error as $s\downarrow0$.

**Lemma.** For $0<a\le1/128$ there exists $H$ on $[0,\infty)$ such that $0\le H(m)\le 2^{128a}m^p$ and, for any $m_1,m_2\ge0$ with $m=m_1+m_2$,

$$
 H(m_1)+H(m_2)\ge tH(m)+\delta g(m).
 \tag{4}
$$

**Proof.** Set $A=2^{128a}$, $B=2^{-4a}$,

$$
 P(u)=Au^p-u-4\delta u^2,\qquad Q(v)=v-Bv^p,
 \qquad D(m)=\min\{P(\{m\}),Q(1-\{m\})\}.
$$

Take $H(m)=m+D(m)$. For $0\le u\le1$, $Au^p\ge4\delta u^2$ and $Q(u)\ge0$. Thus $H\ge0$ and $H(m)\le\lfloor m\rfloor+A\{m\}^p\le A m^p$.

For each child choose the term attaining its minimum. A choice $P(u)$ represents a positive remainder $u$ relative to the floor, a choice $Q(v)$ a negative remainder $-v$ relative to the ceiling. Every positive remainder satisfies $u<1/16$. Indeed for $1/16\le u\le1$,

$$
 P(u)\ge u(2^{124a}-1-4\delta)\ge 120u a\log2\ge 5a,
 \qquad Q(1-u)\le 4a,
$$

using $Q(v)\le a v(4\log2-\log v)$ for $0<v\le1$. Also $P$ is convex on $[0,1/16]$ since $P''(u)=Apa u^{a-1}-8\delta>0$ there for $u>0$.

Let $x$ sum the positive remainders and $y$ sum the absolute negative ones. Then $0\le x\le1/8$, $0\le y\le2$ and $m-(x-y)$ is integral. By convexity with zero padding, the positive terms sum to at least $2P(x/2)$. The negative terms sum to at least $Q(y)$ by superadditivity of $v^p$. Consequently

$$
 D(m_1)+D(m_2)\ge tAx^p-x-2\delta x^2+y-By^p.
 \tag{5}
$$

It suffices to bound the right side below by $tD(m)-\delta h(m)$.

**Case $x\ge y$.** Write $b=x-y$. Then $D(m)\le P(b)$ and $h(m)=b(1-b)$. Subtracting $tP(b)-\delta h(m)$ from the right side of (5) yields

$$
 tA(x^p-b^p)-By^p-2\delta(x^2-b^2)+(4t-3)\delta b^2.
$$

This is nonnegative. Indeed $x^p-b^p\ge yx^a$, $y^p\le yx^a$, $x^2-b^2\le2xy$, $tA-B\ge4\delta$, $x^a\ge x$ and $t\ge3/4$.

**Case $y>x$.** Write $z=y-x\in(0,2]$. Since $x^2\le x^p$ and $tA-2\delta\ge 2^{100a}=T$, the right side of (5) is at least

$$
 z+Tx^p-B(x+z)^p\ge z-B(1-q)^{-a}z^p,
 \qquad q=(B/T)^{1/a}=2^{-104}.
 \tag{6}
$$

The last minimum on $x\ge0$ occurs at $x=qz/(1-q)$. For the bound on $T$, use $2^{127a}-2^{100a}\ge27a\log2$. Put $\eta=2^{-12}$ and $E=(1-q)^{-a}-1$. Convexity in $a$ between 0 and 1 gives $E\le aq/(1-q)\le\eta\delta/2$, since $a/3\le\delta\le a\log2$.

If $z\le1-\eta$, then $D(m)\le Q(z)$ and $h(m)=z(1-z)$. The last expression in (6) minus $tQ(z)-\delta h(m)$ equals

$$
 \delta z(2-z)-B(\delta+E)z^p\ge0.
$$

If $1-\eta<z\le2$, we claim $D(m)\le Q(z)-a/2$. On $[0,2]$, $Q'(v)\ge1-(1+a)2^{-3a}\ge1-e^{-a}\ge a/2$. Thus for $1\le z\le2$ the claim follows by using $Q(z-1)$, with $D(m)=0$ at integers. For $1-\eta<z<1$, use

$$
 D(m)\le P(1-z)\le \eta(A-1)\le128\eta a,\qquad
 Q(z)\ge(1-\eta)(1-B)\ge(1-\eta)a.
$$

Here $A-1\le128a$ follows from the chord on $0\le128a\le1$. As $Q(z)\ge0$, (6) is at least $Q(z)-4E\ge t(Q(z)-a/2)$, proving the required bound in the last case. This proves (4).

## 2. Averaging a tree of rectangles

Partition space into congruent cubes and halve every cell along its first coordinate, then its second, continuing cyclically through all $d$ coordinates. At each step every box of volume $V$ has children of volume $V/2$. Multiply (4) by $V^{-a}$. Since the weight of each child is $V^{-a}/t$, summing over the internal boxes in any finite range of levels telescopes to

$$
 \delta\sum_{\rm internal} V^{-a}g(m)
 \le t\sum_{\rm leaves} V^{-a}H(m)
 \le t A\int f^p.
 \tag{7}
$$

The last inequality uses Jensen on each leaf. All sums over a single level converge by the same bound. The top-level boundary term has favorable sign.

Take the initial side $2^M\lambda$, halve for $2Md$ levels, and independently average over uniform translation modulo the initial cube, Haar rotation, and $1\le\lambda<2$ with law $d\lambda/(\lambda\log2)$. The volume-one shapes that occur are the rectangles $R_j$, $0\le j<d$, with first $j$ lengths $2^{j/d-1}$ and other lengths $2^{j/d}$. For each shape the scale $r=V^{1/d}$ runs through $2^{k-j/d}\lambda$ for $k=1-M,\ldots,M$. Other choices of half-open boundaries give the same averages.

For a volume-one set $R$ write

$$
 G_R(u)=\mathop{\rm avg}_{\omega\in S^{d-1}}|R\cap(R+u\omega)|,
 \qquad I_R(b)=\int_R\int_R |x-y|^{-b}\,dx\,dy .
$$

For the rectangles, translation modulo the top cube induces uniform translation modulo every box in the refinement. Thus the averaged same-box indicator for a pair separated by length $l$ is $G_R(l/r)$. For $l>0$,

$$
 \int_0^\infty G_R(l/r) r^{-s}\frac{dr}{r}
 =l^{-s}\int_0^\infty G_R(u)u^{s-1}du
 =l^{-s} I_R(d-s)/\sigma_d.
 \tag{8}
$$

By (3) and (7), the weighted mean-field same-box sum minus the weighted expected ordered-pair sum is at most $t A\int f^p/\delta$. Averaging and letting $M\to\infty$ gives by (8)

$$
 \frac{\sum_{j=0}^{d-1} I_{R_j}(d-s)}{\sigma_d\log2}
 (D_s-P_s)\le \frac{t A}{\delta}\int f^p .
$$

Indeed each of the two nonnegative kernels increases to its limit after the scale integration. $D_s$ is finite by Hardy–Littlewood–Sobolev and interpolation between $L^1$ and $L^p$, and infinite $P_s$ is harmless.

Each side length of $R_j$ is at least $1/2$, so $G_{R_j}(u)\ge(1-2du)_+$. Hence $I_{R_j}(d-s)\ge\sigma_d(2d)^{-s}/[s(1+s)]$. Now $ta\log2/\delta\le1$ proves (1).

## 3. Lower bound and the opposite endpoint

Let $U$ be a ball of volume one. Put one independent uniform point in each of $N$ disjoint translates of $U$ and permute the labels uniformly. All off-ball terms cancel, and the ratio $(D_s-P_s)/\int f^p$ equals $I_U(s)$. This works at every $N\ge2$. In particular $C(s,d)\ge I_U(s)=1+O_d(s)$ at zero, by integrability of the logarithm against a small power singularity. At $s\uparrow d$, $G_U(u)=1+O_d(u)$ near zero by the boundary layer volume and $G_U$ has compact support. Polar integration gives $I_U(s)=\sigma_d/(d-s)+O_d(1)$.

Here is a complementary upper bound for **every** $0<a<1$,

$$
 C(s,d)\le
 \frac{\sigma_d}{d I_U(d-s)}
 \frac{((1+a)/a)^a}{a(1-a)(1+a)}.
 \tag{9}
$$

For each $z\in\mathbb R^d$ and $r>0$, apply (3) to the count in $z+rU$. Its mean $m$ equals $r^d$ times the average of $f$ over this ball. We have $g(m)\le\min(m^2,m)$. For $0<b<1$ this is bounded above by the convex function

$$
 F_b(u)=
 \begin{cases}
 u^2 & 0\le u\le b,\\
 (1+b)u-b & u>b .
 \end{cases}
$$

Indeed the second branch is a chord up to 1 and dominates $u$ thereafter. Jensen and translation invariance give $\int F_b(m)\,dz\le\int F_b(r^d f(x))\,dx$. Integrate (3) first in $z$ and then with $dr/r^{d+1+s}$. The overlap of the two sets of centers contributing to a pair equals $r^dG_U(l/r)$ by radial symmetry. Thus the left side is $I_U(d-s)(D_s-P_s)/\sigma_d$ by (8). The right side is bounded by

$$
 \frac{\int f^p}{d}\int_0^\infty F_b(u)u^{-2-a}\,du
 =\frac{\int f^p}{d} b^{-a}
 \left(\frac{b}{a(1-a)}+\frac{1}{a(1+a)}\right).
$$

The choice $b=a/(1+a)$ proves (9). As $a\uparrow1$, $I_U(d-s)=1+O_d(d-s)$ and the scalar factor following $\sigma_d/(d I_U(d-s))$ equals $(1-a)^{-1}+O(1)$. The claimed endpoint follows.

## 4. Logarithmic interaction

First convolve each particle independently with the same smooth radial probability supported in a ball of radius $\tau<1$. Denote the new intensity by $f_\tau$. At fixed $\tau$ the pair differences have bounded densities, and the assumed logarithmic moment controls the large-distance part. Thus (1) for the smoothed law can be differentiated from the right at zero, where both sides of $D_s-P_s\le e^{K_ds}\int f_\tau^{1+s/d}$ equal $N$. In detail, for $r\ge1$ the absolute difference quotient of $r^{-s}$ at zero is at most $\log r$, and for $0<r<1$ it is bounded by $|\log r|r^{-s_0}$ for any fixed $0<s\le s_0<d$. The entropy is absolutely integrable by $L^{1+\epsilon}$ and the logarithmic moment. For its negative part one can compare $f$ to the weight $(2+|x|)^{-d-1}$ using $u\log u\ge-1/e$ for their ratio. The same reasoning applies to $f_\tau$. Differentiation gives (2) for this smoothed law.

For $d\ge2$ the function $\log|x|$ is subharmonic. In dimension two its distributional Laplacian is $2\pi\delta_0$, and in higher dimensions it is $(d-2)/|x|^2$. The difference of the two independent noises has radial law, so the conditional expected log distance after smoothing is at least the original log distance. A negative infinite original pair term makes (2) automatic. For the mean-field term the smoothed conditional values converge at every nonzero separation and lie between $\log|x-y|$ and $\log(2+|x-y|)$. Both are integrable against $f\otimes f$ by Hölder near zero and the moment bound at infinity. Finally Jensen gives $\int f_\tau\log f_\tau\le\int f\log f$. These facts allow $\tau\downarrow0$ in the required direction, establishing (2).

## Context

The usual integral over ball overlaps underlies (9). The additional step at the small-exponent endpoint is the periodic correction in (4), followed by averaging over all scales, orientations and translations. Formula (9) on its own loses a term of order $s\log(1/s)$ there. Background on the general Riesz setting and particle-number dependence is available in [Rosenzweig, Section 1](https://arxiv.org/pdf/2608.17155) and [Lewin, Lieb and Seiringer, Section 2](https://doi.org/10.5802/jep.64). Those works use unordered pairs. Recent sharp upper bounds for physical Coulomb interactions, including [Pálsson](https://arxiv.org/abs/2612.12980) and [Physics Commons issue 1289](https://github.com/OpenRSI-Foundation/physics-commons/issues/1289), concern different fixed values of $(s,d)$. No improvement to their Coulomb constants is claimed.
