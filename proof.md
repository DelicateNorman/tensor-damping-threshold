# Tensor damping up to the indicial threshold

**A partial solution to Physics Commons PC-91271**  
Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
Equal contributions, 29 December 2026

### 1. Result

Take $0<p\le1$, $a\ge0$. Use the radiation-era tensor equation of [1] with the initial conditions $h_a(0)=1$, $h_a'(x)=O(x)$. In this note angle brackets denote the probability average
$$
 \langle F\rangle=\frac{15}{16}\int_{-1}^1 (1-\mu^2)^2 F_\mu\,d\mu .
$$
Write $c=8f/5$. The equation and amplitude convention are
$$
 \begin{split}
 (x^2 h_a')'+x^2h_a
  &=-c\int_0^x\langle e^{i\mu(x-v)}\rangle
     e^{-a(v^{-p}-x^{-p})}h_a'(v)\,dv,\\
 xh_a(x)&=\Re Z_a\sin x+\Im Z_a\cos x+o(1)\qquad (x\to\infty).
 \end{split}
$$

**Theorem.** For $0<f\le5/32$, every $0<p\le1$ and every $a>0$,
$$
                   |Z_a|^2>|Z_0|^2 .
$$

This covers all opacities through the double root of $r^2+r+c=0$. We do not settle the problem for larger fractions. The conclusion concerns power. We do not assert monotonicity with respect to the collision strength.

**Relation to previous work.** The proposal [1] establishes local opacity results. Sun [2] rotated the full equation and identified the indicial threshold. Ma [3] proved a uniform real-part comparison through $f=1/500$ and obtained a positive adjoint through $1/8$. We extend the adjoint to $5/32$ with a curved barrier. A signed quadratic expression in the wave and its angular memory, corrected by one square, then compares powers directly. The proof below is analytic and includes the rotation and all estimates used.

### 2. The imaginary-time equations

For $t>0$ set
$$
 U_a(t)=h_a(-it),\quad \gamma(t)=ap e^{i\pi p/2}t^{-p-1},\qquad
 F_{a,\mu}(t)=\int_0^t e^{\mu(t-s)-\int_s^t\gamma(v)\,dv}\,U_a'(s)\,ds .
$$
Then
$$
 (t^2 U_a')'=t^2 U_a-c\langle F_a\rangle,\qquad
 F_{a,\mu}'=U_a'+(\mu-\gamma)F_{a,\mu}. \tag{1}
$$
Here $\Re\gamma\ge0$, including the purely imaginary endpoint. We need
$$
 \lim_{t\to\infty}2te^{-t} U_a(t)=
 \lim_{t\to\infty}2te^{-t} U_a'(t)=Z_a. \tag{2}
$$

We give details following [2,3]. On rays $z=t e^{-i\theta}$, $0\le\theta\le\pi/2$, use principal powers. The opacity factor has modulus at most one along each ray. Near zero solve for $h'$ by integrating the original equation once, putting $h=1+\int h'$ and using straight segments. On a sector of radius $r$ the map in the norm $\sup |h'(z)/z|$ has Lipschitz constant at most
$$
 r^2/10+c e^r/6 .
$$
Indeed an input difference bounded by $|z|$ gives differences at most $|z|^2/2$ in $h$ and $e^r |z|^2/2$ in memory. Thus the regular solution exists uniquely and is holomorphic in the sector interior, continuous up to both rays. Radial integrals preserve holomorphy by parameterizing with fractions of $z$ and using dominated convergence on compact sets. Iteration extends to every finite radius. On the small sector successive differences are summable. Beyond it the same differences are bounded by a summable contribution from that sector and a constant times the integral of the previous absolute difference in radius, uniformly over angles. Gronwall applied to partial sums gives convergence. This justifies (1).

Write $Y=zh_a$ and $b=\sin\theta$. The angular kernel is bounded by $C e^{bt}/(1+t)^3$ on a ray by three integrations by parts. Put
$$
 N(t)=1+\sup_{1\le s\le t}e^{-bs}(|Y|+|Y'|)(se^{-i\theta}) .
$$
For $t\ge2$ the memory is $O(e^{bt}N(t)/t)$ uniformly. Indeed $e^{-bs}|h_a'|$ is bounded by $C N(t)/(1+s)$ up to $t$, and one splits the convolution at $t/2$. Thus $Y''+Y=O(e^{bt}N(t)/t^2)$. The sine and cosine propagators between radii $s$ and $t$ cost at most $C e^{b(t-s)}$, giving
$N(t)\le C+C\int_2^t N(s)s^{-2}ds$. Hence $N$ is uniformly bounded.

Now $(e^{-iz}(Y'+iY))'=e^{-iz}(Y''+Y)=O(t^{-2})$. Its primitive has the same limit on the two rays, since the connecting arc has length $O(t)$. On the real axis this limit is $Z_a$ by reality and the amplitude definition. At $z=-it$ the primitive is $e^{-t}[(tU_a)'+tU_a]$. If $v(t)=te^{-t}U_a$, then $v'+2v\to Z_a$, so $v\to Z_a/2$ and $v'\to0$. This proves (2).

### 3. A positive reference solution

Drop the subscript $a$ for the collisionless case only, writing $U=U_0$, $F_\mu=F_{0,\mu}$. Set
$$
 B(w)=\langle e^{\mu w}\rangle,\qquad k(w)=e^{-w} B(w),\qquad
 J(t)=\left(\frac{\sinh t}{t}\right)' .
$$
We will use
$$
 \frac9{10}J(t)\le U'(t)\le J(t),\qquad
 \frac{U}{U'}>\!1,\quad \frac{U}{U'}\ge\frac3t . \tag{3}
$$

For the first pair use the series $U=\sum_{n\ge0}b_n t^{2n}/(2n+1)!$ with $b_0=1$ and $m_j=\langle\mu^{2j}\rangle$. Convolution of the exponential series in (1) gives
$$
 b_n=b_{n-1}-\frac{c}{2n}\sum_{j=1}^n
             m_{n-j}\frac{b_j}{2j+1}\quad (n\ge1).
$$
The term at $j=n$ moves to the left with a positive coefficient. Inductively if the previous coefficients are in $[9/10,1]$, then $b_n\le1$. Telescoping the recurrence, the total loss through index $n$ is bounded above by
$$
 c\sum_{j\ge1}\frac{1}{2j(2j+1)}\sum_{l\ge0} m_l
 =\frac{5c}{4}(1-\log 2)<\frac1{10}.
$$
Here $\sum m_l=\langle (1-\mu^2)^{-1}\rangle=5/4$ and $c\le1/4$. The series converges everywhere and agrees with the unique solution. In particular $U,U',F_\mu>0$ for $t>0$, and (2) gives $Z_0\ge9/10$. Since $U''<U$, $e^t(U-U')$ is increasing. Integrating $(t^2 U')'\le t^2 U$ gives $U'\le tU/3$, proving (3).

### 4. Positive adjoint through the double root

Use the backward equation of Ma [3], in our normalization:
$$
 \begin{split}
 \mathcal F_d(t)&=\frac{c}{t}
  \left[\frac{d(t)}t+\int_0^\infty e^{-w}B'(w)
                  \frac{d(t+w)}{t+w}\,dw\right],\\
 d(t)&=1-\frac12\int_t^\infty
       (1-e^{-2(s-t)})\mathcal F_d(s)\,ds . 
 \end{split}\tag{4}
$$
Since $B'\ge0$ and $\int_0^\infty k(w)dw=\langle(1-\mu)^{-1}\rangle=5/4$, we have $\int e^{-w}B'(w)dw=1/4$. Therefore $|\mathcal F_d(t)|\le5c\sup_{s\ge t}|d(s)|/(4t^2)$. The right side of (4) as a map on bounded continuous functions contracts sufficiently far out and extends uniquely down to each positive radius by short backward steps. It gives
$$
 d(t)=1+O(1/t),\quad d'(t)=\int_t^\infty e^{-2(s-t)}\mathcal F_d(s)\,ds=O(t^{-2})
 \quad(t\to\infty),\qquad d''-2d'=-\mathcal F_d .
$$

We claim
$$
 0<d(t)\le1,\qquad 0<y(t)=t d'(t)/d(t)<b(t)=1/2-\min(\sqrt t,1)/10 .
 \tag{5}
$$
These hold on a tail. While they hold to the right of $t$, $d(t+w)/d(t)\le\sqrt{1+w/t}$. Thus
$$
 \frac{t^2\mathcal F_d(t)}{d(t)}
 \le c\left(1+\min\left\{\frac14,C_*\sqrt t\right\}\right),\qquad
 C_*=\int_0^\infty\frac{e^{-w} B'(w)}{\sqrt w}\,dw
 =\frac{16\sqrt{2\pi}}{231}<\frac15.
$$
The identity follows by angular integration of $\sqrt\pi\,\mu/\sqrt{1-\mu}$, with absolute convergence. At a proposed first contact from the right with $y=b$,
$$
 t(y'-b')=b-b^2+2tb-t^2\mathcal F_d/d-tb'>0 .
$$
For $t<1$ the lower bound is $(0.99-0.2\sqrt t)t$ since the $\sqrt t/20$ from the barrier absorbs the kernel excess. For $t\ge1$ use $0.24+0.8t-5/16>0$, taking the right derivative at 1. But contact from the right requires a nonpositive right derivative of $y-b$. At any positive left endpoint $d$ stays positive by integration of the logarithmic bound, and $d'>0$ by (4). This proves (5).

### 5. The backward and forward variables

For $-1<\mu<1$ set
$$
 m=e^{-t}d(t)/t,\qquad V_\mu(t)=\int_t^\infty e^{\mu(s-t)}m(s)\,ds,\qquad
 W=-t^2m'+c\langle V\rangle.
$$
Then $m>0,\ m'<0,\ W>0$. We have
$$
 V_\mu'=-m-\mu V_\mu,\qquad W'=-t^2 m .
$$
Indeed $(t^2m')'=t^2m-t e^{-t}\mathcal F_d=t^2m+c\langle V'\rangle$ by (4). The angular integrations and derivatives on compact positive $t$ intervals are justified by $V_\mu\le e^{-t}/[t(1-\mu)]$.

Introduce ratios and real positive rates
$$
 \begin{array}{lll}
 X=U_a/U, &Y=U_a'/U', & H_\mu=F_{a,\mu}/F_\mu,\\
 A=U'/U, & D=U/U', & D_\mu=U'/F_\mu,\\
 C_\mu=c F_\mu/(t^2 U'), & C=\langle C_\mu\rangle .
 \end{array}
$$
The three ratios $X,Y,H_\mu$ are bounded over $t>0$ and $-1<\mu<1$. For $X,Y$ use (2), (3) and the regular initial bounds. For $H_\mu$ use $|U_a'|\le C_1 U'$ for some constant $C_1$ and $\Re\gamma\ge0$ in the angular integral. Equation (1) gives
$$
 X'=A(Y-X),\qquad
 Y'=D(X-Y)+\langle C_\mu(Y-H_\mu)\rangle,\qquad
 H_\mu'=D_\mu(Y-H_\mu)-\gamma H_\mu . \tag{6}
$$

Define positive weights
$$
 P=WU,\qquad Q=t^2m U',\qquad R_\mu=c V_\mu F_\mu,
 \qquad S_\mu=\frac{D_\mu R_\mu}{Q}=\frac{cV_\mu}{t^2m},\quad
 S=\langle S_\mu\rangle.
$$
Using the equations for $W,m,V_\mu,U,F_\mu$ gives
$$
 P'=AP-DQ,\quad Q'=-AP+(D-C+S)Q,\quad
 R_\mu'=-C_\mu Q+D_\mu R_\mu,\qquad
 AP/Q=-m'/m+S. \tag{7}
$$
In particular $P+Q-\langle R\rangle$ is constant.

### 6. A corrected quadratic expression

Put $z=Y-X,\ v_\mu=Y-H_\mu$. For
$$
 \alpha=tS=\frac{c}{d(t)}\int_0^\infty k(w)\frac{d(t+w)}{t+w}\,dw,
 \qquad l=1+\alpha,
$$
(5) gives $l'\le0$ since $d$ increases and $d(t)/t$ decreases. Also $\alpha\le5c/(4t)$. Consider the real expression
$$
 \mathcal E=P|X|^2+Q|Y|^2-\langle R_\mu|H_\mu|^2\rangle-l Q|z|^2 .
$$
We will only need its derivative and its endpoint values.

By (6) and (7), the derivative of the first three terms is
$$
 -(AP+DQ)|z|^2+Q\langle(C_\mu+S_\mu)|v_\mu|^2\rangle
   +2\Re\gamma\langle R_\mu|H_\mu|^2\rangle .
$$
Moreover $z'=-(A+D)z+\langle C_\mu v_\mu\rangle$. Differentiate the correction and complete the squares in $v_\mu$ to get
$$
 \begin{split}
 \mathcal E'={}&2\Re\gamma\langle R_\mu|H_\mu|^2\rangle+Q\,\mathcal L|z|^2\\
 &+ Q\left\langle (C_\mu+S_\mu)
     \left|v_\mu-\frac{l C_\mu}{C_\mu+S_\mu}z\right|^2\right\rangle ,\\
 \mathcal L={}&
  \alpha(D-m'/m)+2lA-S-l'
  +l C-l^2\left\langle\frac{C_\mu^2}{C_\mu+S_\mu}\right\rangle .
 \end{split} \tag{8}
$$
To see the coefficient explicitly, before completing the squares the coefficient of $Q|z|^2$ is
$$
 -AP/Q-D-l'-l Q'/Q+2l(A+D)
 =\alpha(D-m'/m)+2lA+l C-S-l'.
$$
All differentiations under the average are local in $t>0$, with bounded ratios and the integrable estimate on $V_\mu$ in Section 5.

### 7. Strict positivity of the coefficient

Since $-m'/m\ge1+1/(2t)$ and $S=\alpha/t$, the first four terms of $\mathcal L$ are at least
$$
 \alpha\left(D+1-\frac{1}{2t}\right)+2lA . \tag{9}
$$

**For $0<t\le1$**, we show $S_\mu\ge\alpha C_\mu$ for every angle. First,
$$
 \frac{V_\mu}{\langle V\rangle}\ge
 \frac{\int_0^\infty e^{-2w}q(w)\,dw}
      {\int_0^\infty k(w)q(w)\,dw}
 \ge \frac{\int_0^\infty e^{-2w}\,dw}{\int_0^\infty k(w)\,dw}=\frac25,
 \qquad q(w)=\frac{d(t+w)}{t+w}.
$$
The second inequality uses nonnegative covariance of two decreasing functions $q(w)$ and $e^{-2w}/k(w)=e^{-w}/B(w)$ in the measure proportional to $k(w)\,dw$. Next $J(s)/s$ increases by its positive power series, so
$$
 t C_\mu\le\frac{c e\int_0^t J(s)\,ds}{0.9t J(t)}
 \le\frac{c e}{1.8}<\frac25 .
$$
Thus $S_\mu=\alpha V_\mu/(t\langle V\rangle)\ge\alpha C_\mu$. Since $l=1+\alpha$, the last two terms of (8) together are nonnegative. Expression (9) is positive by $D\ge3/t$.

**For $t\ge1$**, replace $C_\mu^2/(C_\mu+S_\mu)$ by the upper bound $C_\mu$. The cost in (8) after combining with $l C$ is at most $l\alpha C$. To bound it use
$$
 G(t)=2te^{-t}J(t)=\frac{t-1+(t+1)e^{-2t}}{t}.
$$
We have $G(t)\ge G(1)=2e^{-2}>27/100$ since $t^2G'=1-(1+2t+2t^2)e^{-2t}>0$. For any $s>0$, $G(s)\le\min(2s^2/3,1)$ by $J(s)=\int_0^1 u\sinh(us)\,du$ and the displayed formula. Thus $G(s)/s\le\sqrt{2/3}$. From (3),
$$
 t C=\frac{c\langle F\rangle}{t U'}
 \le\frac{c\int_0^t k(t-s)G(s)\,ds/s}{0.9G(t)}
 \le\frac{(5/16)\sqrt{2/3}}{0.9(27/100)}<\frac{11}{10}.
$$
Now $l\le21/16$, so $tl C<3/2$. Since $D>1$, (9) exceeds $3\alpha/(2t)$, covering the full cost. We have proved $\mathcal L>0$ on both intervals, hence $\mathcal E'\ge0$.

\newpage

### 8. Endpoints and strict comparison

At infinity $Q\to Z_0/2$ by (2) and (4). Since $-m'/m\to1$ and $S\to0$, (7) and $A\to1$ give $P\to Z_0/2$. Furthermore
$$
 e^{-t}F_\mu(t)\le\int_0^t e^{-s}J(s)\,ds=O(1+\log t)\quad (t\to\infty),
$$
uniformly in $\mu$. The bound $V_\mu\le e^{-t}/[t(1-\mu)]$ gives $\langle R\rangle\to0$. Thus $P+Q-\langle R\rangle=Z_0$ everywhere. Since $X,Y\to Z_a/Z_0$, the angular ratios stay bounded, and $l\to1$,
$$
 \lim_{t\to\infty}\mathcal E=|Z_a|^2/Z_0.
$$
At zero, $Q=O(t^2)$, $lQ=O(t)$, $F_\mu=O(t^2)$ uniformly, and $\langle R\rangle=O(t)$. Consequently $P\to Z_0$. With $X\to1$ and the bounded ratios we get
$$
 \lim_{t\downarrow0}\mathcal E=Z_0 .
$$

Monotonicity now gives $|Z_a|^2\ge Z_0^2$. Equality would force $z=0$ at every $t>0$ and then $v_\mu=0$ for all interior angles by (8) and continuity. Thus $X=Y=H_\mu=1$ by (6) and $X(0)=1$. The angular equation forces $\gamma=0$, impossible for $a>0$ even when its real part vanishes. This proves strictness.

### References

1. X. Zhang and Z. Cui, [PC-91271 proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11399), [original analysis](https://github.com/DelicateNorman/tensor-damping-overshoot/blob/dd0732332d129e65821e46ea4a3e49f16e8711b2/proof.md).
2. H. Sun, [submission 12350](https://github.com/OpenRSI-Foundation/physics-commons/issues/12350), [proof, Sections 2 and 6](https://github.com/DavetheSlayer/physics-commons-solutions/blob/81478037955ab3000b0c052fb2e0567e56305f4f/pc-91271/proof.md).
3. Y. Ma, [submission 12463](https://github.com/OpenRSI-Foundation/physics-commons/issues/12463), [damping.txt, Sections 1 and 2](https://github.com/yuema137/physics-commons-tasks/blob/ce72825c9c428a1ef9161d2e2286a3589bf7002f/results/pc-091271-damping-comparison/damping.txt).
