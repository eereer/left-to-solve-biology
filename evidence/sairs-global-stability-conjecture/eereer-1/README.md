# A stability certificate for 110 SAIRS parameter boxes

**Contributors** • [eereer](https://github.com/eereer) and OpenAI Codex (GPT-6). Codex derived the quadratic correction, wrote the program and ran the local checks.

For the [certified computation target](https://lefttosolve.com/biology/p/sairs-global-stability-conjecture), the endemic equilibrium is globally asymptotically stable relative to the unit simplex with $A+I>0$ throughout the 110 closed boxes below. All eight rates vary independently within each box. Every point has $\beta_A>\delta_I$ and $R_0>1$. The infection-free face is invariant and is excluded.

The machine claim is the exact eight-dimensional volume of this union in the stated coordinates, about $6.48081646\times10^{24}$. A common change of time units changes that volume by the eighth power of the scale factor. More informative features are the distance to the threshold, the coverage at large $\gamma$ and the logarithmic slice reported below. This is a sufficient condition on a parameter region. The general conjecture is outside the claim.

## Reproduction

Run `python3 -IB run.py 2>certificate.json` using the Python 3.12 standard library. Standard output gives the singleton interval in `claim.json`. Standard error gives a JSON certificate containing every rate interval, equilibrium enclosures in $(S,A,I,R)$ order, lower bounds for the stability tests, weights specified by formula and the volume breakdown. Rational numbers are exact strings. The program uses no floating point numbers, external data or random samples.

The proof has two parts. The algebra below reduces the state dependence to three squares and an explicit positive definite matrix. On the parameter side `certify` checks exact rational bounds over each entire box, including every boundary point. The state inequalities hold on the whole absorbing region in one step. No numerical solution of the differential equation is required.

## Region

The first two boxes use the following endpoints.

| Rate | Threshold | Fast |
|---|---|---|
| $\mu$ | $[1/16,1/8]$ | $[2^{-48},1/4]$ |
| $\nu$ | $[1/8,1/4]$ | $[1/4,3/8]$ |
| $\gamma$ | $[7/8,2]$ | $[8,2^{48}]$ |
| $\alpha$ | $[1/16,1/8]$ | $[1/32,1/16]$ |
| $\delta_A$ | $[1/2,3/4]$ | $[1/2,3/4]$ |
| $\delta_I$ | $[7/8,1]$ | $[1,2]$ |
| $\beta_A$ | $[9/8+2^{-48},2]$ | $[4,8]$ |
| $\beta_I$ | $[9/8,5/4]$ | $[9,24]$ |

Threshold attains $R_0=1+1/351843720888320$ at the upper endpoints of $\mu,\nu,\alpha,\delta_A,\delta_I$ and the lower endpoints of $\gamma,\beta_A,\beta_I$. This is its minimum. Fast has $R_0\ge88/23$ and $\beta_I>\beta_A$ everywhere.

Grid consists of 108 boxes. In this paragraph every endpoint is a **base-two exponent**. Independently take adjacent pairs $(v,V)$ from $(-48,-40,-32,-24)$, $(a,A)$ from $(-48,-40,-32,-24,-16,-8,-2)$ and $(p,P)$ from $(2,10,18,26,34,42,48)$. In table order the intervals of exponents are

$$
[-48,0],\ [v,V],\ [25,48],\ [a,A],\ [-23,-1],\ [0,1],\ [p,P],\
[-48,\min(48,p+v-A-1)].
$$

Thus $\alpha\beta_I/\beta_A\le\nu/2$. At $\delta_I=1$, using $\log_2(\mathrm{rate}/\delta_I)$ on the other seven axes, these rectangles have total seven-dimensional volume **60,751,088,640**. This describes just the slice of Grid. The program checks all pairs of boxes for disjoint interiors before summing the products of their raw widths. Shared faces have zero eight-dimensional volume.

## Model and prior work

We use [Ottaviano, Sensi and Sottile, system (1), Theorem 14 and Conjecture 15](https://arxiv.org/pdf/2109.05122). Theorem 14 assumes $\beta_A<\delta_I$. We use the three relative entropies and absorbing-region estimate from [xor2k, PR #1413](https://github.com/xor2k/left-to-solve-biology/blob/adabf962b96bec40a25c724b6d5034190ef55547/evidence/sairs-global-stability-conjecture/xor2k-1/README.md). Earlier quadratic recovery estimates and the logarithmic volume comparison appear in [mrcoven94, #442](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/442) and [Nyovelt, #515](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/515). Other approaches include [CaseyRDolan, #769](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/769) and [0thomas, #1179](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1179). Our comparison below concerns one specific sufficient test in #1413. It makes no claim of priority over general arguments proposed elsewhere.

The change here is to subtract a multiple of the recovered deviation from the symptomatic deviation **before** choosing the quadratic form. This cancels the entire mixed susceptible–recovered term, with no positive multiple of the squared susceptible deviation left over. A determinant identity gives a rational weight even when the transformed off-diagonal coefficients vanish.

Write $G=\gamma+\mu$, $b=\delta_I+\mu$, $h=\alpha+\delta_A+\mu$, $B=\beta_A+\alpha\beta_I/b$ and $L=\beta_A A+\beta_I I$. The equations on $S+A+I+R=1$ are

$$
 S'=\mu+\gamma R-(\mu+\nu+L)S,\quad A'=LS-hA,\quad
 I'=\alpha A-bI,\quad R'=\delta_A A+\delta_I I+\nu S-GR.
$$

The sum of the derivatives is zero on the simplex. The field is inward or tangent at each face, so solutions exist there for all positive time. The positive constant input to $S$ gives $S>0$ at positive times. With $A+I>0$ initially, the two positive transition terms $\beta_I I S$ and $\alpha A$ imply $A,I>0$ for positive times by variation of constants.

At an endemic equilibrium the two infected equations force $I_*=\alpha A_*/b$ and $S_*=h/B$. Substitution into the susceptible equation and the unit sum gives

$$
 R_0=\frac{G}{(G+\nu)S_*},\qquad
 A_*=\frac{G(1-1/R_0)}{h+\gamma(1+\alpha/b)},\qquad
 R_*=\frac{\delta_A A_*+\delta_I I_*+\nu S_*}{G}.
$$

These formulas solve the whole system uniquely on the endemic branch because all divisors are positive and $R_0>1$. The sum is one by the equilibrium equations. The program encloses the four coordinates by interval substitution, clipping upper bounds at one. For the upper bound on $S_*$ take the upper $\delta_A,\delta_I,\mu$, lower $\beta_A,\beta_I$ and check both $\alpha$ endpoints, since the ratio is fractional linear in $\alpha$. For the lower bound on $R_0$ take the lower $\gamma$ and upper $\nu$. The upper $\mu$ is valid because

$$
 \partial_\mu\log R_0=\frac{\nu}{G(G+\nu)}-\frac{\alpha\beta_I}{b^2 B}-\frac1h<0
$$

by the checked inequality $\underline G^2>\overline\nu\,\overline h$. Underlines and overlines denote the endpoints used for the current box.

## Entropy estimate

All boxes satisfy $\nu<\delta_A<\delta_I$. Hence $R'\ge\nu-(G+\nu)R$. Every trajectory enters and remains in $R\ge\rho$ for $\rho=99\nu/(100(G+\nu))$. This is a parameter-dependent cutoff. The JSON reports a common lower bound for it. In estimating $\gamma\rho$ we keep the shared $\gamma$ in numerator and denominator, using monotonicity in $\gamma$.

Use deviations $s=S-S_*$, $r=R-R_*$, $i=I-I_*$ and $D(z,z_*)=z-z_*-z_*\log(z/z_*)$. Define

$$
 V_0=S_*\left[D(S,S_*)+D(A,A_*)+\frac{S_*\beta_I}{b}D(I,I_*)\right].
$$

Put $x=S/S_*$, $y=A/A_*$, $z=I/I_*$, $F=S_*\beta_A A_*$, $H=S_*\beta_I I_*$, $U=\mu+\gamma R_*$ and $T=\gamma r$. Direct substitution gives

$$
 S'=-U(x-1)-x[F(y-1)+H(z-1)]+T,\qquad
 A'=x(Fy+Hz)-(F+H)y,\qquad (S_*\beta_I/b)I'=H(y-z).
$$

Multiplying these by $S_*(1-1/x)$, $S_*(1-1/y)$ and $S_*(1-1/z)$ respectively gives

$$
 V_0'=-\frac{\mu+\gamma R}{S}s^2+\gamma sr
       -S_*H\left(xz/y+y/z-x-1\right).
$$

`identities` clears the denominators in $V_0'/S_*$ by $xyz$ and checks the identity on the four coefficient basis vectors of $(U,F,H,T)$ and three values of each ratio. This suffices since it is homogeneous linear in those coefficients with degree at most two separately in each ratio.

The expression in parentheses equals $(\sqrt{x}z-y)^2/(yz)-(\sqrt{x}-1)^2$. Its contribution to $V_0'$ is at most $H s^2/(\sqrt S+\sqrt{S_*})^2\le Hs^2/S$. We now bound $\mu+\gamma R-H$ below by a positive box constant $M$.

Set $\pi=\alpha\beta_I/(b\beta_A+\alpha\beta_I)$ and $c=(b\delta_A+\alpha\delta_I)/(b+\alpha)$. Then $\mu+c=hb/(b+\alpha)$, $c\le\delta_A+\alpha$ and

$$
 H=\pi h A_*=\pi(\mu+c)\frac{G-(G+\nu)S_*}{\mu+c+\gamma}
 <\pi(\mu+c).
$$

Also $H<\alpha\beta_I/\beta_A$ since $\mu+c\le b$. Write $P$ for the upper bound on $\pi$ computed using the upper $\alpha,\beta_I$ and lower $b,\beta_A$. Let $W$ be the lower bound on $\gamma\rho$. The program takes the larger of the two lower bounds

$$
 \underline\mu(1-P)+W-P(\overline{\delta_A}+\overline\alpha),\qquad
 \underline\mu+W-\overline\alpha\,\overline{\beta_I}/\underline{\beta_A}.
$$

This is `margin`. Since $0<S\le1$ we obtain $V_0'\le-Ms^2+\gamma sr$ throughout the absorbing region.

## Exact cancellation by a change of coordinates

Set $u=\delta_A-\nu>0$, $v=\delta_A+G$, $f=\delta_I-\delta_A$ and $k=\alpha+b$. The unit sum eliminates $A-A_*$ and gives

$$
 r'=-us-vr+fi,\qquad i'=-\alpha s-\alpha r-ki.
$$

Choose $\lambda=\alpha/u$ and $w=i-\lambda r$. The coefficient of $s$ in $w'$ vanishes. With

$$
 d=v-\lambda f,\qquad e=k+\lambda f,\qquad j=\lambda(d-u-k)
$$

the transformed equations are $r'=-us-dr+fw$ and $w'=jr-ew$. The program proves $d,e>0$ over each box. The determinant $\Delta=de-fj=vk+\alpha f$ is strictly positive. Put

$$
 K=de+\Delta,\qquad Y=\frac{K+f^2}{K+j^2},\qquad
 V=V_0+\frac{\gamma}{2u}(r^2+Yw^2).
$$

Both $K$ and $Y$ are positive. Each entropy is nonnegative with equality only at its reference value. Thus $V$ is positive definite about the endemic equilibrium on the simplex. Differentiating its quadratic part supplies exactly $-\gamma sr$, leaving

$$
 V'\le-Ms^2-\frac{\gamma}{u}
 \begin{pmatrix}r&w\end{pmatrix}Q
 \begin{pmatrix}r\\w\end{pmatrix},\qquad
 Q=\begin{pmatrix}d&-(f+Yj)/2\\-(f+Yj)/2&eY\end{pmatrix}.
$$

The key identity is

$$
 \det Q=deY-(f+Yj)^2/4
       =\frac{de\,\Delta(2K+f^2+j^2)}{(K+j^2)^2}>0.
$$

The program checks the cleared polynomial identity on five values each of $de,f,j$. Its degree in each indeterminate is at most four. This interpolation check uses the numerator identity, so grid points where a denominator vanishes pose no problem. Positivity of $d$ and the determinant implies $Q$ is positive definite.

## A uniform derivative bound

For clarity, the following rules explain the outward bounds in `certify`. Bounds on $u,v,f,k$ follow by interval sums and differences. Set $\Lambda=\overline\alpha/\underline u$. Since $f>0$, we have

$$
 \underline d=\underline v-\Lambda\overline f,\quad
 \overline d=\overline v,\quad \underline e=\underline k,\quad
 \overline e=\overline k+\Lambda\overline f,\qquad
 |j|\le J=\Lambda(\overline d+\overline u+\overline k).
$$

Bound $\Delta$ using the positive sum $vk+\alpha f$, then $K$ using $de+\Delta$. Consequently

$$
 \det Q\ge
 \frac{2\underline d\,\underline e\,\underline\Delta\,\underline K}
 {(\overline K+J^2)^2}=D_0,\qquad
 \mathrm{tr}\,Q\le\overline d+
 \overline e\,\frac{\overline K+\overline f^2}{\underline K}=T_1.
$$

The smaller eigenvalue is at least $D_0/T_1$. Let $\eta=\min(M,\underline\gamma D_0/(\overline u T_1))$. It follows that $V'\le-\eta(s^2+r^2+w^2)$. Since $i=w+\lambda r$ and $A-A_*=-s-r-i$,

$$
 V'\le-\frac{\eta}{4\max(2,1+2\Lambda^2)}\,
          \|(S,A,I,R)-(S_*,A_*,I_*,R_*)\|_2^2.
$$

This last positive coefficient is `decay`. It is a bound on dissipation, with no claim of an exponential convergence rate.

The equilibrium has $R_*\ge\nu/(G+\nu)>\rho$. Lyapunov stability follows by considering small neighborhoods within $R>\rho$ and using positive definiteness and strict decrease. For any admissible trajectory, start after entry with $S,A,I>0$. Its sublevel of $V$ in the absorbing region is compact because the three entropies diverge at their zero faces. The derivative bound makes the time integral of squared distance finite. That distance squared is uniformly continuous because the vector field is bounded on the simplex. If the distance did not tend to zero, uniform continuity would give disjoint intervals of fixed positive length with distance bounded away from zero, contradicting integrability. This proves convergence from the stated domain.

## Scope of the comparison

For $\delta_I>\delta_A$, the diagonal recovery correction in [#1413](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1413) uses a positive leakage coefficient

$$
 C=\frac{\gamma}{4\delta_A}\left[
 \frac{\alpha(\delta_I-\delta_A)}{\alpha+b}
 +\frac{\nu^2}{G+\delta_A}\right].
$$

Its sufficient test requires a lower bound $B_0$ larger than this cost, with $B_0\le\mu+\nu$ even at a point. Throughout the subbox of Fast with $\gamma\ge1024$, the program verifies $C\ge128/111>5/8\ge\mu+\nu$. Further subdivision cannot make that test pass there. The cancellation above removes this cost. This comparison concerns only the stated estimate.

As a supplementary consequence, keep the other Fast intervals and allow **all** $\gamma\ge8$, $\beta_A\ge4$ and $0<\beta_I\le6\beta_A$. The lower bound for $d$ still holds at $\gamma=8$ and improves as $\gamma$ grows. We have $G/(G+\nu)\ge 8/(8+3/8)$, $B\ge4$, and $\pi\le3/11$. The lower bound for $\gamma\rho$ at $\gamma=8$ exceeds $(3/11)(3/4+1/16)$, so the entropy margin stays positive. The program checks these rate comparisons. For each fixed tuple all matrix quantities are finite and the same proof applies. Only the finite boxes in the table and Grid contribute to the reported volume.

## Additional local tests

A separate exact calculation evaluated all 28,160 corners, counting shared corners in each box. It substituted the equilibrium into all four original equations and checked the dissipation matrix in the original deviation coordinates $(s,r,i)$ by its principal minors. An independent symbolic calculation checked the transformed equations, entropy derivative, square completion, determinant and monotonicity identities. These development tests used Python and SymPy. The submitted verifier requires only the standard library. Its uniform bounds justify the interior of each box.

