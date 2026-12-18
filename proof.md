# Hidden constants of motion on a magnetic symmetry plane

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. Research note for review, 18 December 2026.

## 1. A question with two axial frequencies

Consider a static magnetic field in a vacuum cylinder over an open disk $D$ in the $x,y$ plane. Use axial coordinate $s$. For $0<k_1<k_2$ take the scalar potential and field
$$
 V(x,y,s)=\frac{\sin(k_1s)}{k_1}b_1(x,y)+
          \frac{\sin(k_2s)}{k_2}b_2(x,y), \qquad
 \mathbf B=\nabla V,\qquad \Delta b_j=k_j^2 b_j.
$$
Here $\Delta$ is the planar Laplacian. Both profiles are real analytic on $D$ and neither is identically zero. These equations give zero curl and divergence. On $s=0$ the field is normal, of strength $b=b_1+b_2$ with sign. The Lorentz force preserves motion in that plane by uniqueness. With unit charge-to-mass ratio, no electric field and velocity $(u,v)$, the planar equations are
$$
 \dot x=u,\qquad \dot y=v,\qquad \dot u=b v,\qquad \dot v=-b u.
 \tag{1}
$$
No confinement or boundary reflection is assumed. Constancy means along trajectories while they remain in the disk.

**Question.** If (1) admits a real function polynomial in $(u,v)$ of some finite degree, with real analytic position coefficients, conserved at **all speeds** and functionally independent of the kinetic energy $E=(u^2+v^2)/2$ somewhere, must there be a nonzero planar Euclidean Killing field
$$
 K=(a-cy,d+cx)\quad\text{with}\quad K\cdot\nabla b=0\ ?
$$

Equivalently, must there be an additional integral **linear** in velocity (allowing a scalar term)? Indeed the quadratic part of the derivative of $K\cdot(u,v)+h$ requires the Killing equation, whose solutions in a planar disk are precisely the displayed fields. The linear part requires $h_x=bK_y,\ h_y=-bK_x$, where subscripts on $K$ denote components. Compatibility is $\operatorname{div}(bK)=0$, equivalent to the stated symmetry since $\operatorname{div}K=0$. The disk is simply connected, so one can integrate. A nonzero $K$ gives independence from the energy on an open set. Since $K$ commutes with $\Delta$ and the eigenvalues are distinct, a symmetry of the total field must be a symmetry of each mode by applying $\Delta-k_j^2$.

This asks about symmetries of the **field**, not of the disk. The center of a rotation may lie outside it. The sign of the Laplacian eigenvalues is essential; Section 5 gives a comparison when one axial mode is hyperbolic rather than sinusoidal. No extension of a midplane integral to off-plane motion is required.

## 2. The two complex velocity directions

For the whole note work locally, at points where $b\ne0$ and $\nabla b\ne0$. Such a patch exists for any nonconstant real analytic field. A fixed Euclidean symmetry found on any real open patch extends to the disk by real analyticity. Complexify locally with independent variables
$$
 z=x+iy,\qquad w=x-iy,\qquad p=u+iv,\qquad q=u-iv.
$$
Write $B=b$ in these coordinates. The integral equation is
$$
 \mathcal D F=0,\qquad
 \mathcal D=p\partial_z+q\partial_w-iB(p\partial_p-q\partial_q).
 \tag{2}
$$
Here $pq=2E$. The imaginary velocity directions below are algebraic tests on (2), not additional physical trajectories.

**Removing energy factors.** Put $F_0=F|_{p=q=0}$. On $q=0$, (2) gives $(\partial_z-iB\partial_p)F(z,w,p,0)=0$ after canceling $p$. Each successive pure coefficient in $p$ is therefore the preceding coefficient differentiated in $z$ and divided by $iB$ times its new index. On $p=0$ there is a conjugate rule. If $F_0$ is constant, $F-F_0$ is divisible by $pq$, and the quotient again solves (2), being real on the real slice. Repeating, we either get just a polynomial in energy or an integral with nonconstant $F_0$. The former contradicts independence. Work henceforth with the reduced integral.

**Dependence on the field.** The pure linear coefficients are $(F_0)_z/(iB)$ and $-(F_0)_w/(iB)$. The coefficient of $pq$ in (2) is the sum of the $w$ derivative of the first and the $z$ derivative of the second; mixed rotation terms cancel. Hence $dF_0\wedge dB=0$. On a smaller patch,
$$
 F_0=\Phi(B),\qquad \Phi'\ne0 .
 \tag{3}
$$
This follows by taking the field as one real coordinate and then complexifying. We may arrange $(F_0)_z,(F_0)_w\ne0$ there.

**Primitive condition.** Take any analytic $U$ with $U_z=B$. Then
$$
 F(z,w,p,0)=P(w,U+p/i),\qquad \Phi(B)=P(w,U)
 \tag{4}
$$
for a polynomial $P$ in its second argument with coefficients analytic in $w$. Indeed $U+p/i$ is invariant under $\partial_z-iB\partial_p$, and translation of $p$ preserves polynomiality. The conjugate polynomial describes the other direction. Take the degree $n\ge1$ on a patch where its leading coefficient does not vanish. It need not equal the full velocity degree. Conversely (4) is only a necessary test: coefficients involving both velocities still have to satisfy (2).

If $n=1$, an additional linear integral already exists. Keep just the constant and linear terms of the reduced integral: the degree-zero and degree-one equations persist, and in degree two the only possible rotation term from the discarded quadratic part is zero since its only monomial is $pq$. This truncation is real and nontrivial by (3).

## 3. A single nonzero axial frequency

**Theorem.** Suppose $\Delta b=4\lambda b$ with a real nonzero constant $\lambda$, and $b$ is real analytic and nonconstant. An independent polynomial integral at all speeds forces a Euclidean symmetry, of translation or rotation type. This holds for either sign of $\lambda$.

Since $B_{zw}=\lambda B$, take the second argument of $P$ to be $Y=B_w$ (absorbing a constant scaling in (4)). Use $(w,Y)$ as coordinates since $Y_z=\lambda B\ne0$. With $\Psi=\Phi^{-1}$ locally, write
$$
 B=f(w,Y)=\Psi(P(w,Y)),\qquad
 L(w,Y)=\left.\partial_w Y\right|_z
       =\frac{Y-f_w}{f_Y}.
$$
Subscripts on $f,P,L$ denote partial derivatives in the new coordinate system. In particular $f_Y\ne0$. Commuting the original derivatives of $Y$ gives
$$
 L_Y=Y/f,
 \tag{5}
$$
since $\partial_z(L(w,Y))=\lambda B L_Y$ and $\partial_w(\lambda B)=\lambda Y$ in the original coordinates.

### 3.1 A local dichotomy

Set $t=P(w,Y)$ and write $A(t)=1/\Psi'(t)$, $C(t)=1/\Psi(t)-A'(t)$. Define
$$
 R=P_w/P_Y,\qquad S=\frac1Y\partial_Y\left(\frac{Y}{P_Y}\right),
 \qquad T=\frac{R_Y}{Y},\qquad \mathcal W=\partial_w-R\partial_Y.
$$
The functions $R,S,T$ are rational in $Y$ with meromorphic coefficients in $w$. The operator $\mathcal W$ differentiates at fixed $t$. Substituting $L=AY/P_Y-R$ into (5) gives
$$
 A(t)S-C(t)=T,\qquad A(t)\mathcal W S=\mathcal W T.
 \tag{6}
$$
These are local identities; we do not assume $\Psi$ has a single-valued continuation to all sheets of a polynomial inverse.

**Case I: $\mathcal W S$ is not identically zero.** On a smaller patch (6) expresses $A(t)$ and $C(t)$ as rational functions of $Y$ at fixed $w$. So is $A'(t)$ by applying $P_Y^{-1}\partial_Y$. Consequently $f=1/(C+A')$ itself is rational in $Y$. Equation (5) now holds as a rational identity. We claim it forces $f=a(w)Y$ with $a$ nonzero.

Work at generic $w$, so all degrees and nonzero root multiplicities in a reduced quotient are locally constant. This is possible by square-free factorization over meromorphic germs and exclusion of the zeros and poles of leading coefficients, discriminants and resultants of the distinct factors. Individual roots can then be labeled locally.

- A nonzero simple zero $Y_0$ of $f$ is impossible: $L$ is regular there but $Y/f$ has a pole. At a zero of order $j>1$, write $f\sim c(Y-Y_0)^j$. Then $f_w$ vanishes to order at least $j-1$ even for a moving root. The leading coefficient of $L_Y$ at order $-j$ would be $(1-j)Y_0/(jc)$, not $Y_0/c$.
- If the origin is a zero of order $j\ge2$, it persists there for generic $w$, so $f_w=O(Y^j)$. Comparing coefficients of $Y^{1-j}$ gives $(2-j)/(jc)=1/c$, impossible, where $c$ is the leading coefficient of $f$ at zero. Thus the numerator has degree at most one.
- At infinity write $f\sim cY^d$. For $d<0$, $L\sim Y^{2-d}/(cd)$ and comparison gives $(2-d)/d=1$, impossible. For $d=0$, the first correction to $c$ is of order $Y^{-j}$ with $j>0$ because $f_Y\ne0$. Then $L_Y$ has order $Y^{j+1}$ instead of $Y$. So $d>0$.

These statements leave only $f=a(w)Y$. It follows that $B_w=g(w)B$, and on the real slice $B_z=\overline{g(w)}B$. Hence $|g(w)|^2=\lambda$. This forces $g$ constant, or is impossible for negative $\lambda$. A constant direction for $\nabla b$ gives a translation symmetry.

**Case II: $\mathcal W S=0$.** Then $\mathcal W T=0$ as well. In the coordinates $(w,t)$,
$$
 S=\partial_t\log(Y/P_Y),\qquad
 \mathcal W\log(Y/P_Y)=-R/Y-R_Y .
$$
Here $\partial_t=P_Y^{-1}\partial_Y$ at fixed $w$, which commutes with $\mathcal W$; use any local logarithm. It follows that $R_Y+R/Y$ depends only on $w$. Integration gives $R=r(w)Y+s(w)/Y$. Hence
$$
 T=r/Y-s/Y^3,\qquad
 0=\mathcal W T=\frac{r'+r^2}{Y}
              -\frac{s'+2rs}{Y^3}-\frac{3s^2}{Y^5}.
$$
Thus $s=0$ and $r'+r^2=0$. A local nonzero solution of $a'=ra$ has $a''=0$. Now $\mathcal W(aY)=0$, so $a(w)Y$ depends only on $t$. In particular
$$
 a(w) B_w=h(B),\qquad a(w)=a_0+a_1 w .
 \tag{7}
$$
On the real slice differentiation in $z$ yields $h'(b)\overline{h(b)}=\lambda b|a|^2$. Since $h\ne0$, its phase is constant on the local real interval. Multiplying $a,h$ by the same phase makes $h$ real there. Equation (7) and its conjugate give
$$
 \overline{a(w)}\, B_z-a(w) B_w=0
$$
on the real slice. Differentiating $|a(w)|^2=h'(b)h(b)/(\lambda b)$ along this tangent field gives $(\bar a_1-a_1)|a|^2=0$. Thus $a_1$ is real. Multiplication of the tangent field by $i$ now gives a nonzero real Euclidean Killing field (a translation when $a_1=0$ and a rotation otherwise). This proves the theorem.

## 4. Finite exponential sums, including polynomial factors

**Theorem.** Take a nonzero real field of the form
$$
 B(z,w)=\sum_{\alpha,\beta} c_{\alpha\beta}(z,w)e^{\alpha z+\beta w},
 \qquad \alpha,\beta\in\mathbb C,\quad \alpha\beta>0\text{ real},
 \tag{8}
$$
with polynomial coefficients and finite support after combining equal pairs. An additional polynomial integral at all speeds forces a translation symmetry. Thus no nonsymmetric example in Section 1 can consist of such finite sums. We do not need to assume the field itself is a Laplacian eigenfunction in this theorem.

**Proof.** Group equal $z$ exponents, writing $b_\alpha=C_\alpha(z,w)e^{\alpha z}$ and $B=\sum b_\alpha$. Each $C_\alpha$ is a polynomial in $z$ with analytic coefficients in $w$. Take $U=\sum U_\alpha$ in (4) with $\partial_z U_\alpha=b_\alpha$, using the same exponent and a polynomial of the same $z$ degree. This is possible since $\alpha\ne0$ and $\partial_z+\alpha$ is invertible on polynomials of bounded degree.

Define rational functions of $z$ over meromorphic germs in $w$:
$$
 r_\alpha=\frac{\partial_w U_\alpha}{b_\alpha},\qquad
 l_\alpha=\frac{\partial_z b_\alpha}{b_\alpha}.
$$
At $z$ infinity, $r_\alpha$ is bounded and $l_\alpha\to\alpha$ in the sense of Laurent expansions. Eliminating $\Phi'$ in (4) gives
$$
 0=P_w B_z+P_U D,\qquad D=U_w B_z-B B_w.
 \tag{9}
$$
Here $P_w$ is at fixed second argument. In $D$, the diagonal term for $\alpha$ is $-b_\alpha^2\partial_z r_\alpha$. The contribution of each unordered distinct pair is
$$
 b_\alpha b_\delta\big[
 (r_\alpha-r_\delta)(l_\delta-l_\alpha)
 -\partial_z r_\alpha-\partial_z r_\delta\big].
 \tag{10}
$$
This follows from $\partial_w b_\alpha=\partial_z(r_\alpha b_\alpha)$.

Take a real linear functional on the complex exponent plane assigning distinct nonzero weights to the different $\alpha$ and with positive maximum $M$ at $\alpha_*$. The weights add on multiplication. Distinct exponentials in $z$ are independent over rational functions of $z$: clear denominators, then eliminate all but one by powers of $\partial_z-\alpha$ exceeding the coefficient degrees. This works on local identities and does not require a global integral.

Let $c(w)$ be the leading coefficient of $P$ in its second argument and use a star for the heaviest group. At weight $(n+1)M$ in (9) we have
$$
 c' U_*^n b_* l_* - n c U_*^{n-1} b_*^2\partial_z r_*=0.
$$
Divide by $U_*^{n-1}b_*^2$. Since $U_*/b_*\to1/\alpha_*$ and $\partial_z r_*\to0$, first $c'=0$ and then $\partial_z r_*=0$. Now $P_w B_z$ has weight at most $nM$, so $D$ has no term of weight above $M$.

If any positive-weight group has a ratio different from $r_*$, take the heaviest such group $\delta$, of weight $m>0$. Every nonzero diagonal or pair contribution in $D$ needs at least one group whose ratio differs from $r_*$. The unique heaviest possible contribution is therefore the pair $*,\delta$ of weight $M+m$. It cannot vanish: with $g=r_*-r_\delta\ne0$, the bracket in (10) divided by $g$ is $l_\delta-l_*+(\partial_z g)/g$, whose limit is $\delta-\alpha_*\ne0$ by rationality. This is a contradiction.

Any two exponents not on opposite rays can be given positive weights simultaneously, with generic tie breaking. If the support in $\alpha$ is not collinear through the origin, all $r_\alpha$ coincide by using a third ray when needed. The common ratio is independent of $z$, so $B_w=r(w)B_z$. On the real slice the two derivatives are conjugate. Thus $|r|=1$ on an open set and holomorphy forces $r$ constant, giving translation symmetry.

If the $\alpha$ lie on a line through zero, treat each occupied ray separately. Reality pairs $(\alpha,\beta)$ with $(\bar\beta,\bar\alpha)$ with conjugated and variable-swapped polynomial coefficient, by exponential independence in each variable. Since $\alpha\beta>0$, the partner lies on the same ray in the first coordinate. Each ray sum is real and nonconstant on the real slice. The same argument applied to that sum gives a constant ratio of modulus one. Comparing leading polynomial degrees at each exponent pair gives $\beta/\alpha=r$ on that ray. For $\arg\alpha=\theta$ the only possibility is $r=e^{-2i\theta}$, identical on opposite rays. Thus the whole sum has a translation symmetry.

## 5. Why the sign condition matters

Consider the potential $V=\sin(s)\cosh x+\sinh(s)\cos y$, still harmonic in three dimensions. Put $X=\cosh x$, $Y=\cos y$, $b=X+Y$. On the symmetry plane, (1) has the extra integral
$$
 F=-\tfrac12 u^2 -Y' u+X'v+\tfrac12 b^2.
$$
Indeed the quadratic terms in its derivative give $uv(-b+X''-Y'')=0$ and the linear terms cancel pairwise. It is independent of $E$, for instance at $x=1,\ y=0,\ u=1,\ v=0$. There is no Euclidean symmetry on any open disk: it would preserve the two distinct Laplacian components, forcing both components of $K$ to vanish. This is a Cartesian separation example, as in the classical family in [2, Eqs. (4.1)–(4.2)] with zero effective scalar potential; compare [1, Sec. V A]; we do not claim novelty for the example. The second mode has **negative** planar eigenvalue. Its axial dependence is not periodic.

### Excluding a constant quadratic leading part

For the two positive modes in Section 1 there cannot even be a nonsymmetric example with a constant quadratic leading tensor. Subtract a multiple of the energy, rotate coordinates and scale the integral so that the quadratic part is $-u^2/2$. A pure trace instead reduces immediately to a linear integral. The $u^2$ and $v^2$ coefficients in the derivative force the linear part to have the form $-Y'(y)u+X'(x)v$. The mixed coefficient gives $b=X''-Y''$. The scalar part has gradient $b\nabla(X+Y)$, so
$$
 X'''Y'+Y'''X'=0.
$$
Where both derivatives are nonzero we obtain $X'''=\mu X'$, $Y'''=-\mu Y'$ for a constant $\mu$. If $\mu=0$ the field is constant. Otherwise $b_x$ and $b_y$ are nonzero Laplacian eigenfunctions of opposite eigenvalues. Both would have to be annihilated by $(\Delta-k_1^2)(\Delta-k_2^2)$, impossible. If one derivative vanishes identically, the field has a translation symmetry.

### Completing the quadratic case

In fact, **every integral of degree at most two** in Section 1 that is independent of energy implies a common Euclidean symmetry. Write the quadratic and linear parts as $G u^2+Huv+Kv^2+\ell u+m v$. Equating cubic coefficients in the derivative gives
$$
 G=A y^2+d y+g,\quad K=A x^2+e x+k,\quad
 H=-2Axy-d x-e y+h
$$
with real constants: integrate $G_x=K_y=G_y+H_x=K_x+H_y=0$, using $G_{yy}=K_{xx}$. The quadratic equations are
$$
 \ell_x=bH,\quad m_y=-bH,\quad \ell_y+m_x=2b(K-G).
$$
Thus locally $(\ell,m)=(-f_y,f_x)$, giving
$$
 f_{zz}=s(w) B,\qquad f_{ww}=t(z) B,\qquad
 2s(w)=Aw^2+(e-id)w+k-g+ih,
$$
where $t$ has conjugate coefficients to $s$. In particular $s''=t''$. Put $D=\partial_z\partial_w$ and let
$$
 M B=\partial_w^2(s B)-\partial_z^2(t B),\qquad
 J=s'\partial_w-t'\partial_z.
$$
Equality of mixed derivatives gives $M B=0$. The product rule gives
$$
 [D,M]=JD,\qquad [D,J]=0.
$$

Write $B_j=b_j$ in complex coordinates, $\lambda_j=k_j^2/4$. Then
$$
 (D-\lambda_j)M B_j=\lambda_j J B_j,\qquad
 (D-\lambda_j)^2 M B_j=0.
$$
Since $M B_1=-M B_2$ and $(X-\lambda_1)^2,(X-\lambda_2)^2$ are coprime, both $M B_j$ vanish by Bézout's identity. Thus both $J B_j$ vanish as $\lambda_j\ne0$. If $s$ is nonconstant, $iJ$ on the real slice is a nonzero real infinitesimal translation or rotation. Otherwise the quadratic leading part is constant and the preceding argument applies. Nothing here requires assigning the two profiles disjoint spatial supports.

## 6. A necessary test in every degree

Here we use the **full** velocity degree $N$, not just the degree $n$ on a complex direction. Let $T$ be the leading homogeneous part of $F$. If $T$ is a constant multiple of a power of $pq$, subtract it and repeat. We assume $T$ is not of this kind. Set
$$
 \mathcal L=zq-wp,\quad
 \mathcal R=p\partial_p-q\partial_q,\quad
 \mathcal J=z\partial_z-w\partial_w,\quad
 \mathcal E=z\partial_z+w\partial_w.
$$
A polynomial $P(p,q)$ with constant coefficients gives the operator $P^*=P(\partial_w,-\partial_z)$.

**Claim.** We have
$$
 T=\sum_{j=0}^N \mathcal L^j P_j(p,q),\qquad
 (\mathcal R P_j)^* B_i+(j+1) P_{j+1}^*\mathcal J B_i=0
 \tag{11}
$$
for each mode $i$ and each $j$, with $P_j$ homogeneous of degree $N-j$, $P_{N+1}=0$. The second operator in (11) acts on $\mathcal J B_i$, including its variable coefficients.

**Proof of the representation.** The highest equation is $(p\partial_z+q\partial_w)T=0$. Expand the coefficients around a point, translating the origin there. Each term of position degree $j$ separately satisfies this equation. Over the rational function field of $p,q$, such a term is a multiple of $\mathcal L^j$ by straight-line invariance. The multiplier is polynomial since the coefficients $q^j$ and $(-p)^j$ have no common factor. Thus $j\le N$ and translating back preserves the representation.

**Compatibility.** At degree $N$ we have
$(p\partial_z+q\partial_w)F_{N-1}=iB\mathcal R T$.
On degree-$N$ expressions apply the linear map
$$
 \mathcal C\big[a(z,w)p^k q^l\big]=
 \partial_w^k(-\partial_z)^l a(z,w).
$$
It kills the left side by commuting derivatives. Define $H_j(X)=(X+N+1)^{\underline j}$ using falling factorials, $H_0=1$. We obtain
$$
 0=\mathcal C[B\mathcal R T]
   =\sum_{j=0}^N (-1)^j H_j(\mathcal E)
       \left[(\mathcal R P_j)^* B+(j+1)P_{j+1}^*\mathcal J B\right].
 \tag{12}
$$

To verify the operator identity use $P_j=p^k q^l$, $k+l+j=N$, and test on $B=z^a w^b$. Write $m=a+b$ and use rising factorials $(x)_r$. Expanding $\mathcal L^j$ yields $(-1)^j P_j^* B$ times
$$
 \sum_{h=0}^j \binom jh(k-l+2h-j)(a+1)_{j-h}(b+1)_h
  =(k-l)(m+2)_j-j(a-b)(m+3)_{j-1}.
$$
Omit the last term for $j=0$. This follows from the binomial convolution for rising factorials and $h\binom jh=j\binom{j-1}{h-1}$. If $a<l$ or $b<k$ every term vanishes. Otherwise the output degree is $m-N+j$, giving $H_j$ and $H_{j-1}$ exactly, with $\mathcal J$ acting **before** $P_j^*$. Testing all monomials proves an identity of polynomial-coefficient differential operators, hence also one on local analytic functions.

**Separating the modes and the powers of the Euler operator.** The bracketed operators in (12) commute with $D=\partial_z\partial_w$. If $Dg=\lambda g$, then
$$
 (D-\lambda)H(\mathcal E)g=
 \lambda\left[H(\mathcal E+2)-H(\mathcal E)\right]g
$$
by $[D,\mathcal E]=2D$. Thus the part of (12) coming from $B_i$ lies in the kernel of $(D-\lambda_i)^{N+1}$. As in Section 5, these kernels form a direct sum. Within one mode, applying $(D-\lambda_i)^N$ leaves just the bracket at $j=N$ times $(-2\lambda_i)^N N!$. This factor is nonzero. Remove that term and descend in $j$ to obtain (11).

### A restriction on the possible leading terms

**Lemma.** In the absence of symmetry no nonzero homogeneous constant-coefficient operator $Q^*$ annihilates both modes.

Indeed, on $D B_i=\lambda_i B_i$ replace $\partial_w$ formally by $\lambda_i/\partial_z$, clearing denominators by applying enough $\partial_z$ derivatives. For $Q$ homogeneous, distinct monomials give distinct powers in the resulting ordinary differential operator in $z$, which is therefore nonzero. The same argument interchanging the coordinates gives one in $w$. A joint solution of the two constant-coefficient ordinary differential equations is a finite sum of polynomial times exponential terms in the two coordinates: expand first in a basis of solutions in $z$, and apply the other equation to each coefficient. In each surviving exponential pair the equation $D B_i=\lambda_i B_i$ requires $\alpha\beta=\lambda_i$ by comparison of highest polynomial degree. Section 4 now implies a symmetry, proving the lemma.

Let $a$ be the largest $j$ with $P_j\ne0$. For a nonsymmetric example (11) and the lemma force $\mathcal R P_a=0$. Thus $P_a=c(pq)^d$ with $c\ne0$, $2d=N-a$; in particular $a>0$ by removal of energy powers. Put
$$
 U=\frac{P_{a-1}}{a P_a}.
$$
This $U$ is a rational function of velocities only, unrelated to the primitive of Section 2. The $j=a-1$ equation reads
$$
 \mathcal J B_i+(\mathcal R U)^* B_i=0,
 \tag{13}
$$
where $(pq)^{-1}$ in a multiplier means $-1/\lambda_i$ on this eigenspace. This is well-defined since $\mathcal J$ commutes with $D$.

Substitute (13) in all of (11) and multiply the resulting symbols by $P_a$. Each resulting homogeneous polynomial must vanish by the lemma. Consequently,
$$
 \mathcal R P_j=(j+1)P_{j+1}\mathcal R U .
$$
Restrict $p=\zeta,q=\zeta^{-1}$; on the unit circle $|\zeta|=1$ $\mathcal R$ acts as $\zeta\,d/d\zeta$. The relations say that $\sum P_j(\zeta,\zeta^{-1})(X-U)^j$ has constant coefficients in $\zeta$, with $X$ a formal indeterminate. Hence on the circle $T$ is a constant-coefficient polynomial of degree $a$ in $\mathcal L+U$.

The Laurent polynomial $U(\zeta,\zeta^{-1})$ has only odd harmonics. If it only has frequencies $\pm1$ or vanishes, homogeneity makes $U$ linear or zero. Then $i(\mathcal J+(\mathcal R U)^*)$ is a rotation generator plus a constant vector. Its real part on the real slice is a nonzero real Euclidean Killing field annihilating $b$, impossible here. Let $r$ be the largest absolute frequency. Comparing the extreme coefficient of $U^a$ with the Laurent degree of $P_0$ gives
$$
 r\ge3\ \text{odd},\qquad ar\le N .
$$
For example a nonsymmetric cubic candidate must have $a=1$ and $r=3$. These necessary equations come from just the top two orders; solving them would not suffice to construct an integral.

## 7. Continuous angular spectra and a spurious cubic candidate

**Theorem.** The answer to Section 1 is also affirmative if each profile has a representation
$$
 B_j=\int_0^{2\pi}
  e^{\rho_j(z e^{-i\theta}+w e^{i\theta})}\,d\mu_j(\theta),
 \qquad \rho_j=k_j/2,
 \tag{14}
$$
with a finite real signed measure on the circle. This hypothesis on the profiles need hold only on the disk. We do not assume the integral of motion itself is global.

Suppose there is an independent integral without a symmetry, and take the leading term as in Section 6. Use $U$ only for the rational velocity symbol in that section. The restriction $U(e^{i\theta},e^{-i\theta})$ is purely imaginary: conjugation interchanges $p,q$ on the real slice and negates $\mathcal L$, so that $P_j$ conjugates to $(-1)^jP_j$ on that slice. Since $U$ is odd and homogeneous of degree one as a Laurent polynomial, put
$$
 G(\theta)=U(e^{i\theta},-e^{-i\theta}).
$$
The arguments equal $i$ times the ordinary circle pair at $\theta-\pi/2$. Thus $G$ is **real**, of highest frequency $r\ge3$, and the symbol $(\mathcal R U)^*$ acts on each exponential as $-i\rho_j G'(\theta)$. Also $\mathcal J$ acts on the kernel as $i\partial_\theta$. Integrating by parts in distributions gives
$$
 d\mu_j=C_j e^{-\rho_j G(\theta)}d\theta,\qquad C_j\ne0.
 \tag{15}
$$
Indeed the transform in (14) is injective even on distributions on the circle: the integral is entire, and its pure $z$ and $w$ derivatives at the origin recover all Fourier coefficients. Thus (13) gives $\mu_j'+\rho_jG'\mu_j=0$.

### Extending coefficient identities

Choose the primitive $V_*$ with $(V_*)_z=B$ obtained by inserting $e^{i\theta}/\rho_j$ in (14) and summing both integrals. The fields and the primitive are entire with the following small-growth property: at bounded $z$, uniformly on each compact $z$ set, they are $O_\epsilon(e^{\epsilon |w|})$ for **every** $\epsilon>0$. In fact in the variable $\xi=e^{i\theta}$ one can move the circle of integration to a fixed arbitrarily small radius. All integrands are holomorphic away from zero and infinity by (15); take $\rho_2|\xi|<\epsilon$. This property is preserved under differentiation, products, and integration in either variable from a fixed base point, by Cauchy estimates and absorbing polynomial factors in the exponential.

Every coefficient of the local integral extends to this same class. Descend through velocity degrees in (2). The leading coefficients are polynomials. At the next step one knows
$$
 (p\partial_z+q\partial_w)A=C
$$
where $A$ is homogeneous of degree $d$ in velocities and $C$ is already in the class. If $A_j,C_j$ denote the coefficients with $q$ exponent $j$, then $(A_j)_z+(A_{j-1})_w=C_j$, with absent coefficients zero. Starting from opposite ends and iterating gives $(\partial_z)^{j+1} A_j$ and $(\partial_w)^{d-j+1} A_j$ in the class. Integrate the first from a fixed local $z$ base point. The missing Taylor coefficients in $z$ at that point extend by integrating the second identity in $w$ after taking the appropriate $z$ derivatives. This constructs the claimed entire extensions; their identities persist by analyticity.

Remove energy factors as in Section 2. By (4), with $n\ge1$,
$$
 F_0=\sum_{l=0}^n A_l(w)V_*^l,\qquad A_n\not\equiv0 .
 \tag{16}
$$
The coefficients are entire of the same small growth: evaluate $F(z,w,p,0)$ at fixed $z$ and translate the polynomial argument as in (4). No extension of the inverse of $\Phi$ is needed. The extended $F_0$ is real throughout the real plane by analytic continuation.

### Comparing angular phases at infinity

Take $z=R e^{i\varphi}$, $w=\bar z$, $\rho=\rho_2$. As $R\to\infty$ the larger frequency dominates uniformly:
$$
 B\sim C_2 e^{2\rho R}\sqrt{\frac{\pi}{\rho R}}e^{-\rho G(\varphi)},\quad
 \frac{V_*}{B}=\frac{e^{i\varphi}}{\rho}
 \left(1-\frac1{4\rho R}-\frac{iG'(\varphi)}{2R}+O(R^{-2})\right).
 \tag{17}
$$
For the ratio, expand the kernel about the maximum at $\theta=\varphi$. With $t=\theta-\varphi\in[-\pi,\pi]$ the even weight $e^{2\rho R(\cos t-1)}$ has normalized second moment $1/(2\rho R)+O(R^{-2})$ and fourth moment $O(R^{-2})$. Indeed scaling $t$ by $1/\sqrt{\rho R}$ gives Gaussian moments with relative error $O(1/R)$: the difference of the two rescaled weights is bounded by a constant times $x^4 e^{-c x^2}/R$ in the scaled variable $x$, by Taylor's bound and $1-\cos t\ge 2t^2/\pi^2$. Expand $(e^{it}-1)e^{-\rho G(\varphi+t)}$ through degree three; only the quadratic coefficient contributes to order $1/R$. Compactness gives uniformity, including a positive lower bound on the absolute leading amplitude.

Multiply (16) by $(\rho/B)^n$. Lower terms are exponentially small by the growth estimate. Thus for $H_R=e^{in\varphi} A_n(R e^{-i\varphi})$,
$$
 \left|\operatorname{Im}
 \left[H_R\left(1-\frac{n}{4\rho R}-\frac{inG'(\varphi)}{2R}
 +O(R^{-2})\right)\right]\right|\le C e^{-c R}.
 \tag{18}
$$

Write $A_n(w)=\sum_{j\ge0} a_j w^j$. In normalized angular $L^2$, (18) gives $\|\operatorname{Im} H_R\|_2\le O(R^{-1})\|H_R\|_2+O(e^{-cR})$. Terms $j>2n$ have no reflected frequency in $H_R$. Hence by Parseval
$$
 \tfrac12\sum_{j>2n}|a_j|^2 R^{2j}
 \le \|\operatorname{Im}H_R\|_2^2 .
$$
Absorbing this tail on the right after using (18) bounds its sum by $O(1+R^{4n})$, forcing it to vanish. Thus $A_n$ is a polynomial. At its top degree the angular monomial must be real for every $\varphi$ by (18), so that degree is exactly $n$ and $a_n$ is real nonzero. Comparing the next order gives
$$
 \operatorname{Im}(a_{n-1}e^{i\varphi})
     =\tfrac12 n a_n G'(\varphi),
$$
impossible at frequency $r\ge3$. This proves the theorem.

**A false positive at leading order.** Take $\rho_1=1,\rho_2=2$, $C_1=C_2=1$ and $G=-2\cos(3\theta)$ in (14)–(15). The real cubic symbol $T=i(\mathcal L pq+p^3-q^3)$ gives $U=(p^3-q^3)/(pq)$ and exactly this $G$. Equations (11) hold by integration by parts. No common translation is possible because the measures have full support and a directional derivative multiplies the kernel by a first harmonic. A rotation about a shifted center would, after translating the origin there, give constant angular density by injectivity. Translation changes the log density by only a first harmonic. Thus there is no symmetry. By this section there is **no** additional polynomial integral, even though the cubic passes the top compatibility test.

### What (14) leaves out

For the same $\rho_j$ and cubic symbol consider instead
$$
 B_j(z,w)=\int_0^\infty
 e^{-\rho_j(t^3+t^{-3}+z/t+wt)}\frac{dt}{t}.
 \tag{19}
$$
These are entire by domination on compact sets, real on the real slice by $t\mapsto1/t$, and have $D B_j=\rho_j^2 B_j$. They solve (13): with $\xi=e^{i\theta}$ this is the same angular integrand as in the example above, now integrated on $\xi=-t$. The angular derivative becomes $it\partial_t$, with both boundary terms zero. They cannot have representation (14). At $x=-R,y=0$ the integral over $t$ between $\sqrt R/3$ and $\sqrt R/2$ alone grows at least as $c\exp(c' R^{3/2})$, whereas finite measures in (14) give at most $C\exp(2\rho_j R)$. This also precludes (8).

There is no Euclidean symmetry even locally. A symmetry extends to the whole plane. At the origin the $x$ derivative is strictly negative and the $y$ derivative zero, while the $yy$ derivative is strictly negative, excluding translations. A rotation center would have to be on the $x$ axis by the gradient at the origin. A half turn would equate the superexponential growth just found to values tending to zero on the positive $x$ axis, impossible. These profiles witness the scope of the necessary test, not a claim that a lower-order completion exists.

## 8. A certificate using a finite Taylor expansion

**Result for (19).** With $\rho_1=1,\rho_2=2$ the profile (19) summed over the two modes has no additional polynomial first integral of degree at most **16**, including on any smaller disk. More precisely, after the energy reduction in Section 2 any independent integral must have degree at least 17 on a complex velocity direction.

### Obstruction

Write $b_0=B(0,0)>0$, with $B_z(0,0)=B_w(0,0)<0$ by differentiation. We may work at the origin even if the original disk does not contain it: the integration argument in Section 7 gives entire coefficients for any entire field, without the small-growth assertion. Take a reduced integral as in Section 2. Its nonconstant scalar part is locally $\Phi(B)$ near the origin, allowing $\Phi'(b_0)=0$: the wedge equation holds there and $B_z\ne0$. The primitive condition for degree at most $n$ implies
$$
 (B^{-1}\partial_z)^{n+1}\Phi(B)=0 .
$$
Define $C_{kj}$ from the expansion
$$
 (B^{-1}\partial_z)^k\Phi(B)
 =B^{1-2k}\sum_{j=1}^k C_{kj}\Phi^{(j)}(B).
$$
Then $C_{11}=B_z$ and, setting out-of-range coefficients to zero,
$$
 C_{k+1,j}=B\left(\partial_z C_{kj}+B_z C_{k,j-1}\right)
              +(1-2k)B_z C_{kj}.
$$
The tangent derivative $W=B_z\partial_w-B_w\partial_z$ kills every $\Phi^{(j)}(B)$. Thus set
$$
 M_{ij}=W^i C_{n+1,j}(0,0),\qquad 0\le i\le n,\quad 1\le j\le n+1 ,
 \tag{20}
$$
where differentiation precedes evaluation. A nonzero determinant forces $\Phi'(B)=0$ on a neighborhood, since the corresponding pointwise matrix stays invertible. This contradicts nonconstancy. One test at order $n$ excludes all smaller degrees as well.

### Enclosure

Only coefficients of $B$ through total degree $2n+1$ are needed. In ordinary Taylor coefficients the contribution of mode $\rho$ to $z^a w^b$ is
$$
 \frac{(-\rho)^{a+b}}{a! b!}\frac23
 K_{|a-b|/3}(2\rho).
$$
This follows by setting $u=t^3$ in (19) and using the standard integral
$2K_\nu(2\rho)=\int_0^\infty u^{\nu-1}\exp[-\rho(u+u^{-1})]\,du$.
The certificate uses Arb with 768-bit working precision, retaining total degree $2n+1-k$ for $C_{kj}$ and discarding one more degree per tangent derivative. Products, the Bessel evaluations and the determinant are enclosed in ball arithmetic. The result at $n=16$ is
$$
                    -8<10^{565}\det M<-7.
$$
The computation trusts the indicated library functions and implementation; the singularity control uses a field with an actual linear integral. See the accompanying guide for the verifier and rejection tests.

### An independent numerical check

Use the curve $z=z_0(w)$ with $B(z_0(w),w)=b_0$, $z_0(0)=0$. Let $x=z-z_0(w)$ in this paragraph only, $s=\int_0^x B(z_0(w)+t,w)\,dt$, and
$$
 A_{ij}=[w^i s^{n+1}](B-b_0)^j .
$$
The alternate computation uses quadrature of the original moments after $t=\exp u$, cutting off at $|u|=3$, and the integration-by-parts recurrence $I_{j+3}=I_{j-3}+jI_j/(3\rho)$ for moments with weight $t^j$. We have $I_{-j}=I_j$; compute $I_0$ through $I_3$ separately. The coefficient in $s$ is recovered by Lagrange inversion as
$$
 \frac{j}{n+1}[x^{n+1-j}]
 \left(\frac{B-b_0}{x}\right)^{j-1}
 B_z \left(\frac{x}{s}\right)^{n+1}.
$$
Since $B^{-1}\partial_z=\partial_s$ and $W$ acts along the curve as $B_z\,d/dw$, we have
$$
 \det M=b_0^{(2n+1)(n+1)}
 B_z(0,0)^{n(n+1)/2}((n+1)!)^n\det A .
$$
Indeed the row change is triangular with factors $B_z(0,0)^i i!$, and the column factors are $b_0^{2n+1}(n+1)!/j!$. Using 160 decimal digits of working precision gives $\det A\simeq-6.7017361135\times10^{-52}$, yielding the same scaled value $-7.7638489483$ as the enclosure. This second method is a diagnostic, not the proof.

## 9. Relation to earlier work

The starting point was the higher-degree question in [1, Sec. VI]. We pose a different problem. Equations (6)–(7) there discuss normalization of transverse accelerator motion with the longitudinal coordinate as evolution variable. Here the particle stays on a plane **at fixed longitudinal coordinate**, time is ordinary time, and the full three-dimensional vacuum equations give two exact positive eigenvalues for the planar profile. In particular, harmonicity in three dimensions does not force harmonicity in two. We make no claim about the validity of any normalization of the accelerator problem, nor about integrability of an accelerator lattice. See also the distinct six-dimensional setting of [7] and the experimental motivation for searching for exact invariants [8].

Cartesian examples [2], the quadratic superintegrability problem [3], global rigidity on the torus [4], and integrals at a prescribed energy [5] have different hypotheses. The tensor hierarchy in [6] provides related geometric background. We did not find a resolution of the two-positive-frequency question. Equations (11) and (13) restrict possible leading terms but do not supply the lower terms. Equation (19) illustrates the limitation of a finite-measure hypothesis, and Section 8 gives a finite exclusion for that example only.

## References

1. B. Erdélyi, K. Hamilton, J. Pratscher and M. Swartz, [Nonexistence of Integrable Nonlinear Magnetic Fields with Invariants Quadratic in Momenta](https://arxiv.org/pdf/2407.04145v1), Secs. II–VI; [Commun. Nonlinear Sci. Numer. Simul. 138, 108194](https://doi.org/10.1016/j.cnsns.2024.108194) (2024).
2. J. Bérubé and P. Winternitz, [Integrable and superintegrable quantum systems in a magnetic field](https://arxiv.org/pdf/math-ph/0311051v1), J. Math. Phys. 45 (2004), 1959–1973, Sec. 4.1, especially the Cartesian family and its classical interpretation.
3. T. Ekelchik and A. Marchesiello, [Superintegrable 2D systems in magnetic fields with a parabolic type integral](https://arxiv.org/pdf/2604.20465v2), [Open Communications in Nonlinear Mathematical Physics](https://doi.org/10.46298/ocnmp.18305) (2026), Secs. 1–2.
4. S. V. Agapov and A. A. Valyuzhenich, [Polynomial integrals of magnetic geodesic flows on the 2-torus on several energy levels](https://arxiv.org/pdf/1812.01290v1), [Discrete Contin. Dyn. Syst.](https://doi.org/10.3934/dcds.2019285) (2019), Theorems 1–3.
5. S. Agapov, A. Potashnikov and V. Shubin, [Integrable magnetic geodesic flows on 2-surfaces](https://arxiv.org/pdf/2205.12499v1) (2022), introduction and local constructions.
6. A. Moroianu and G. P. Ovando, [Magnetic Killing tensors and first integrals of the magnetic flow](https://arxiv.org/pdf/2602.18373v1) (2026), Sec. 2.
7. K. Hamilton and B. Erdélyi, [Integrability in 6-D phase space for future particle accelerators](https://doi.org/10.1016/j.physd.2026.135351), Physica D 497, 135351 (2026), [publisher abstract via INSPIRE](https://inspirehep.net/literature/3189838).
8. J. Wieland et al., [Experimental Demonstration of a Two-Dimensional Nonlinear Integrable System in a Particle Accelerator](https://arxiv.org/pdf/2607.21863v1) (2026), introduction and Eq. (1).
