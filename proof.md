# How flat can four-body inertia be?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
*Equal contributions. Proposed question and partial results for review.*

## 1. An observation problem in three dimensions

Four equal point masses move in $\mathbb R^3$ under Newtonian gravity. Set all masses and $G$ to one, fix the center of mass at rest at zero and write
$$
 I=\sum |q_i|^2,\qquad U=\sum_{i<j}|q_i-q_j|^{-1},\qquad
 \ddot q=\nabla U,\qquad I(0)=1.
$$
The scalar $I$ measures the size of the whole system. For $T>0$, take any solution without collisions on $[-T,T]$. Define
$$
 D=\max I-\min I,\qquad
 r=\min_{i<j,\,|t|\le T}|q_i(t)-q_j(t)|,\qquad
 d=\min(1,\operatorname{dist}((q(0),\dot q(0)),\mathcal R)).
$$
The extrema use the same interval. Distance is Euclidean on positions and velocities in these units. Here $\mathcal R$ consists of all normalized initial states producing uniform rotation about a fixed axis, including all orientations, senses and labellings. Capping the distance asks only to distinguish remote data from these rotations.

**Question.** For each $T>0$ is there $c_T>0$, independent of the state, such that
$$
 \boxed{\qquad D\ \ge\ c_T\,r^7 d^6\ ?\qquad} \tag{1}
$$

The two powers come from different physical mechanisms. A slight rocking of a rotating triangle can hide from the size measurement through order five. Far from any such rotation, two tight binaries can conceal each other's leading tidal signal. The question asks whether these two examples exhaust the losses.

\newpage

## 2. Scope of the results

**Theorem A (local).** Near $\mathcal R$, for every fixed $T>0$, $D\ge c\,d^k$ with the following optimal powers. Constants and neighborhoods may depend on $T$. The planar column restricts the motion and comparison to a fixed plane.

$$
\begin{array}{lcc}
\text{central configuration}&\text{planar }k&\text{spatial }k\\ \hline
\text{collinear}&2&2\\
\text{square}&2&4\\
\text{concave kite}&2&4\\
\text{equilateral triangle with center}&3&6
\end{array}
$$

Thus a positive distance to all relative equilibria is detectable locally. Nearby solutions need only exist on the observing interval, with no spectral stability assumption. The proof includes a finite ball-arithmetic certificate.

**Theorem B (small separation).** There are planar solutions with $r\to0$, $d=1$ and
$$
 D=(49/512+o(1))\,r^7 .
$$
They are periodic in a rotating frame. Thus neither exponent in (1) can be decreased, even allowing a new constant.

**Theorem C (finite power).** With $7$ replaced by *some* finite nonnegative exponent, the family of estimates for all $T$ is equivalent to the assertion that every constant-$I$ spatial motion of four equal masses is a relative equilibrium. The finite-power reduction gives no reason for the exponent to be as small as seven.

Theorems A and B are unconditional, subject to the standard central-configuration classification specified below. We do not establish (1) or the global spatial constant-inertia assertion. In particular, excluding exact counterexamples alone would leave a quantitative problem near collisions.

\newpage

## 3. The rotating states

Write $G_q$ for the four-vertex Laplacian with weights $|q_i-q_j|^{-3}$. At a rigid uniform rotation its action on the heights along the axis is zero. Positivity of all weights and zero center of mass force all heights to vanish. The planar coordinates obey
$$
 G_q q=\omega^2 q,
$$
with $q$ here viewed as a matrix of two columns. Conversely these equations produce uniform rotation with angular speed $\omega$. The speed is nonzero since $\omega^2 I=U$. The Newtonian classification [1,2] gives just the four shapes of Section 2 up to similarity and labelling. Hence $\mathcal R$ is a finite union of compact rotation orbits. In space even the line has three independent rotation tangents in phase space, since its positions and velocities together span a plane.

Use these representatives $p$ before normalizing their sizes:

* Take the line at $-1,-s,s,1$ with $.31<s<.32$, and the three cube roots of unity with the origin for the centered triangle.
* For the other two shapes use the four points
$$
 ((t-2)/4,0),\quad ((t+2)/4,0),\quad (-t/4,\pm z/2).
$$
Use $(t,z)=(0,1)$ for the square and the root near $(2.114749,1.714000)$ for the concave kite. See also [3, Appendix A.4].

Let $I_*=|p|^2$ and $g=I_*/U(p)$. Multiply positions by $\sqrt{I_*}$ and measure time in the angle of the reference rotation. The reference becomes $e^{tJ}p$ at unit angular speed with gravitational coefficient $g$: indeed its original squared angular speed is $I_*^{3/2}/g$. Here $J$ rotates planar vectors through $+\pi/2$ and kills heights. This fixed change of units preserves the orders under study. We use a positive rotation after choosing coordinates.

\newpage

## 4. A scalar identity and its linearization

In these units put $Q(t)=e^{-tJ}q(t)$, let $P=-J^2$ project to the rotation plane and set
$$
 F(Q)=gU(Q)+|Q|^2/2,\qquad
 E=|\dot q|^2/2-gU(q).
$$
Thus $F'(p)=0$. Euler homogeneity gives $I''=4E+2gU$ and therefore
$$
 I''+I=4E+2F(Q). \tag{2}
$$
The equation in the rotating frame is $Q''+2JQ'=P Q+g\nabla U(Q)$. If $H=1+gD^2U_{\rm plane}(p)$ and $A=gG_p$, the two matrices needed below are
$$
 L=P+gD^2U(p)=\operatorname{diag}(H,-A),\qquad
 K=F''(p)=\operatorname{diag}(H,1-A).
$$
Here $1$ in matrices means identity. The height blocks **differ**. In particular a height vibration at frequency one is invisible to the quadratic part of $F$.

Write $v=(\xi,\zeta)$ for a first variation. It satisfies
$$
 \xi''+2J\xi'=H\xi,\qquad \zeta''=-A\zeta .
$$
The planar, centered position space splits into $\langle p,Jp\rangle$ and its four-dimensional orthogonal complement, called the shape space. Both are invariant under $J,H$, since $Hp=3p$ by homogeneity and $HJp=0$ by rotation. On the first space write $\xi=a p+bJp$. Then
$$
 a''-2b'=3a,\qquad b''+2a'=0 .
$$
The exponents there are $0,0,i,-i$. In particular, if $p^T\xi$ vanishes identically only constant phase survives on this space. Center of mass translations and boosts are excluded throughout.

\newpage

## 5. A slice for rotations

Let $x,y$ be the columns of $p$. The height eigenspace of $A$ at one is exactly $\langle x,y\rangle$; all other centered height frequencies exceed one by Sections 10–11. In the noncollinear case put $Z=x-iy$. The frequency-one part of a real height variation has the form
$$
 2\operatorname{Re}\big[(\alpha Z+\beta\overline Z)e^{it}\big].
$$
Indeed the complex amplitude is the projection of $(\zeta(0)-i\zeta'(0))/2$ on this eigenspace. Infinitesimal rigid tilts give arbitrary real linear combinations of $x\cos t-y\sin t$ and $x\sin t+y\cos t$. Thus they remove precisely $\beta$, not $\alpha$. On the horizontal line all frequency-one height motions are tilts.

At the level of initial data impose the linear conditions on the displacement from the reference: zero planar position component on $Jp$, and zero $\beta$ (on the line, zero frequency-one height data). In the plane impose just the phase condition. The conditions have invertible differential on the orbit tangents by the preceding calculation. The implicit function theorem therefore moves nearby initial states into this slice by a small fixed rotation of the entire motion.

The resulting initial displacement has norm $\delta$ comparable to distance from the orbit, using position and rotating-frame velocity. In fact all unit changes and the conversion to rotating velocity are invertible linear maps. The smooth slice projection is locally Lipschitz and takes the orbit to one point, giving the upper comparison; the reverse follows by comparison with that reference point. Compactness and the finite list of orbits give uniform local constants. Distinct compact orbits are separated.

To disprove a claimed local estimate with exponent $k$ one would thus have a sequence in this slice with $\delta_j\downarrow0$, $D_j=o(\delta_j^k)$. After passing to a subsequence the unit displacement converges to a unit vector. Denote its first variation by $v$. Normalization and the small oscillation imply $p^T v(t)=0$ at all observed times. By Section 4 and the slice, its planar component is pure shape.

\newpage

## 6. Separating orders without differentiating noise

Put $\Sigma$ equal to the spectrum of the full centered linear equation in Section 4, including $0$ and $\pm i$. Write $S_m$ for sums of $m$ elements of $\Sigma$ with repetitions, $S_0=\{0\}$. These sets are nested. Expand for initial displacement $\delta h$, with $h$ a bounded vector:
$$
 Q=p+\sum_{a=1}^k\delta^a Q_a(t;h)+O(\delta^{k+1}),
 \quad
 F(Q)=F(p)+\sum_{a=2}^k\delta^a F_a(t;h)+O(\delta^{k+1}).
$$
Analytic dependence away from collisions gives uniform remainders on the fixed interval. The expansion uses straight initial displacements in the ambient centered space; $h$ may vary with $\delta$. At order $a$, both coefficients are finite sums of polynomials in time times exponentials with exponents in $S_a$. Indeed lower orders multiply in the forcing, and solving a constant-coefficient linear equation adds only homogeneous exponents, possibly increasing polynomial degrees. Degrees are uniformly bounded at each fixed order by this recursion.

**Observation.** For the limiting direction in Section 5, $F_a$ has no term outside $S_{a-1}$ for every $2\le a\le k$.

To prove this, test (2) on smooth compactly supported functions $\phi$ of integral zero in the open observing interval. Then
$$
 2\int F(Q_j)\phi=\int (I_j-I_*)(\phi''+\phi)=o(\delta_j^k).
$$
Require $\phi$ also to annihilate all lower-order exponential polynomials, including every degree needed, independently of direction. Divide by $\delta_j^a$ and pass to the limit. The limiting $F_a$ annihilates all such tests, so belongs to the span removed: a linear functional vanishing on the joint kernel factors through the finite list of test pairings. Distinct exponential polynomials are linearly independent on every open interval. This proves the observation even if subleading components of the data decay at fractional rates.

\newpage

## 7. The quadratic test

At order two the same argument removes **only constants**, since $F_1=0$. Hence $2F_2=v^T K v$ is constant. We use bilinear transpose on complexified spaces, with $*$ denoting conjugate transpose.

All shape exponents are simple (Sections 10–11). A mode $u e^{st}$ with $\operatorname{Re}s\ne0$ satisfies
$$
 u^*Hu=(s^2+2i\gamma s)\|u\|^2,\qquad
 u^*Ju=i\gamma\|u\|^2,\quad\gamma\in\mathbb R .
$$
Taking imaginary parts forces $\gamma=-\operatorname{Im}s$, so $u^*Hu=|s|^2\|u\|^2>0$. If any growing modes occur, take the largest real part $\sigma>0$. The coefficient of $e^{2\sigma t}$ in the real quadratic expression is a sum of these positive quantities, with amplitudes included: at that real part only conjugate pairs produce zero imaginary part. The most negative real part works the same way for decaying modes. Both are impossible.

The remaining frequencies are real oscillation frequencies. Apart from frequency one, each positive frequency has just one mode and they are distinct between blocks. Frequency-one heights lie in $\ker K$. At the largest remaining frequency $\nu>1$ the doubled harmonic comes only from the square of its positive component. For a height mode take a real eigenvector; its quadratic coefficient is proportional to $1-\nu^2\ne0$. For a shape mode outside the centered triangle, $u^THu\ne0$ by Sections 10–11. All such shape frequencies exceed one. Repeating removes every mode except frequency-one heights in the square and kite, and all modes on the line.

For the triangle the extra height frequency exceeds both shape frequencies, so the same test removes it. Here the two planar oscillations require a different test. In the planar problem the line, square and kite are already settled: no unit limiting direction remains.

\newpage

## 8. The triangular cubic test

At the centered triangle let $C$ be rotation by a third of a turn combined with the cyclic relabelling fixing $p$. Its fixed planar subspace consists of $p,Jp$ and their linear combinations: the displacement of one outer point determines the other two and the central displacement vanishes. As $C$ commutes with $H,J$, simplicity puts each complex shape mode $u$ in a nontrivial character. Thus $u^THu=0$ by invariance. This explains why the double harmonic cannot expose a single such oscillation.

For $s=i\nu$ at either planar frequency, The certificate in Sections 10–11 verifies $3s\notin S_2$. Of the remaining first-order exponents $0,\pm i,\pm i\nu_1,\pm i\nu_2$, only the triple $(s,s,s)$ sums to $3s$. A homogeneous second-order response multiplied by a first-order term gives an exponent in $S_2$ and cannot change that harmonic. Also $2s\notin\Sigma$, since otherwise $3s\in S_2$.

For a Hermitian-unit planar amplitude $u$, write
$$
 b=gD^3U(p)[u,u,\cdot],\qquad
 w=(4s^2\,1+4sJ-H)^{-1}b/2
$$
in planar coordinates. This is the $2s$ response to that single exponential, with the Taylor factorial included. The coefficient at $3s$ in $F_3$ is the cube of its complex amplitude times
$$
 \kappa=u^T H w+u^T b/6.
$$
The two absolute values are approximately $0.35471$ and $0.16532$, with nonvanishing certified below. Section 6 therefore eliminates both planar modes. This proves the planar lower bound for the triangle and leaves just the possible rocking direction in space for all three noncollinear shapes.

\newpage

## 9. The highest rocking harmonic

We now have just $v=2\operatorname{Re}(\alpha Z e^{it})$ in the height block, where $Z=x-iy$ is embedded with zero planar component. Use $n=4$ for the square and kite and $n=6$ for the triangle. The certificate in Sections 10–11 verifies $ni\notin S_{n-1}$. In particular $mi\notin\Sigma$ for $2\le m\le n$, by adding copies of $i$ (and zero for padding).

The coefficient of $e^{nit}$ in $F_n$ is obtained by using only the positive first-order component and its forced harmonics. Indeed expand the recursion into products, counting first-order factors. Whenever a homogeneous response is used at any order $j\ge2$, it replaces $j$ factors by a single exponent in $\Sigma$. The resulting exponent then lies in $S_{n-1}$. Resonant time polynomials do not change this count. With no such replacement, reaching $ni$ requires $n$ positive signs. Each intermediate positive multiple above one is nonresonant.

For an indeterminate $u$ put $X_1=Z$ and $B_m=p+\sum_{j<m}X_j u^j$. Recursively solve
$$
 (-m^2\,1+2miJ-L) X_m=[u^m]\,g\nabla U(B_m),
 \qquad 2\le m<n .
$$
All coefficients are centered. The full matrices used in the calculation also include the translational blocks, invertible at these harmonics. With this convention the required coefficient is
$$
 \alpha^n\, [u^n]F(B_n).
$$
The last factor is respectively about $0.10550$, $0.15552$ and $-0.28493$. Section 6 forces $\alpha=0$, contrary to a unit direction. This proves the spatial lower bounds. It is essential here to check against **all** lower-order exponent sums, even from modes absent from the limiting first variation.

\newpage

## 10. Finite certificate: geometry and linear modes

The accompanying source **modes.py** uses Arb and Acb balls at 300 bits. For the line, equate the outward Laplacian ratios at $1$ and $s$:
$$
 \tfrac14+(1-s)^{-2}+(1+s)^{-2}
 =\big[(2s)^{-2}+(1+s)^{-2}-(1-s)^{-2}\big]/s .
$$
Clearing positive denominators yields
$s^7+6s^5-s^4+25s^3+2s^2-1=0$. The script brackets a root by signs; classification ensures the shape. For the kite set $\lambda=(G_p p)_{3y}/p_{3y}$ and take the first two horizontal entries of $G_p p-\lambda p$ as the residual $f$. All others then vanish by symmetry and centering. On a box of radius $2^{-160}$ around the computed center, the map $u\mapsto u-M f(u)$ has sup derivative norm below $1/4$ and center offset below a quarter radius. Here $M$ is a fixed invertible approximate inverse. The code uses $D(G_p p)=-D^2U$. This certifies a root without squaring the kite equations.

For a pair of difference $b$ the Hessian block is
$|b|^{-3}(3bb^T/|b|^2-1)$ with opposite off-diagonal sign. Project the standard basis off translations and $p,Jp$, retaining four independent columns $B$. With $B^+=(B^TB)^{-1}B^T$ the shape generator is
$$
 M_s=\begin{pmatrix}0&1\\B^+HB&-2B^+JB\end{pmatrix}.
$$
A numerical eigenbasis supplies only a fixed change of coordinates $V$. In the enclosed similarity $V^{-1} M_s V$ every off-diagonal absolute row sum is below $2^{-90}$. The eight enlarged diagonal boxes are separated by more than $0.1$. Gershgorin gives one simple root in each.

\newpage

## 11. Finite certificate: conclusions

In an orthonormal shape basis the pencil has symmetric stiffness and skew velocity term, so transposition and reality give $s\mapsto-\bar s$ symmetry. For boxes meeting their reflected box, the reflection misses every other box; their roots are purely imaginary. All other boxes have $|\operatorname{Re}s|>0.01$. To recover an eigenvector in the similarity coordinates, set its indexed component to one and solve on the complementary rows. The complementary minor is certified invertible. Transform back and normalize the position part. Extra height frequencies follow from the first two traces of $A$ after removing translation and the known unit eigenvalues.

Rounded diagnostics, with frequencies positive and in units of orbital speed:

$$
\begin{array}{lccc}
 &\text{shape frequencies}&\text{extra heights}& |u^THu|\\ \hline
\text{line}&1.63148,\ 2.10889&1.55080,\ 2.03818&1.9740,\ 3.6830\\
\text{square}&\text{none}&1.21556&-\\
\text{kite}&1.26469&1.59216&0.2070\\
\text{triangle}&0.14306,\ 1.25975&1.59245&0,\ 0
\end{array}
$$

The triangular zeros follow from symmetry. The distances of $3s$ to $S_2$ exceed $0.09$ and $0.59$, respectively; competing surviving triples miss by more than $0.02$ and $0.25$. For the square, kite and triangle the distances of $ni$ to $S_{n-1}$ exceed $0.35,0.12,0.037$, respectively. These are read from ball bounds, not rounded input frequencies.

In Section 9 the powers of squared distances $w$ use $w y'=\gamma w' y$ for $y=w^\gamma$, $\gamma=-1/2,-3/2$, starting with the positive real branch. All contractions are bilinear. The three output moduli exceed $0.1$. The independent floating check uses a complex contour instead of this recurrence.

\newpage

## 12. Why the local exponents are necessary

Take a nonzero transverse linear mode, or real combination with its conjugate, as specified below. Work for fixed time and small real amplitude $\epsilon$. Choose initial position and inertial velocity to match the indicated jets, then impose exactly
$$
 I(0)=I_*,\qquad I'(0)=0,\qquad I''(0)=0 .
$$
Normalize the position, remove radial velocity, and rescale the remaining velocity so $|\dot q|^2=gU$. These analytic operations preserve any orders to which the three conditions already hold. In particular the reference speed is nonzero. Each chosen first variation satisfies the conditions because $p^Tv(t)=0$. The solutions exist over the interval for small enough amplitude by continuous dependence. The initial distance is comparable to $|\epsilon|$ by transversality.

By subtracting (2) at zero,
$$
 (I-I_*)''+(I-I_*)=2\,[F(Q(t))-F(Q(0))]
$$
with zero initial value and derivative. Thus constancy of the Taylor coefficients of $F$ through order $a$ gives $D=O(|\epsilon|^{a+1})$.

* For any entry with $k=2$ take nonzero shape data. There is no linear term in $F$.
* For the planar triangle take just one oscillatory shape mode and its conjugate. Its quadratic contribution is constant by Section 8.
* For the spatial square and kite use $v=\operatorname{Re}(Z e^{it})$ in the heights. Then $Kv=0$. Start with only the linear perturbation before the three corrections. Reflection across the plane is equivalent to changing $\epsilon$ to $-\epsilon$, even after correction. The observable is even in $\epsilon$, so both the second and third orders of its variation vanish.

In the spatial triangle the same choice can be made even flatter by specifying the order-two data. A general choice of these data would not justify the sixth power.

\newpage

## 13. Making the triangle flat through order five

Again take $v=\operatorname{Re}(Z e^{it})$ in the heights. The second-order planar equation has forcing
$$
 f=\tfrac12 gD^3U(p)[v,v,\cdot].
$$
Its pair contribution at the first endpoint is $3g b(v_i-v_j)^2/(2|b|^5)$ for $b=p_i-p_j$. Since $|Z_i-Z_j|=|b|$, the mean force is $3p/4$. The other harmonics are at $\pm2$. Choose the solution $w$ with mean $-p/4$, forced harmonics at $\pm2$ and no free terms. This works since $Hp=3p$ and $2i$ is off the spectrum.

Under the combined symmetry $C$ of Section 8, $Z$ transforms by a nontrivial cube root of unity. Therefore acting by $C$ on $v$ is a time shift of $\pm2\pi/3$. The same holds for $w$ by equivariance and uniqueness of the forced components. The scalar $2p^Tw+v^Tv$ has only frequencies $0,\pm2$ and this shift symmetry. Its mean is zero since the mean of $v^Tv$ is $I_*/2$. Thus it vanishes identically. This is the second-order inertia coefficient, so prescribing $v,w$ and their rotating derivatives already satisfies all three initial conditions through order two.

Apply Section 12 with these jets, preserving reflection parity. At order four the unknown third-order displacement drops out because $Kv=0$; the fourth drops out by stationarity. The coefficient in $F$ is
$$
 \tfrac12 w^T K w+\tfrac12 g D^3U[v,v,w]
       +\tfrac1{24} gD^4U[v,v,v,v].
$$
It has only even frequencies of magnitude at most four and is invariant under the third-turn shift. It is constant. Parity eliminates the fifth order, giving $D=O(\epsilon^6)$ and completing Theorem A.

\newpage

## 14. Two synchronized binaries

Return to $G=1$ and use a planar frame rotating with unknown slow speed $\Omega$ and fast phase $\tau=\ell t/h$, where $h=\sqrt{\rho^3/2}$, $\rho>0$. Take positions
$$
 R/2\pm\rho a/2,\qquad -R/2\pm\rho b/2 .
$$
Here $R,a,b$ are planar functions of $\tau$. Define
$$
 W=\sum_{\sigma,\eta=\pm1}|R+\rho(\sigma a+\eta b)/2|^{-1},
 \quad U=W+\rho^{-1}(|a|^{-1}+|b|^{-1}).
$$
The kinetic metric in these coordinates has coefficients $1,\rho^2/2,\rho^2/2$. Primes now denote fast derivatives. With $e=(1,0)$, put $R=e+h^2 X$; the equations are
$$
 \ell^2 X''+2\ell h\Omega J X'-\Omega^2 R=W_R,
$$
$$
 \ell^2 a''+2\ell h\Omega J a'-h^2\Omega^2 a
 =-a/|a|^3+\rho W_a
$$
and likewise for $b$. Subscripts on $W$ indicate gradients before imposing any symmetry.

Require $X$ to have period $\pi/2$, $a(\tau+\pi)=-a(\tau)$ and $b(\tau)=a(\tau+\pi/2)$. A quarter shift takes $(a,b)$ to $(b,-a)$, preserving $W$, so the equation for $b$ follows. Require reflection parity: the first coordinate even and the second odd in $\tau$. This is consistent for $b$ by antiperiodicity. The equations preserve this parity since reflection anticommutes with $J$.

This is a specific two-cluster construction. The gravitational case of the carousel theorem in [4, Section 3, condition C0] splits a single body. We give the persistence argument for our two simultaneous splits.

\newpage

## 15. Existence of the two-pair branch

Write $a=e^{\tau J}y$, $\mu=\ell+h\Omega$. Then $y$ has period $\pi$ and reflection parity, and satisfies
$$
 \ell^2 y''+2\ell\mu Jy'-\mu^2 y+y/|y|^3
      =\rho e^{-\tau J}W_a. \tag{3}
$$
Fix the means of $X$ and $y$ to be $0$ and $e$ respectively. Use $\sqrt\rho$ as parameter, so all expressions are analytic at zero (continue $h$ as the signed cubic). Work on the periodic $H^2$ spaces of these symmetries with the indicated means, mapping into $L^2$ with the same symmetries and free means. Composition is analytic near the solution since denominators stay away from zero, with internal distances already factored out.

At zero the solution is $X=0$, $\Omega=2$, $y=e$, $\mu=1$. The outer derivative in $(X,\Omega)$ is
$$
 \Delta X''-4\Delta\Omega\,e
$$
and is invertible since the only allowed mean is horizontal. The inner derivative on $(Y,\lambda)=(\Delta y,\Delta\mu)$ is
$$
 Y''+2JY'-3ee^T Y-2\lambda e .
$$
Again the mean determines the scalar, and the nonconstant modes are $(A\cos m\tau,B\sin m\tau)$ for positive even $m$, with matrix
$$
 M_m=\begin{pmatrix}-m^2-3&-2m\\-2m&-m^2\end{pmatrix},
 \qquad \det M_m=m^2(m^2-1).
$$
The missing $m=1$ would cause a Kepler degeneracy. The inverses decay as $O(m^{-2})$. There are no cross derivatives between the two blocks at zero. The analytic implicit function theorem gives a genuine branch with $\ell\to1$, not just a formal expansion.

\newpage

## 16. Which terms survive the quarter shift?

Expand $W=W_0+\rho^2 W_2+\rho^4 W_4+O(\rho^6)$ at fixed arguments. Odd terms vanish by sign summation, $W_0=4/|R|$, and
$$
 W_2=\tfrac12(a^T D^2 f(R)a+b^T D^2 f(R)b),
 \qquad f(R)=1/|R|.
$$
At $R=e$, $a_0=e^{\tau J}e$, $b_0=Ja_0$, this expression and its $R$ gradient are constant since $a_0 a_0^T+b_0 b_0^T=1$.

Here and below errors are uniform in phase. Equation (3) and the bounded inner inverse give $y-e,\mu-1=O(\rho^3)$ since $\rho W_a=O(\rho^3)$ and the unforced circle solves (3) for any nearby $h,\Omega$ at $\mu=1$. The outer equation gives $\Omega-2=O(\rho^2)$ using the bounded outer inverse. Its nonconstant part gives $X=O(\rho^4)$: the $R$ dependence costs $O(h^2\|X\|)$ and is absorbed; the quadratic term's variation from the inner correction is $O(\rho^5)$. These estimates hold in the domain norms of Section 15.

For (3) project onto modes $m\ge4$. The linear operator about $e$ with the actual constant $\ell,\mu$ preserves frequencies and differs from that of Section 15 by $O(h+\rho^3)$. Its projected inverse remains bounded. Nonlinear remainders in $y-e$ are $O(\rho^6)$. The quadratic interaction contributes
$$
 \rho^3 e^{-\tau J}D^2f(e)e^{\tau J}e+O(\rho^6),
$$
with only modes zero and two in the displayed term. Therefore at order $\rho^5$ in the high modes only the force from $W_4$ at the unperturbed circles can contribute. Multiplying its response by the small change of linear operator costs $o(\rho^5)$.

\newpage

## 17. Calculating the surviving signal

On the two circles the four cross offsets $(\sigma a_0+\eta b_0)/2$ have length $1/\sqrt2$ and angles $\tau+\pi/4$ modulo $\pi/2$. The fourth Legendre polynomial has coefficient $35/64$ on $\cos(4\theta)$ at argument $\cos\theta$. Thus the nonconstant part of $W_4$ is $c\cos4\tau$ with $c=-35/64$.

The components of $e^{-\tau J}(W_4)_a$ have degree at most four in the sines and cosines. Their fourth harmonics equal half those of the simultaneous radial and angular derivatives: the $b$ contributions are quarter shifts of the $a$ contributions. Scaling both vectors gives $4W_4$, turning both gives $dW_4/d\tau$. Hence the fourth mode in $y$ is
$$
 \rho^5(A\cos4\tau,B\sin4\tau)+o(\rho^5),\qquad
 M_4\binom{A}{B}=\binom{2c}{-2c},
 \qquad A=7/64,\quad B=-63/512 .
$$
Higher modes together are $o(\rho^5)$ by Section 16. In the internal potential the two copies cancel mode two; the linearized reciprocal radius supplies $-2A\rho^4\cos4\tau$. The quadratic error is $O(\rho^5)$ after division by $\rho$. Consequently, subtracting phase averages,
$$
 U-\langle U\rangle=-\tfrac{49}{64}\rho^4\cos4\tau+o(\rho^4).
$$
Since $I$ is periodic, $\ell^2 I''/h^2=2(U-\langle U\rangle)$ in fast time by the virial identity. Invert the second derivative on mean-zero periodic functions to obtain
$$
 I-\langle I\rangle=\tfrac{49}{1024}\rho^7\cos4\tau+o(\rho^7).
$$

\newpage

## 18. Returning to the observing interval

One can also compute the coefficient directly. In $X$ the radial fourth harmonic of the forcing is $-5c\rho^4\cos4\tau$ by degree $-5$ in the outer separation. The leading operator is the second derivative. Using
$$
 I=|R|^2+\tfrac{\rho^2}2(|a|^2+|b|^2)
$$
gives the same coefficient $5c/16+2A=49/1024$. The factor $2h^2=\rho^3$ is needed for the outer contribution.

All four cross distances tend uniformly to one, and each internal distance is $\rho(1+O(\rho^3))$. Internal relative speeds grow as $\rho/h$, so the initial distance to the compact rotation set exceeds one for small $\rho$. To enforce $I(0)=1$ use the Newtonian rescaling $q(t)\mapsto b q(t/b^{3/2})$ with $b=I(0)^{-1/2}\to1$. For every fixed $T>0$ the interval contains complete fast periods for small $\rho$. Hence $r\sim\rho$ and $D/r^7\to49/512$, proving Theorem B. In particular any constant in (1) is at most $49/512$.

**A caution about numerical tests.** A Fourier truncation of this branch at moderate separations suggests a zero of the fourth harmonic near $\rho=0.175723$. At that tuning, two truncations still give approximately $5.39\cdot10^{-7}$ for the peak-to-peak inertia divided by $\rho^7$ in the original branch units. This is a diagnostic, with no interval enclosure for the orbit or its tail. Vanishing of one harmonic is not a counterexample, and a small nonzero value at fixed separation is not a sequence with quotient tending to zero.

\newpage

## 19. Reduction to finitely many derivatives

Suppose every constant-inertia solution on an open interval is a relative equilibrium. We prove Theorem C. It suffices to consider $D\le1$, since at zero $\sum_{i<j}|q_i-q_j|^2=4$, so $r\le\sqrt{2/3}$. On the interval $I\le2$ and
$$
 I(T)+I(-T)-2I(0)\ge4ET^2
$$
by $I''=4E+2U$. Thus $E\le1/(2T^2)$ and $|\dot q|^2\le T^{-2}+12/r$ everywhere. For $r$ bounded below this gives compactness of data and trajectories, with collision-free limits by continuous dependence. Theorem A and the exact hypothesis then give the bound with $d^6$ on each such region, by compactness away from the rotation set.

For small $r$ at fixed $T$, it suffices to bound $D$ itself below by a power of $r$. For the derivative argument use only the time **at which the minimum separation is attained**, not necessarily time zero. The states there have $I\in[1-D,1+D]$. Take $D\le1/2$, so the size is in $[1/2,3/2]$. A rotation with inertia in this range has separation bounded below by an absolute constant by scaling Section 3.

Introduce six reciprocal distances $u_{ij}$. Their derivatives are
$$
 \dot u_{ij}=-u_{ij}^3(q_i-q_j)^T(\dot q_i-\dot q_j).
$$
Together with velocities and accelerations this gives a polynomial vector field. All successive time derivatives of $I$ are polynomials on this enlarged space. By the ascending chain condition for polynomial ideals, there is a fixed $N$ such that vanishing of derivatives $1$ through $N$ implies vanishing of every positive derivative.

\newpage

## 20. From derivatives to oscillation

At fixed small $r>0$ take all centered states with inertia in $[1/2,3/2]$, minimum distance exactly $r$, squared speed at most $13/r$ and true reciprocal distances. These include the states of interest at closest approach for $r\le T^2$. This is a compact semialgebraic family at fixed $r$, nonempty for small $r$ (place two points very close and two farther away). By analyticity and the exact hypothesis no common derivative zero through $N$ exists there for small $r$.

The minimum of $\max_{1\le j\le N}|I^{(j)}|$ is positive and semialgebraic as a function of $r$ by projection. Hence it exceeds $c r^b$ for some fixed $b\ge0$. For instance its graph satisfies a nonzero polynomial equation: in a quantifier-free description each nonempty sign cell of the graph has a polynomial equality since the graph has no interior. Multiply these polynomials, remove powers of the value variable, and compare the nonzero constant term with all higher terms when the value is at most one.

On the observed orbit the enlarged variables are bounded by $C/r$ for small $r$. Therefore $|I^{(N+1)}|\le C' r^{-m}$ for some fixed $m$. At the minimizing time $t_*$, one side has length at least $T$. Use that side and sample the difference $I-I(t_*)$ at $N$ points with offsets $\pm j h$, $1\le j\le N$, of the same sign, $h=r^{b+m+1}$ (increase $m$ to be nonnegative). Taylor expansion and the fixed invertible Vandermonde system give
$$
 |I^{(j)}(t_*)|h^j\le C_N(D+C'r^{-m}h^{N+1}).
$$
The left side for some $j$ is at least $c r^b h^N$. Absorb the error. This gives a power independent of $T$. Conversely any such bound rules out nonrigid constant inertia by recentering time, normalizing size and taking a shorter interval. This proves Theorem C.

\newpage

## 21. Status, references and verification

The new question is the joint lower bound (1). The usual Saari question concerns exact constancy. The planar four-body listings PC-680 and frontier-saari-4body (no. 102) do not specify this spatial quantitative estimate. Mitra and Cao [3] report a planar equal-mass proof; no step here uses their global conclusion. An earlier general proof claim [5] is marked withdrawn and incomplete. We found no resolution of (1) in the searches described in the guide. This search has date and indexing limits.

[1] A. Albouy, “Symétrie des configurations centrales de quatre corps,” C. R. Acad. Sci. Paris Sér. I Math. 320 (1995), 217–220; “The symmetric central configurations of four equal masses,” Contemp. Math. 198 (1996), 131–135.

[2] X. Huangfu and H. Shen, [Planar central configurations of four equal masses: classification and Morse indices](https://arxiv.org/abs/2611.06465v1), Theorem 1.1 at force exponent three.

[3] A. Mitra and P. M. Cao, [Saari's conjecture for four equal masses in the plane](https://arxiv.org/abs/2612.01111v2), especially the introduction and Appendix A.4–A.6.

[4] M. Fontaine and C. García-Azpeitia, [Braids of the N-body problem II: carousel solutions by cabling central configurations](https://arxiv.org/abs/2106.02071v1), especially Section 3 and Theorem 3.9. [Published article](https://doi.org/10.1007/s00526-022-02243-2).

[5] P. Tibboel, [A proof of Saari's conjecture](https://arxiv.org/abs/2212.09718), withdrawal notice and version history.

**Reproduction.** The ball checks in Sections 3–11 use **modes.py**. The separate **independent.py** differentiates the force numerically and samples complex circles. **pairs.py** compares rational coefficients and probes truncated two-pair equations. Only the ball checks enter the local proof; the branch proof uses no numerical orbit. See the guide for dependencies, diagnostics, tools and limitations.
