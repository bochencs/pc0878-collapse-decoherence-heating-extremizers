# Finite-split decoherence and trace heating

## 1. Normalization

Consider a fixed-orientation rigid body of mass $M>0$ under isotropic, translation-invariant collapse noise. Only the noise contribution to the motion of the center of mass is considered. In the mass-density double commutator, the Fourier component of the rigid density is $M\phi(k)e^{ik\cdot X}$; pairing opposite wave vectors combines the two cross terms into the kick below. Include any smearing in the spectrum only once.

Let $p=\rho/M$ be a probability measure on three-space, $\phi(k)=\int e^{ik\cdot x}dp(x)$. Take a finite positive rotation-invariant Bochner measure $\nu$ with $0<m_2<\infty$, $m_j=\int |k|^j d\nu$. Discard the irrelevant origin atom. Fix split $de_z$, $d>0$. For symmetric Markovian rigid translations the generator integrates $e^{ik\cdot X}\sigma e^{-ik\cdot X}-\sigma$ against $M^2|\phi|^2d\nu$, with coupling absorbed in $\nu$. Taking position matrix elements and shifting momentum by $\hbar k$ gives

$$\Gamma=M^2\int(1-\cos dk_z)|\phi|^2d\nu,\qquad D=\tfrac12\hbar^2 M^2\int |k|^2|\phi|^2d\nu.$$

Use $Q=3\hbar^2\Gamma/(d^2D)$ for $D>0$. This is a heating-weighted mean of $f(k)=3(k_z/|k|)^2\operatorname{sinc}^2(dk_z/2)$, with unnormalized sinc. This excludes friction, colored noise, internal excitations and separate Gaussian Brownian generators. Bochner positivity alone does not guarantee finite heating. No rotational or radiation rate follows from this COM generator alone.

### What the trace measures

For clarity, the denominator in both theorems is **half the trace of the 3D center-of-mass momentum second-moment growth**. For states with finite second moments the odd terms in the momentum shift integrate to zero, so

$$D_{ij}=\tfrac12\partial_t\langle P_iP_j\rangle=\tfrac{\hbar^2 M^2}{2}\int k_i k_j |\phi|^2d\nu,\qquad D=D_{\mathrm{heat}}=\operatorname{tr}D_{ij}=\tfrac12\partial_t\langle\mathbf P^2\rangle.$$

Raw second-moment growth is $2D$ and kinetic heating power is $D/M$. By dominated convergence $\Gamma/d^2\to D_{zz}/\hbar^2$ as $d\to0$; the tensor need not be isotropic.

**Single-mode counterexample.** For any CSL mass measure in a plane transverse to the split, $|\phi|^2$ is independent of $k_z$. Gaussian separability cancels the positive transverse Fourier integral from the longitudinal ratio. Under the normalized axial Gaussian, $\mathbb E k_z^2=1/(2\ell^2)$ and $\mathbb E\cos(dk_z)=e^{-d^2/(4\ell^2)}$. Hence a point, a disk and an equilateral triangle all give

$$\frac{\Gamma}{D_{zz}}=\frac{4\ell^2}{\hbar^2}\left(1-e^{-d^2/(4\ell^2)}\right).$$

There is no unique transverse maximizer for this single mode.

## 2. Unrestricted exact endpoints, including spectral gaps

Let $a=\inf(\operatorname{supp}\nu_{\rm rad}\cap(0,\infty))$, where the radial measure is the pushforward under $k\mapsto |k|$. Ignore the origin itself even when it is a limit point: positive radii approaching zero give $a=0$, whereas an isolated atom at zero cannot close a gap. Then over all bodies with positive heating,

$$\inf Q=0,\qquad \sup Q=3\left[\frac{\sin(\min(da/2,\pi/2))}{da/2}\right]^2,$$

using the continuous value 3 at zero. **Neither is attained.** At fixed radius $r$, maximize $\sin^2(dru/2)$ for $|u|\le1$. The resulting envelope decreases with $r$ (sinc decreases up to $\pi/2$, then the envelope scales as $r^{-2}$). Both extreme angular level sets have uniform surface measure zero at every positive radius. Weighting by a bounded form factor cannot create atoms there.

For sharpness take a Gaussian body with $|\phi|^2=\exp[-b^2r^2-T^2r^2(1-(\hat k\cdot v)^2)]$, $v$ a unit vector. At fixed $b>0$ send $T\to\infty$. With $s=T^2r^2$, the angular normalization multiplied by $s$ is

$$s\int_0^1 e^{-s(1-u^2)}du=\int_0^s e^{-2y+y^2/s}dy\to1/2,$$

bounded by 1 by comparison with $e^{-y}$. The same substitution for a continuous even angular test inserts its value at $v$ in the limit. Multiplying numerator and denominator by $T^2$ thus cancels $r^2$ and permits dominated convergence against the finite radial pushforward of $\nu$. The limiting quotient averages $f(rv)$ with radial weight $e^{-b^2r^2}d\nu_{rad}$. As $b\to\infty$ this concentrates at $a$: compare the tail above $a+\epsilon$ with the positive mass below $a+\epsilon/2$. Choose $v\perp e_z$ for zero or $|v_z|=\min(1,\pi/(da))$ for the supremum (1 at zero). A diagonal sequence suffices. Each Gaussian can be truncated and renormalized with arbitrarily small quotient error by dominated convergence. Even a fixed positive density cap at fixed mass is possible along this sequence since the peak tends to zero.

Thus for CSL and Gaussian-regularized DP the sharp open interval for $\Gamma/D$ has endpoints $0,d^2/\hbar^2$. A bound on heating alone gives no positive geometry-free floor for the ratio. The sequences need not retain appreciable absolute signal.

To see that the entire open interval occurs, bracket any target by two such bodies and mix their probability measures as $(1-s)p_0+sp_1$, $0\le s\le1$. The form factor is affine in $s$, so both integrals are continuous quadratics. For CSL and Gaussian DP every mixture has positive heating: its form factor is continuous and equals one at zero, and arbitrarily small positive radii carry spectral mass. Apply the intermediate value theorem to the quotient, not a linear interpolation of its values.

## 3. Diameter theorem: a pair versus a triangle

Assume $m_6<\infty$, put $A=m_4/m_2$, $B=m_6/m_2$, $S=L^2>0$, and impose

$$\max(S,d^2) B/A\le 1/2.$$

For pair differences write $t=|x_\perp-y_\perp|^2$, $z=(x_3-y_3)^2$. Write $E$ for spectral averaging against $r^2d\nu/m_2$, $u=k/r$, $C_j(w)=\cos(k_j\sqrt w)$, $W=3u_3^2\operatorname{sinc}^2(dk_3/2)$. Define

$$N(t,z)=E[W C_1(t)C_3(z)],\qquad H(t+z)=E[C_1(t)C_3(z)].$$

By reflection and rotation symmetry $Q=\mathbb E_p N/\mathbb E_p H$ for two independent draws. Among all supports of diameter at most $L$ the **exact bounds** are

$$\frac{N(0,0)+N(0,S)}{1+H(S)}\le Q\le\frac{N(0,0)+2N(S,0)}{1+2H(S)}.$$

The only minimizers are equal masses separated by $L$ along the split. The only maximizers are equal masses on an equilateral triangle of side $L$ perpendicular to the split, modulo translations and axial symmetries. For ordinary volume densities these are strict infimum/supremum bounds: shrink the configurations then replace atoms by sufficiently small balls. This approximation does not preserve a common density cap.

### Proof of projection and curvature estimates

Here $\mathbb E_p$ averages over $p\otimes p$. Expanding $|\phi|^2$ gives the cosine of the pair difference after integration; rotate its transverse component onto axis 1 and reflect to remove the sine product. Outside the window nonnegativity refers to the **integrals**, not each pair contribution. For instance the CSL heat kernel in Section 4 changes sign.

Use $A^2\le B$, $1-\operatorname{sinc}^2(x/2)\le x^2/12$ (integrate $1-\cos$ against the difference of two independent unit uniforms). Angular moments $E_u[u_1^{2i}u_3^{2j}]=(2i-1)!!(2j-1)!!/(2i+2j+1)!!$ follow by factoring independent standard Gaussians into radius and direction. Thus $1\ge H\ge1-AS/6$, $1\ge N\ge1-A(d^2/20+3S/10)$ by $1-ab\le(1-a)+(1-b)$ for factors in $[-1,1]$. All candidate quotients $c$ lie in $[33/40,12/11]$.

For $F=N-cH$, uniformly on the triangle $t+z\le S$,

$$F_t\ge -A/10+c(A/6-BS/60),\quad -F_z\ge 3A/10-B(d^2/56+S/28)-cA/6.$$

Indeed $C_j'=-k_j^2\operatorname{sinc}(k_j\sqrt w)/2$, $|C_j''|\le k_j^4/12$ by integrating cosine on the unit interval to represent sinc. Use radiality for $H'$, with $H'(0)=-A/6$, $|H''|\le B/60$. For $-N_z$ the loss from $3A/10$ is bounded by averaging

$$\tfrac32 u_3^2 k_3^2(d^2 k_3^2/12+z k_3^2/6+t k_1^2/2),$$

giving coefficients $1/56,1/28,3/140$ times $B$. The transverse derivative uses $W\le3u_3^2$ directly. The same second derivative bound gives

$$|F_{tt}|\le B(1/140+c/60),\qquad |F_{zz}|\le B(1/28+c/60).$$

All differentiations are dominated by the stated moments. Hence projecting onto the transverse plane increases $F$ and projecting onto the axis decreases it, strictly for any removed nonzero component. Projection preserves the diameter cap. For maximization take $g(w)=F(w,0)$ in dimension 2; for minimization maximize $g(w)=-F(0,w)$ in dimension 1. In both cases $g'\ge h>0$, $|g''|\le K$, with $h-KS/2$ at least $2993A/123200$ and $6A/77$, respectively, by substitution.

Explicitly, the sinc loss bound gives $H\ge11/12$ and $N\ge1-A(d^2/20+t/10+3z/10)\ge33/40$ using $AS,Ad^2\le1/2$. In the axial derivative use $1-\operatorname{sinc} x\le x^2/6$ and charge the larger of the two spatial coefficients to $S$. The resulting uniform constants are:

| Objective | $h/A$ | $K/B$ | lower bound for $(h-KS/2)/A$ |
|---|---:|---:|---:|
| $F(w,0)$ | $49/1600$ | $39/1540$ | $2993/123200$ |
| $-F(0,w)$ | $563/6160$ | $83/1540$ | $6/77$ |

Fix $c$ at the proposed endpoint **before** projection. Deleting the axial component gains at least $(563/6160)A\mathbb E_p z$ in mean $F$; deleting the transverse component gains at least $(49/1600)A\mathbb E_p t$ in mean $-F$. Equality requires the deleted coordinates to be constant almost surely, removable by translation.

### Nonlinear simplex step

The variance bound goes back to Jung's enclosing-ball theorem and the work of Lim and McCann. The fourth-moment mechanism is also prior work: Davies, Lim and McCann (arXiv:2107.11718, Theorem 2.4(ii); see also arXiv:2109.07091) give the quartic–quadratic minimum $-q/4$ in the normalization below. Minimizing $b^4\mathbb E U^2/4-b^2m/2$ over dilations $b$ gives $\mathbb E U^2\ge m^2/q$ for $m>0$. We derive it directly to show how the hard diameter cap gives a strict chord deficit after anisotropic projection.

In dimension $n$ let $Y,Y'$ be iid centered projected positions, $U=|Y-Y'|^2$, $m=\mathbb E U$, $q=n/(n+1)$. Expanding with covariance $V$ gives

$$\mathbb E U^2=2\mathbb E|Y|^4+2(\mathrm{tr}V)^2+4\mathrm{tr}(V^2)\ge m^2/q.$$

Since $U\le S$, $m\le qS$ and $\mathbb E[U(S-U)]\le (m/q)(qS-m)\le S(qS-m)$. Linear interpolation bounds $g(U)$ above by its endpoint chord plus $KU(S-U)/2$ (subtract the correction to obtain a convex function). Consequently

$$\mathbb E g(U)\le(1-q)g(0)+qg(S)-(h-KS/2)(qS-m).$$

Equality at the simplex value requires $m=qS$, hence every support distance is zero or $L$ by continuity. There are at most $n+1$ equidistant points by the rank of their edge Gram matrix; $1-\sum p_i^2=q$ forces exactly $n+1$ equal weights. Taking $c$ to be the corresponding displayed endpoint makes the simplex expectation zero. Strict projection and positivity of the denominator finish the proof.

## 4. Gaussian kernels

In three dimensions the radial volume element contributes $4\pi r^2dr$. Integrating $r^j e^{-\ell^2r^2}$ on the positive half-line gives $\Gamma((j+1)/2)/(2\ell^{j+1})$ (Euler gamma function). Thus in CSL, DP order, $m_2/m_0$ is $(3,1)/(2\ell^2)$ and $A$ is $(5,3)/(2\ell^2)$.

For spectral densities proportional to $e^{-\ell^2r^2}$ (CSL) or $r^{-2}e^{-\ell^2r^2}$ (DP) against volume, radial Gaussian integration gives $B/A=7/(2\ell^2),5/(2\ell^2)$ respectively. Thus the sufficient windows are $\max(L,d)\le\ell/\sqrt7,\ell/\sqrt5$. The normalized transforms at radius $x$ are $e^{-x^2/(4\ell^2)}$ and $\sqrt\pi\ell\,\mathrm{erf}(x/(2\ell))/x$ (value 1 at zero), from angular sinc integration. For either transform $J$, evaluate $N$ by subtracting the average of $J$ at the two shifted distances from $J$ at the original distance and multiplying by $6m_0/(d^2m_2)$; $H=-m_0\Delta J/m_2$ with the Laplacian acting in three-space.

In detail, put $x=\sqrt{t+z}$ and $x_\pm=\sqrt{t+(\sqrt z\pm d)^2}$. Multiplication by $\cos(dk_3)$ averages the two spatial shifts, while $|k|^2$ acts as the negative Laplacian. Thus

$$N(t,z)=\frac{6m_0}{d^2m_2}\left[J(x)-\frac{J(x_+)+J(x_-)}2\right],\qquad H(x^2)=e^{-x^2/(4\ell^2)}\begin{cases}1-x^2/(6\ell^2)&\text{CSL},\\1&\text{DP}.\end{cases}$$

For DP the identity $J(x)=\int_0^1 e^{-s^2x^2/(4\ell^2)}ds$ follows by substitution in the error function. This is the Gaussian mixture used in the discrete regression; the continuous bodies are evaluated separately in Fourier space.
