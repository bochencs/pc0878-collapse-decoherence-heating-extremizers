# PC-878 · Decoherence versus center-of-mass trace heating

Which mass distribution loses the most interferometric contrast per unit of momentum diffusion? For a fixed-orientation rigid body, a fixed isotropic translation-invariant collapse spectrum and a finite split $de_z$, the answer depends on the allowed diameter. **Without a size constraint neither endpoint is attained.** Within the diameter window below, an equal-mass pair along the split minimizes the ratio and an equal-mass equilateral triangle transverse to it maximizes it.

## Observable

Let $\Gamma$ be the noise-induced decay rate of spatial coherence. The denominator is **half the trace of the 3D center-of-mass momentum second-moment growth**:

$$D=D_{\mathrm{heat}}=\operatorname{tr}D_{ij}=\tfrac12\partial_t\langle\mathbf P^2\rangle,\qquad Q=\frac{3\hbar^2\Gamma}{d^2 D}.$$

For mass $M$, the raw second-moment growth is $2D$ and the kinetic heating power is $D/M$. Neither is the total microscopic energy production. Isotropic noise does not imply isotropic diffusion for a nonspherical body.

**Why one mode is different.** For any CSL mass distribution in a transverse plane, Gaussian separability cancels the transverse Fourier factor from $\Gamma/D_{zz}$. A point, a disk and an equilateral triangle all give

$$\frac{\Gamma}{D_{zz}}=\frac{4\ell^2}{\hbar^2}\left(1-e^{-d^2/(4\ell^2)}\right).$$

There is no unique transverse maximizer for longitudinal diffusion alone. A one-axis force measurement cannot simply replace the trace.

## Exact results

For a finite positive isotropic kick measure with finite nonzero second moment, let $a$ be the infimum of its **positive** radial support, ignoring zero even when it is a limit point. Over all mass probability measures with $D>0$, put $x=da/2$. Then

$$\inf Q=0,\qquad \sup Q=3\left(\frac{\sin(\min(x,\pi/2))}{x}\right)^2,$$

with supremum 3 at $x=0$. In continuous spontaneous localization (CSL) and Gaussian-regularized Diósi–Penrose (DP) noise, the range of $\Gamma/D$ is exactly $(0,d^2/\hbar^2)$. Approaching an endpoint need not preserve a detectable signal.

Now impose support diameter at most $L>0$. Write $m_j=\int |k|^j d\nu(k)$. For finite $m_6$ and $\max(L^2,d^2)m_6/m_4\le1/2$, the pair separation and triangle side are both exactly $L$. These are the only extremizers up to translations and symmetries preserving the split axis. The [proof](PROOF.md) gives the exact endpoint formulas, including the spectral-gap construction and equality cases.

| Spectrum against three-dimensional volume | Sufficient closed window |
|---|---|
| CSL: $e^{-\ell^2 r^2}$ | $\max(L,d)\le\ell/\sqrt{7}$ |
| Gaussian DP: $r^{-2}e^{-\ell^2 r^2}$ | $\max(L,d)\le\ell/\sqrt{5}$ |

Here $r$ is wave-number magnitude and overall coupling cancels. Ordinary volume densities can approach but cannot attain the atomic bounds. This conditional mathematical-physics theorem does not optimize density-capped solids or solve the constrained problem for arbitrary diameters outside these windows. It neither tests macrorealism or Leggett–Garg inequalities nor experimentally adjudicates PC-878, *Macroscopic persistence of quantum superpositions versus objective collapse and macrorealism*.

## Reproduce

With Python 3, NumPy and SciPy installed, run from this directory:

```sh
python certify_pc0878.py
shasum -a 256 -c SHA256SUMS.txt
```

Exact fractions check the spherical moments, dimension identity and six slope, curvature and deficit constants. The numerical checks use $\ell=1$ and the following rounded $Q$ values:

| Model | $L=d$ | Pair | Triangle |
|---|---:|---:|---:|
| CSL | 0.375 | 0.9603231268 | 0.9980365885 |
| CSL | $1/\sqrt{7}$ | 0.9597143676 | 0.9980052137 |
| DP | 0.4375 | 0.9677085386 | 0.9984063770 |
| DP | $1/\sqrt{5}$ | 0.9663133983 | 0.9983347861 |

Each case tests a point, 181 inclinations each of the pair and triangle, 100 regular-tetrahedron orientations, an octahedron and 1,700 seeded clouds of 4–20 points. Independent Fourier quadrature checks a shell, solid ball and disks perpendicular and parallel to the split. Orders 16 and 32 must agree within $2\times10^{-13}$; the bound tolerance is $2\times10^{-12}$. These are regression tests, not a numerical proof.

## Prior work and scope of attribution

Identifiers below refer to arXiv records. The literature comparison is nonexhaustive; priority remains open.

- **Closest ratio comparison.** Davila & Milburn, *Geometry-Only CSL/DP Ratios and the Nonuniqueness of Decoherence Kernels* (arXiv:2608.05972), compare CSL contrast with DP contrast. Here the same fixed spectrum supplies both finite-split interferometric contrast loss and trace heating. The kick representation is not claimed as new.
- **Rigid bodies and design.** Ferialdi & Bassi (arXiv:2006.09013) give the exact rigid-body CSL reduction. Vinante et al. (arXiv:2002.09782) use layered force sensors; Altamura et al. (arXiv:2402.13057) optimize rotational noise. Neither observable is the trace quotient.
- **Smearing.** Piccione (arXiv:2511.00644v2, *Phys. Rev. A* **113**, 062211, 2026) optimizes noise smearing for energy increase. Piccione (arXiv:2602.19377) studies measurement and feedback smearings in gravitational Poissonian spontaneous localization (GPSL). Here the body varies, not the noise profile.
- **Geometry.** Jung's enclosing-ball theorem (1901) and Lim & McCann (arXiv:1907.13593, arXiv:2001.11851) underlie the isodiametric variance bound and simplex rigidity. Davies, Lim & McCann (arXiv:2107.11718, Theorem 2.4(ii), and arXiv:2109.07091) supply the quartic interaction framework. The fourth-moment inequality $\mathbb E[U^2]\ge m^2/q$ is not new. The extra steps here combine the hard diameter cap, a strict chord deficit and anisotropic projection for the finite-split quotient.
- **Collapse and macroscopicity.** Bassi, Lochan, Satin, Singh & Ulbricht (arXiv:1204.4325) review collapse phenomenology; Nimmrichter & Hornberger (arXiv:1205.3447) develop a macroscopicity measure for mechanical superpositions.
- **Mechanical tests.** Nimmrichter, Hornberger & Hammerer (arXiv:1405.2868) and Bahrami et al. (arXiv:1402.5421) analyze optomechanical tests. Carlesso & Donadi (arXiv:1907.12460) and Carlesso, Donadi, Ferialdi, Paternostro, Ulbricht & Bassi (arXiv:2203.04231) review experimental constraints. Donadi et al. (arXiv:2111.13490) constrain gravity-related collapse via radiation, a different observable.
