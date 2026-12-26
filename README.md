# Local Transmission Problem with Sign-Changing Coefficients

How does the coefficient contrast influence the solution near the critical value?

In this repository, we investigate the numerical behavior of a scalar elliptic transmission problem with sign-changing coefficients across a flat interface. The problem is motivated by electromagnetic transmission between dielectrics and metamaterials.

The numerical method is implemented in Python.

## Mathematical Model

We consider the local transmission problem

$$
\begin{cases}
-\operatorname{div}(\sigma\nabla u)=f & \text{in }\Omega,\\
u=0 & \text{on }\partial\Omega,
\end{cases}
$$

where

$$\Omega=(-1,1)\times(0,1),\qquad
\Omega_1=(-1,0)\times(0,1),\qquad
\Omega_2=(0,1)\times(0,1).$$

The interface is $\Gamma=\{0\}\times(0,1)$, and the coefficient is defined by

$$
\sigma(x,y)=
\begin{cases}
\sigma_1=1 & \text{in }\Omega_1,\\
\sigma_2=\kappa<0 & \text{in }\Omega_2.
\end{cases}
$$

The contrast is $\kappa=\sigma_2/\sigma_1$. We choose the source term

$$
f(x,y)=
\begin{cases}
\sin(\pi y) & \text{in }\Omega_1,\\
0 & \text{in }\Omega_2.
\end{cases}
$$

The weak formulation enforces continuity of the solution and of the normal flux across the interface. In this symmetric configuration, the critical contrast is $\kappa=-1$.

## Numerical Method

The weak formulation is to find $u\in H_0^1(\Omega)$ such that

$$
\int_\Omega \sigma\nabla u\cdot\nabla v\,dx\,dy
=\int_\Omega fv\,dx\,dy
\qquad\forall v\in H_0^1(\Omega).
$$

We use a conforming $Q_1$ finite element method on a structured rectangular mesh aligned with the interface. The discrete system takes the form

$$
(A_1+\kappa A_2)U=F,
$$

where $A_1$ and $A_2$ are the stiffness contributions of the two subdomains. The element integrals are evaluated exactly, and the sparse linear system is solved for each noncritical contrast.

### Simulation Parameters

| Parameter | Value |
|---|---|
| Spatial dimension | 2 |
| Domain | $(-1,1)\times(0,1)$ |
| Interface | $x=0$ |
| Boundary conditions | Homogeneous Dirichlet |
| Positive coefficient | $\sigma_1=1$ |
| Negative coefficient | $\sigma_2=\kappa$ |
| Contrast range | $-1.9\leq\kappa\leq-0.1$ |
| Mesh | 80 × 40 rectangular elements |
| Mesh size | $h=0.025$ |
| Finite element space | $Q_1$ |

## Numerical Results

### Solution and Cross-Section Profiles

The animation illustrates the numerical solution and its cross-section at $y=0.5$ as the contrast approaches and crosses the critical value $-1$. The same symmetric logarithmic scales are used for all contrasts.

![Solution and cross-sectional profiles](Results/critical_contrast.gif)

The animation represents a variation of the coefficient contrast, not a time evolution. At $\kappa=-1$, no linear solve is performed: the homogeneous problem has a nontrivial kernel, and the chosen source is incompatible with it.

### Amplification Near the Critical Contrast

We investigate the maximum absolute nodal value of the numerical solution as a function of $|1+\kappa|$.

![Amplification near the critical contrast](Results/contrast_amplification.png)

The analytical solution satisfies

$$
u(0,1/2)=\frac{\tanh(\pi/2)\tanh(\pi)}{\pi^2(1+\kappa)}.
$$

This explains the amplification observed as $\kappa\to-1$. The script also compares the discrete solution with the exact separated solution for the 42 noncritical contrasts.

## Reproducing the Simulations

Install the required libraries:

```bash
python -m pip install -r requirements.txt
```

Run the script:

```bash
python critical_contrast.py
```

The generated figures, animation and CSV file containing the solution amplitudes are saved in the `Results` directory.

## References

A.-S. Bonnet-Ben Dhia, L. Chesnel and P. Ciarlet Jr.  
*T-coercivity for scalar interface problems between dielectrics and metamaterials.*  
ESAIM: Mathematical Modelling and Numerical Analysis, 46, 1363–1387, 2012.  
[https://doi.org/10.1051/m2an/2012006](https://doi.org/10.1051/m2an/2012006)

## Author

Maha Daoud

[Personal Website](https://sites.google.com/view/mahadaoud) | [Simulation Gallery](https://sites.google.com/view/mahadaoud/simulation-gallery)
