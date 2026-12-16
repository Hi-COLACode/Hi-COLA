# Theory

## Hi-COLA philosophy

The primary purpose of Hi-COLA is to enable rapid exploration of the effects of different modified gravity models on nonlinear large-scale structure scales. Notably, the word 'different' here does **not** mean 'the user selects from a menu of pre-defined gravity models'. Instead, the goal of Hi-COLA is to enable the user to freely specify their own gravity model for simulation 'on the fly'. Furthermore, we wished this task to be as easy as possible for someone who does not have extensive experience in cosmological simulations, e.g. a user with a primarily theoretical/model-building background.

For this reason, Hi-COLA has been designed to accept input in the form of a Lagrangian for gravity, immediately connecting the code to the way new models are naturally formulated. Now, given the near-infinite flexibility that Lagrangians possess, some degree of restriction had to be imposed in the name of computational feasibility. For this reason, Hi-COLA has been designed to handle general gravity models that fall within the reduced Horndeski class – see section 2 of the [release paper](references.md#citation) for a detailed description.

With this choice of the reduced Horndeski class, the acronym Hi-COLA was born ('Horndeski gravity In the COmoving Lagrangian Acceleration method'). We may seek to generalise the code's capabilities beyond the parent reduced Horndeski Lagrangian in future releases.

```{important}
The current release of Hi-COLA is only suitable for use in theories which implement Vainshtein screening. Chameleon screened-theories cannot yet be fully realised. Lifting this restriction is one of the developer team's top priorities, to be in-keeping with our philosophy above. We hope to make this feature public in a future release of Hi-COLA; this documentation and the code website will make it clear when this has happened.
```

## The structure of Hi-COLA

Hi-COLA contains two major building blocks: 1) a *frontend*, and 2) the COLA solver itself.

1. The frontend receives the input gravity model from the user, and is responsible for computing all necessary quantities related to the cosmological expansion history of that model (we will refer to this later as 'pre-computation'). It does this via the use of symbolic algebra routines (courtesy of Ashim Sen Gupta) that manipulate the user's chosen Lagrangian algebraically, before converting those algebraic outputs into solvable numerical functions.
2. These precomputed quantities are then passed into a COLA solver suite, adapted from the FML library by Hans Winther. This part of the code is effectively the true simulation, making use of the [COLA algorithm](https://arxiv.org/abs/1301.0322) to produce reasonably accurate outputs at modest computational cost.

At present, the code blocks 1) and 2) are to be run in turn, manually. The frontend can be used in standalone mode to compute the background expansion history of a user-specified model. This can be useful to check a model produces a cosmological expansion history consistent with some chosen requirements; see section 5.1 of the [code presentation paper](references.md#citation) for an example of what constitutes a minimal, viable expansion.

A diagram showing the inputs, outputs and flow of key quantities around Hi-COLA is shown below.

![Hi-COLA frontend and backend workflow](images/workflow.svg)

## Modified forces and expansion in Hi-COLA

Three key ingredients are needed to perform a COLA simulation:

1. The expansion of the simulation box.
2. The forces between particles.
3. First and second-order growth factors computed in Lagrangian Perturbation Theory (LPT).

For 1), we only need $E=H/H_0$ and $E'/E$, which the Hi-COLA frontend computes directly by solving the modified Friedmann equations appropriate for the user-specified theory (see section 2.1 of the [code presentation paper](references.md#citation), and [Frontend equations of motion](#frontend-equations-of-motion) below).

For 2), our expression for the modified force law, including the screened fifth force, is

$$
F_{\mathrm{tot}} = F_{\mathrm{N}}\frac{G_{G_4}}{G_{\mathrm{N}}}\left[1+\beta S\right],
$$ (eq-force)

where $\beta$ is the coupling (a function of redshift only), and $S$ is the screening coefficient defined by

$$
S=\frac{2}{\chi}\left(\sqrt{1+\chi}-1\right).
$$

See section 3.1 in the [code presentation paper](references.md#citation) for derivation of these expressions. Here $\chi$ is a combination of redshift-dependent background quantities, multiplied by the density perturbation $\delta_m$. The Hi-COLA frontend precomputes the quantities $\beta$ and $\chi/\delta_m$ for the user-specified theory, since these only require solution of the Friedmann equations. The density $\delta_m$ is computed in the simulation from the distribution of particles, and together with the frontend inputs is assembled to form the screening factor $S$ above. With $S$ in hand, via {eq}`eq-force` we can compute the screened fifth forces between particles in the simulation.

Now for 3). In Hi-COLA the first and second order growth factors $D_1$ and $D_2$ are computed in LPT by solving:

$$
\begin{aligned}
D_1'' &= \frac{3}{2}\frac{\Omega_{m0}}{E^2a^3}\frac{G_{\mathrm{eff}}}{G_{\mathrm{N}}}D_1-\left(2+\frac{E'}{E}\right)D_1',\\
D_2'' &= \frac{3}{2}\frac{\Omega_{m0}}{E^2a^3}\frac{G_{\mathrm{eff}}}{G_{\mathrm{N}}}\left[D_2-D_1^2\right]-\left(2+\frac{E'}{E}\right)D_2',
\end{aligned}
$$

where $G_{\mathrm{eff}}/G_{\mathrm{N}}=1+\beta$. These equations assume a linear modification to gravity; to be more accurate, the equation for the second order growth factor should include the leading order screening impact. However, we have confirmed that this assumption in the LPT equations does not significantly affect the power spectra produced by the COLA simulation code for sensible simulation parameter choices. This is because the impact of LPT is subdominant to the impact of forces between particles in the simulations computed using {eq}`eq-force` that do include screening.

For further information about LPT equations and their use in COLA with modified gravity, see [arXiv:1703.00879](https://arxiv.org/abs/1703.00879) and [arXiv:1705.08165](https://arxiv.org/abs/1705.08165).

## Frontend equations of motion

### Action and massless variables

Here we outline the equations solved for by the frontend of Hi-COLA. For a more contextual reading of what these equations are eventually used for, one can refer to the [code presentation paper](references.md#citation). In brief, the frontend solves for the isotropic and homogeneous background for theories described by the following action:

$$
S=\int d^4x\sqrt{-g}\left(\tilde G_4(\tilde\phi)R+\tilde K(\tilde\phi,\tilde X)-\tilde G_3(\tilde\phi,\tilde X)\Box\tilde\phi-M_{\mathrm{P}}^2\Lambda+\mathcal{L}_m\right).
$$ (eq-action)

We call this class of scalar-tensor theories the reduced Horndeski class. These are Horndeski theories where gravitational waves travel at lightspeed. Quantities in {eq}`eq-action` are denoted with tildes to indicate they carry dimensions. The code works with dimensionless analogues of these quantities, and here we will denote them without tildes.

Let us review the mass dimensions of the various components of the action. We work in geometric units where $c=h=1$, which has the effect of allowing us to freely interchange length, time and inverse mass dimensions, $L=T=M^{-1}$. This follows from $[c]=LT^{-1}$, and $[h]=MT$ if $c=1$ is assumed and used to exchange $L$ for $T$.

$$
[\tilde\phi]=M,\qquad [\tilde K]=M^4,\qquad [\tilde G_3]=M,\qquad [\tilde G_4]=M^2.
$$

We define dimensionless (untilded) versions of these objects through the following equations:

$$
\tilde\phi=M_s\phi,\qquad \tilde K=M_K^2H_0^2K,\qquad \tilde G_3=M_{G3}G_3,\qquad \tilde G_4=M_{G4}^2G_4,\qquad H=H_0E.
$$

The quantities of the form $M_a$ are the mass scales of the associated functions. When we take ratios of mass scales we use the following notation to summarise them: $M_a/M_b\equiv M_{ab}$. We call quantities of this form 'mass ratios'. Note that factors of $H_0$ have also appeared in a few places, the origins of which will be made clear by the example below. The next task is to define a dimensionless analogue of $\tilde X$. First, let us take a moment to check what the mass dimension of $\tilde X$ is,

$$
[\partial_t]=T^{-1}=M \implies [\tilde X]=\left([\partial_t][\tilde\phi]\right)^2=\frac{M^2}{T^2}=M^4.
$$

We can change variables to $x=\ln(a)$ (which is dimensionless), which will help expose what to define as $X$. Derivatives with respect to $x$ are denoted by a prime ($'$).

$$
\tilde X=\frac{1}{2}\left(\partial_t\tilde\phi\right)^2=\frac{M_s^2}{2}\left(\partial_t\phi\right)^2=\frac{M_s^2H^2}{2}\left(\partial_x\phi\right)^2\equiv\frac{M_s^2H^2}{2}(\phi')^2.
$$

Rather than having part of the mass dimension carried by $H$, which is a function, we can instead define $X$ through

$$
X=\frac{H^2}{2H_0^2}(\phi')^2\equiv\frac{E^2(\phi')^2}{2}
$$

so that

$$
\tilde X=M_s^2H_0^2X.
$$

We are now in a position to use these dimensionless quantities to construct dimensionless analogues of derivatives of the Horndeski functions. Below we show the steps for how this is done for $K_X$, with all the other quantities being constructed in a similar fashion.

$$
K_X=M_K^4\frac{\partial K}{\partial\tilde X}\partial_X\tilde X
=M_K^4\tilde K_{\tilde X}\,\partial_X\left(\frac{X}{M_s^2H_0^2}\right)=\frac{M_K^4}{M_s^2H_0^2}\tilde K_{\tilde X}
$$

Note that one could make the further choice $M_K^4=\hat M_K^2H_0^2$, where $\hat M_K$ is now a mass scale to be chosen. Likewise:

$$
\begin{aligned}
K_\phi &= \frac{M_K^4}{M_s}\tilde K_{\tilde\phi}, &
K_{XX} &= \left(\frac{M_K}{M_sH_0}\right)^4\tilde K_{\tilde X\tilde X}, &
K_{X\phi} &= \frac{M_K^4}{M_s^3H_0^2}\tilde K_{\tilde X\tilde\phi},\\
G_{3X} &= \frac{M_{G3}}{M_s^2H_0^2}\tilde G_{3\tilde X}, &
G_{3XX} &= \frac{M_{G3}}{M_s^4H_0^4}\tilde G_{3\tilde X\tilde X}, &
G_{3\phi} &= \frac{M_{G3}}{M_s}\tilde G_{3\tilde\phi},\\
G_{3\phi X} &= \frac{M_{G3}}{M_s^3H_0^2}\tilde G_{3\tilde\phi\tilde X}, &
G_{3\phi\phi} &= \frac{M_{G3}}{M_s^2}\tilde G_{3\tilde\phi\tilde\phi}, &
G_{4\phi} &= \frac{M_{G4}^2}{M_s}\tilde G_{4\tilde\phi},\\
G_{4\phi\phi} &= \frac{M_{G4}^2}{M_s^2}\tilde G_{4\tilde\phi\tilde\phi}, &
G_{4\phi X} &= \frac{M_{G4}^2}{M_s^3H_0^2}\tilde G_{4\tilde\phi\tilde X}, &
G_{4X} &= \frac{M_{G4}^2}{M_s^2H_0^2}\tilde G_{4\tilde X}.
\end{aligned}
$$

### Equations of motion

The equations of motion the frontend solves for numerically, using `odeint` from the package SciPy, are as shown in {eq}`eq-eprime`, {eq}`eq-friedmann` and {eq}`eq-phi`. In Hi-COLA, the file containing the functions that encode these expressions is [expression_builder.py](repo:HiCOLA/Frontend/expression_builder.py). For example, the code analogue of {eq}`eq-eprime` is the `EprimeEODERHS` function.

The dynamical Friedmann equation is

$$
\begin{aligned}
\frac{E'}{E}={}&\left(1+\frac{M_{G3G4}M_{sG4}}{2}\frac{\tilde X\tilde G_{3\tilde X}}{\tilde G_4}\frac{\tilde B_1}{\tilde A}-\frac{\tilde G_{4\tilde\phi}}{2\tilde G_4}\frac{\tilde B_1}{\tilde A}\right)^{-1}\Bigg\{\\
&-\frac{1}{4\tilde G_4}\left[\frac{M_{KG4}^2}{E^2}\tilde K-\frac{2M_{sG4}M_{G3G4}}{E^2}\tilde X\tilde G_{3\tilde\phi}+4\tilde G_{4\tilde\phi}\tilde\phi'+\frac{4}{E^2}\tilde X\tilde G_{4\tilde\phi\tilde\phi}\right]\\
&-\frac{1}{2}\left(\frac{M_{pG4}^2(\Omega_r-3\Omega_\Lambda)}{2\tilde G_4}+3\right)-M_{G3G4}M_{sG4}\frac{\tilde X\tilde G_{3\tilde X}}{2\tilde G_4}\frac{\tilde B_2}{\tilde A}+\frac{\tilde G_{4\tilde\phi}}{2\tilde G_4}\frac{\tilde B_2}{\tilde A}\Bigg\}
\end{aligned}
$$ (eq-eprime)

As a reminder, quantities like $M_{G3G4}$ denote the mass ratio $M_{G3}/M_{G4}$. The non-dynamical Friedmann equation is

$$
1=\Omega_m+\Omega_r+\Omega_\phi+\Omega_\Lambda,
$$ (eq-friedmann)

where

$$
\begin{aligned}
\Omega_\phi={}&(\Omega_r+\Omega_m+\Omega_\Lambda)\left(\frac{M_{pG4}^2}{2G_4}-1\right)+\frac{1}{3G_4}\Bigg[\frac{M_{KG4}^2}{E^2}XK_X-\frac{M_{KG4}^2}{2E^2}K+3M_{G3s}M_{sG4}X\phi'\tilde G_{3\tilde X}\\
&-\frac{M_{G3G4}M_{sG4}}{E^2}XG_{3\phi}-3\phi'G_{4\phi}\Bigg]
\end{aligned}
$$

which is used as a constraint equation to fix one of the initial conditions of the given reduced Horndeski model. Finally, for the equation of motion for the scalar field, we first define

$$
\begin{aligned}
\tilde A={}&M_{Ks}^2\tilde K_{\tilde X}-M_{G3s}\tilde G_{3\tilde\phi}+2\tilde XM_{G3s}\tilde G_{3\tilde\phi\tilde X}\\
&+E^2\left(6\tilde\phi'\left[M_{G3s}\tilde G_{3\tilde X}+\tilde XM_{G3s}\tilde G_{3\tilde X\tilde X}\right]+\tilde\phi'^2\left\{M_{Ks}^2\tilde K_{\tilde X\tilde X}-2M_{G3s}\tilde G_{3\tilde\phi\tilde X}\right\}\right)
\end{aligned}
$$

and

$$
\begin{aligned}
B_1={}&6M_{G3s}\tilde X\tilde G_{3\tilde X}-6M_{G4s}^2\tilde G_{4\tilde\phi},\\
B_2={}&3\tilde\phi'\left[M_{Ks}^2\tilde K_{\tilde X}-2M_{G3s}\tilde G_{3\tilde\phi}+2M_{G3s}\tilde X\tilde G_{3\tilde\phi\tilde X}\right]+(\tilde\phi')^2\left[M_{Ks}^2\tilde K_{\tilde X\tilde\phi}-2M_{G3s}\tilde G_{3\tilde\phi\tilde\phi}\right]-\frac{M_{Ks}^2}{E^2}\tilde K_{\tilde\phi}\\
&-12M_{G4s}^2\tilde G_{4\tilde\phi}+18M_{G3s}\tilde X\tilde G_{3\tilde X}+\frac{2M_{G3s}\tilde X\tilde G_{3\tilde\phi\tilde\phi}}{E^2}
\end{aligned}
$$

so that the equation of motion for the scalar field is

$$
\phi''=-\frac{\tilde B}{\tilde A}-\frac{E'}{E}\phi'.
$$ (eq-phi)

Along with these equations of motion we also use the evolution equations for the matter and radiation density parameters,

$$
\Omega_m'=-\Omega_m\left(3+\frac{2E'}{E}\right),\qquad
\Omega_r'=-\Omega_r\left(4+\frac{2E'}{E}\right).
$$

### Initial conditions and rescaling symmetries

Therefore, the initial conditions to solve for the background are $\phi_0'$, $\Omega_{m0}$, $\Omega_{r0}$, with $E_0=1$ by definition. In addition to these are any model parameters that are introduced in the definitions of $K$, $G_3$, $G_4$. Since {eq}`eq-friedmann` is a constraint equation, it can be used to fix one of the initial conditions or model parameters. However, note that the initial conditions may be different if one opts to exploit a rescaling symmetry of a given reduced Horndeski model; this may lead to cases where one must specify the initial condition for the re-scaled Hubble function.

To give an example, one can consider a cubic Galileon (defined by $K,G_3\propto X$ and $G_4=1/2$) with the additional constraint that it possesses a de Sitter-space limit at late times. This is achieved by demanding $E'(a_{\mathrm{dS}})=\phi''(a_{\mathrm{dS}})=0$. By applying these conditions to our equations of motion we find two extra constraint equations, leading to a reduction of the number of model parameters. On top of this though, these de Sitter constraint equations also encourage a rescaling of the cubic Galileon parameters, and the variables for the Hubble function and the scalar field. Therefore, in this scenario one may no longer have the advantage of using $E$ to represent the Hubble rate, and having its initial condition fixed by definition. See section 2.3 of the [code presentation paper](references.md#citation) for the details of this rescaling procedure.

For this reason, the names of the variables in the frontend `.ini` parameter files are generic, e.g. the initial condition for the Hubble function is called `Hubble0` as opposed to `E_0`, to account for the fact that one may choose to rescale quantities to forms different from those outlined here. It should be noted that ultimately the way in which the frontend 'knows' which rescaling is in use comes from which initial condition was supplied. We can say Hi-COLA used $E$ for the Hubble rate if the value for `Hubble0` was set as 1, for instance.

### Pre-force computation

Once the frontend has solved for the background quantities, the next step is to compute the pre-force quantities that make up the fifth force expression. We say 'pre-force' because the fifth force has some density dependence, and this is something that must come from the backend during the hybrid N-body simulation. Thus, at this stage we are only able to compute the portion of the fifth force that depends only on the background. These quantities are $\beta$, the coupling factor, and $\chi/\delta$, the ratio of the screening factor and the overdensity. For a rundown of the steps to derive the fifth force expression, see section 3.1 of the [code presentation paper](references.md#citation). The code equivalents are defined in the same manner and with the same names; the functions can be found in [expression_builder.py](repo:HiCOLA/Frontend/expression_builder.py). For example, the function `calB` is the same quantity as the calligraphic B, i.e. $\mathcal{B}$, defined in eq. 3.7 of that paper. The key quantities required by the backend are $a$, $E$, $E'/E$, $\beta$, $\chi/\delta$. These are saved in text files and passed to the backend for use in the hybrid N-body simulation part of the Hi-COLA process.

## Changes to the FML COLA solver

Here we list the key structural changes made in Hi-COLA to the COLA solver provided with the FML library. The Hi-COLA frontend is original work unique to this codebase.

- A new HiCOLA cosmology option via the new file [Cosmology_HiCOLA.h](repo:HiCOLA/FML/COLASolver/src/Cosmology_HiCOLA.h) allows the code to read the expansion history from a user-specified file (which we generate using the frontend).
- A new HiCOLA gravity model option via the new file [GravityModel_HiCOLA.h](repo:HiCOLA/FML/COLASolver/src/GravityModel_HiCOLA.h) allows the code to read the pre-force quantities ($\beta$ and $\chi/\delta_m$) from a user-specified file (generated using the frontend). These quantities are described in [Modified forces and expansion in Hi-COLA](#modified-forces-and-expansion-in-hi-cola).
- A K-mouflage gravity model option via the new file [GravityModel_kmouflage.h](repo:HiCOLA/FML/COLASolver/src/GravityModel_kmouflage.h) reads K-mouflage force tables; see the [K-mouflage paper](references.md#hi-cola-applications-and-validation).
- [Main.cpp](repo:HiCOLA/FML/COLASolver/src/Main.cpp) selects these options and instructs the backend to read and spline the frontend's tables when they are used.
- The LPT growth equations in [GravityModel.h](repo:HiCOLA/FML/COLASolver/src/GravityModel.h) are consistent with eq. (4.10) of [arXiv:1703.00879](https://arxiv.org/abs/1703.00879), and so with the form presented in [Modified forces and expansion in Hi-COLA](#modified-forces-and-expansion-in-hi-cola).
