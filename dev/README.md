# Setup for reproducibility

## One-phase, flat topography

#### Problem parameters

We have the dimensioned parameters

- $\rho = 1\times 10^{3}$ (Density),
- $\mu = 1\times 10^{-1}$ (Viscosity),
- $R = 1\times 10^{-3}$ (Channel half-width),
- $L = 1\times 10^{-1}$ (Channel reference length).

Under similar scalings as for the asymptotics, modified for square coordinates, we obtain the dimensionless parameters in the required regime

- $\varepsilon = 1\times 10^{-2}$ (Aspect ratio),
- $\mathrm{Re} = 1\times 10^{-1}$ (Reynolds number).

Under these scalings, we also obtain the dimensionless fluid properties

- $\tilde{\rho} = \varepsilon^2\mathrm{Re}$ (Dimensionless density),
- $\tilde{\mu} = 1$ (Dimensionless viscosity).

#### Boundary conditions

At the inlet and outlet, we have the choice of one of the three following:

- Constant dimensionless inlet/outlet pressure, $p=0$
- Constant dimensionless inlet flux, $Q=10$ with poiseuille profile, and free outflow
- Decaying dimensionless inlet flux, given by the below expression and with poiseuille profile, and free outflow

$$ Q_{decay}(t) = \frac{2\cos{(\theta)}}{\varepsilon\sqrt{6t\cos{(\theta)} + 3\ell_0^2}} $$

For geometric assumptions, we have that

- Mesh level 9, 10, 11, ...
- $x \in [0, \varepsilon^{-1}]$
- $y \in [-1,1]$
- No slip and no flux on walls

#### Analytical solution

Under the above assumptions, we get the analytical solutions as follows:


## Two-phase, perturbed topography

#### Problem parameters

We have the dimensioned parameters (fluid 1 is the invading phase, fluid 2 is defending)

- $\rho_1 = 1\times 10^{3}, \rho_2 = 1\times 10^{0}$ (Densities),
- $\mu_1 = 1\times 10^{-1}, \mu_2 = 1\times 10^{-3}$ (Viscosities),
- $\gamma = 1\times 10^{-1}$ (Surface tension coefficient),
- $\theta = 45^\circ, 60^\circ, 75^\circ$ (Contact angle measured in fluid 1, must be $< 90^\circ$)
- $R = 1\times 10^{-3}$ (Channel half-width),
- $L = 1\times 10^{-1}$ (Channel reference length).

Under similar scalings as for the asymptotics, modified for square coordinates, we obtain the dimensionless parameters in the required regime

- $\varepsilon = 1\times 10^{-2}$ (Aspect ratio),
- $\varepsilon\mathrm{Re} = 1\times 10^{-3}$ (Reynolds number),
- $\mathrm{Ca} = 1\times 10^{-2}$ (Capillary number),
- $\bar{\rho} = 1\times 10^{-3}$ (Density ratio),
- $\bar{\mu} = 1\times 10^{-2}$ (Viscosity ratio).

Under these scalings, we also obtain the dimensionless fluid properties

- $\tilde{\rho}_1 = \mathrm{Re}\mathrm{Ca}, \tilde{\rho}_2 = \mathrm{Re}\mathrm{Ca}\bar{\rho}$ (Dimensionless densities),
- $\tilde{\mu}_1 = \mathrm{Ca}, \tilde{\mu}_2 = \mathrm{Ca}\bar{\mu}$ (Dimensionless viscosities),
- $\tilde{\gamma} = 1$ (Dimensionless surface tension coefficient).

#### Boundary conditions

At the inlet and outlet, we have the choice of one of the three following:

- Constant dimensionless inlet/outlet pressure, $p=0$
- Constant dimensionless inlet flux, $Q=10$ with poiseuille profile, and free outflow
- Decaying dimensionless inlet flux, given by the below expression and with poiseuille profile, and free outflow

$$ Q_{decay}(t) = \frac{2\cos{(\theta)}}{\varepsilon\sqrt{6t\cos{(\theta)} + 3\ell_0^2}} $$

For geometric assumptions, we have that

- Mesh level 9, 10, 11, ...
- $x \in [0, \varepsilon^{-1}]$
- $y \in [-1,1]$
- No slip and no flux on walls
- Fluid-fluid interface initialised at $t=0$ by the following expression, i.e. a circular arc with its base halfway along the channel

#### Analytical solution

Under the above assumptions, we get the analytical solutions as follows:



## Two-phase, flat topography

#### Problem parameters

We have the dimensioned parameters (fluid 1 is the invading phase, fluid 2 is defending)

- $\rho_1 = 1\times 10^{3}, \rho_2 = 1\times 10^{0}$ (Densities),
- $\mu_1 = 1\times 10^{-1}, \mu_2 = 1\times 10^{-3}$ (Viscosities),
- $\gamma = 1\times 10^{-1}$ (Surface tension coefficient),
- $\theta = 45^\circ, 60^\circ, 75^\circ$ (Contact angle measured in fluid 1, must be $< 90^\circ$)
- $R = 1\times 10^{-3}$ (Channel half-width),
- $L = 1\times 10^{-1}$ (Channel reference length).

Under similar scalings as for the asymptotics, modified for square coordinates, we obtain the dimensionless parameters in the required regime

- $\varepsilon = 1\times 10^{-2}$ (Aspect ratio),
- $\varepsilon\mathrm{Re} = 1\times 10^{-3}$ (Reynolds number),
- $\mathrm{Ca} = 1\times 10^{-2}$ (Capillary number),
- $\bar{\rho} = 1\times 10^{-3}$ (Density ratio),
- $\bar{\mu} = 1\times 10^{-2}$ (Viscosity ratio).

Under these scalings, we also obtain the dimensionless fluid properties

- $\tilde{\rho}_1 = \mathrm{Re}\mathrm{Ca}, \tilde{\rho}_2 = \mathrm{Re}\mathrm{Ca}\bar{\rho}$ (Dimensionless densities),
- $\tilde{\mu}_1 = \mathrm{Ca}, \tilde{\mu}_2 = \mathrm{Ca}\bar{\mu}$ (Dimensionless viscosities),
- $\tilde{\gamma} = 1$ (Dimensionless surface tension coefficient).

#### Boundary conditions

At the inlet and outlet, we have the choice of one of the three following:

- Constant dimensionless inlet/outlet pressure, $p=0$
- Constant dimensionless inlet flux, $Q=10$ with poiseuille profile, and free outflow
- Decaying dimensionless inlet flux, given by the below expression and with poiseuille profile, and free outflow

$$ Q_{decay}(t) = \frac{2\cos{(\theta)}}{\varepsilon\sqrt{6t\cos{(\theta)} + 3\ell_0^2}} $$

For geometric assumptions, we have that

- Mesh level 9, 10, 11, ...
- $x \in [0, \varepsilon^{-1}]$
- $y \in [-1-\varepsilon\sin{(8\pi\varepsilon x)}, 1+\varepsilon\sin{(8\pi\varepsilon x)}]$ (4 periods of sinusoidal perturbation over the channel length)
- No slip and no flux on walls
- Fluid-fluid interface initialised at $t=0$ by the following expression, i.e. a circular arc with its base halfway along the channel

#### Analytical solution

Under the above assumptions, we get the analytical solutions as follows:




