# Nonnormality analysis of the power grid

MATLAB code and datasets for the analysis of nonnormal frequency dynamics in renewable-rich power grids, including nodal nonnormality, modal analysis, nonlinear frequency-response simulations, and synthetic inertia allocation.

See the manuscript below for the methods and theoretical background. If you use this code or data, please cite [1]:

- Y. Wang, A. N. Montanari, and A. E. Motter. *Nonnormal frequency dynamics in renewable-rich power grids*. Manuscript under review.

The code was tested with MATLAB R2024a. Workflows that use MATPOWER for steady-state power-flow calculations require MATPOWER 6.0 [2].



## Repository contents

| Directory | Contents |
|---|---|
| [`Data`](Data) | Single-machine infinite-bus (SMIB), two-machine, three-machine, IEEE 39-bus, and 3,809-bus **European** grid models, along with six additional grid cases ( **Iceland**, 189 buses; **South Korea**, 193 buses; **Australia**, 503 buses; **Texas**, 2,000 buses; **Great Britain**, 2,224 buses; and **Poland**, 3,120 buses). |
| [`Nonnormal_analysis`](Nonnormal_analysis) | This module builds the linearized power-grid model (`Build_model.m`) and computes nonnormality indices (`Cal_nonnormal.m`). To examine the role of modal interactions in nonnormal dynamics, `Cal_modal_attribution.m` separates individual-mode and cross-mode contributions to the change of frequency-deviation energy. |
| [`Nodal_metrics`](Nodal_metrics) | Thirteen comparison metrics covering graph structure, inertia, damping, net power injection, electrical distance, and Jacobian mode shapes. |
| [`Modal_analysis`](Modal_analysis) | This module uses the system Jacobian to compute modal frequencies, dominant-mode frequency components, and participation factors. In power systems, these calculations are referred to as **modal analysis**. |
| [`Simulation`](Simulation) | Time-domain simulation of nonlinear power-grid frequency dynamics. |
| [`Synthetic_inertia_allocation`](Synthetic_inertia_allocation) | Comparison of uniform and nonnormality-informed synthetic inertia allocation in the European grid under a fixed inertia budget. |


## Quick start

Run this example from the repository root in MATLAB to compute the global nonnormality factor and nodal indices for a two-machine system.

```matlab
addpath('Nonnormal_analysis');

% Build the linearized model.
L = [1 -1; -1 1];
[A, P, busOrder] = Build_model(L, [1; 2], [1; 1], [0.2; 1.0], []);

% Compute nonnormality using the positive modes of Cw.
Cw = (A.' * P + P * A) / 2;
Kplus = nnz(eig(full(Cw)) > 1e-12);
[deltaLambda, Ni] = Cal_nonnormal(A, P, busOrder, Kplus);

disp(deltaLambda)
disp(table(busOrder, Ni))
```

Here, `deltaLambda` is the global nonnormality factor, and `Ni(i)` is the nodal nonnormality index for bus `busOrder(i)`.

The code [`Simulate_time_domain.m`](Simulation/Simulate_time_domain.m) integrates the nonlinear swing equations for the SMIB, two-machine, three-machine, and IEEE 39-bus cases. Its header documents the model parameters, initial conditions, disturbances, and supported MATLAB solvers (`ode45` and `ode15s`).




## 2025 European Grid Dataset
Using data from the respective transmission system operators (TSOs), Fig. S1(a–c) illustrates the electricity generation patterns for Portugal [3], Spain [3], and France [4] on April 28, 2025. A large-scale disturbance occurred at approximately 12:32 p.m. (UTC+01:00).

To construct a representative system state, the file ([`europe_3809.mat`](https://github.com/YimingSci/Nonnormal-PowerGrid/blob/main/Data/europe_3809.mat)) was prepared by adjusting generator outputs and power flows such that the modeled generation mix in these countries is consistent with typical operating conditions around that period. *This setup is not intended to reproduce the real event, but rather to provide a realistic large-scale dynamical model for studying non-normality in power grids.* Fig. S1(d) summarizes the disturbance setup used in the simulations, where multiple power-loss events are aggregated into six representative buses, each named after a nearby major city. The Bus ID corresponds to the disturbance location in the model and can be matched to the bus numbering in [`europe_3809.mat`](https://github.com/YimingSci/Nonnormal-PowerGrid/blob/main/Data/europe_3809.mat).


<img width="1000"  alt="507376538-dea5d861-0b86-46ae-9681-8929a5b0bff8" src="https://github.com/user-attachments/assets/660a8785-0a82-43c3-9224-948f2e821d1d" />


**Fig. S1:**
(**a–c**) TSO-reported generation mixes for Portugal, Spain, and France on April 28, 2025. Portugal and Spain share a similar profile, with solar and wind power forming the bulk of their generation. In contrast, France relies primarily on nuclear power. (**d**) Locations and associated power losses of the initial disturbances.


## Nonnormal Analysis Module
This module contains the core implementation for non-normality analysis of power grid models. The main entry point is `Cal_nonnormal.m`, which computes the non-normality metrics based on the linearized system matrix `Build_model.m` and serves as the central routine of the analysis.

Supporting scripts are included for model construction and numerical routines. These files help ensure stable and efficient computation, especially for large-scale power systems.



## European Grid Simulation
By default, the simulation ([`Simulate_europe.m`](Simulation/Simulate_europe.m)) applies prescribed power losses in the Iberian Peninsula. *This setup serves as a representative perturbation scenario for the dynamical simulations rather than an exact reconstruction of the real event.* To explore other scenarios, users can customize the disturbance buses and power-loss magnitudes. The simulation ([`Simulate_europe.m`](Simulation/Simulate_europe.m)) records generator angular-frequency deviations and phase angles every 0.01 s over 5 s. The `Applied` column in `result.disturbance` indicates which configured power losses were applied.

To run the European grid simulation, enter the following commands in MATLAB from the repository root.

```matlab
addpath('Simulation');
result = Simulate_europe();
```



## Synthetic inertia allocation

This module implements a nonnormality-informed framework for synthetic inertia allocation in power grids. It provides tools ([Test_allocation.m](Synthetic_inertia_allocation/Test_allocation.m)) to evaluate how redistributing inertia across generators affects system-level non-normality and transient frequency response. The main workflow supports allocating inertia to selected generators (either individually or in groups) and quantifying the resulting change in non-normality metrics. 

This module enables exploration of targeted inertia placement strategies based on nonnormality, offering a more efficient alternative to uniform allocation.



## Dependency

Several grid cases use the MATPOWER case format. Workflows that use MATPOWER for power-flow calculations require a separate installation of MATPOWER 6.0. The quick-start example run without MATPOWER. [MATPOWER reference](https://doi.org/10.1109/TPWRS.2010.2051168) · [Download MATPOWER](https://matpower.org/download/)


The following codes were used for European simulations presented in Ref. [5]. If you use them
in any future work, please provide proper credit by citing Ref. [5].

- [`NRsolver.m`](Simulation/Dependency/NRsolver.m) : Solves power flow equations using the Newton-Raphson method.
- [`Radau5.m`](Simulation/Dependency/Radau5.m)   : Integrates stiff differential equations using the Radau IIA method.

These scripts are included here with attribution for reproducibility and completeness.



## License

This program is free software; you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation; either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

The full text of the GNU General Public License can be found in the file "LICENSE.txt".
















## Reference

 1. Y. Wang, A. N. Montanari, and A. E. Motter, “Nonnormal frequency dynamics in renewable-rich power grids,” *submitted for publication*.
 2. R. D. Zimmerman, C. E. Murillo-Sánchez, and R. J. Thomas, “MATPOWER: Steady-State Operations, Planning, and Analysis Tools for Power Systems Research and Education,” *IEEE Trans. Power Syst.*, vol. 26, no. 1, pp. 12–19, 2011.   [https://doi.org/10.1109/TPWRS.2010.2051168](https://doi.org/10.1109/TPWRS.2010.2051168)
 3. ENTSO-E, "Iberian blackout on 28 April 2025", June 2025.   [https://www.entsoe.eu/publications/blackout/28-april-2025-iberian-blackout/](https://www.entsoe.eu/publications/blackout/28-april-2025-iberian-blackout/)
 4. RTE France, "eco2mix – Power generation by energy source".   [https://www.rte-france.com/en/eco2mix/power-generation-energy-source](https://www.rte-france.com/en/eco2mix/power-generation-energy-source) (accessed Jul. 3, 2025)
 5. M. Tyloo, L. Pagnier, and P. Jacquod, “The key player problem in complex oscillator networks and electric power grids: Resistance centralities identify local vulnerabilities,” *Science Advances*, vol. 5, no. 11, eaaw8359, 2019. [https://doi.org/10.1126/sciadv.aaw8359](https://doi.org/10.1126/sciadv.aaw8359)
