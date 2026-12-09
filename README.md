# Nonnormality analysis of the power grid



This repository contains code for performing nonnormality analysis of power grids, along with the associated datasets.

For details on the methods and theoretical background, see Ref. [1].
The workflow is built on the open-source MATLAB toolbox MATPOWER [2] for steady-state power flow calculations. All codes were tested on MATLAB R2024a.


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

`deltaLambda` is the global nonnormality factor. Each entry of `Ni` corresponds to the bus at the same position in `busOrder`.




## Time-domain simulation

[`Simulate_time_domain.m`](Simulation/Simulate_time_domain.m) integrates the nonlinear swing equations used in the single-machine infinite-bus, two-machine, three-machine, and IEEE 39-bus examples. The function header documents the model parameters, initial conditions, disturbance inputs, and choice of MATLAB solver (`ode45` or `ode15s`).

## European grid case

[`europe_3809.mat`](Data/europe_3809.mat) contains the 3,809-bus European grid model. Its operating point represents generation conditions around the 28 April 2025 Iberian blackout. The simulation examines the frequency response to prescribed power losses in the Iberian Peninsula.

```matlab
addpath('Simulation');
result = Simulate_europe();
```

[`Simulate_europe.m`](Simulation/Simulate_europe.m) returns 5 seconds of generator angular-frequency deviations and phase angles. The `Applied` column in `result.disturbance` identifies which configured power losses were applied in the simulation.



<img src="https://github.com/user-attachments/assets/660a8785-0a82-43c3-9224-948f2e821d1d" width="1000" alt="Generation mixes in Portugal, Spain, and France and the configured power-loss locations in the European grid model">

**Generation mix and disturbance setup.** (a–c) Generation mixes reported by the transmission system operators for Portugal, Spain, and France on 28 April 2025. (d) Bus locations and power-loss magnitudes specified in the simulation setup.



## Synthetic inertia allocation

[`Test_allocation.m`](Synthetic_inertia_allocation/Test_allocation.m) contains the original European case study comparing uniform and nonnormality-informed synthetic inertia allocation under a fixed budget. Uniform allocation divides the budget equally among eligible generators. Nonnormality-informed allocation distributes it in increments according to how much a trial addition at each generator reduces the targeted nodal nonnormality scores.

The script expects the original data filename `EUR_2025.mat` and requires two case-study helper functions, `compute_sum_nonnormality_from_pant` and `run_time_domain_case`, which are absent from this distribution.

## Software credits

Several grid cases use the [MATPOWER case format](https://doi.org/10.1109/TPWRS.2010.2051168). Workflows that call MATPOWER require a separate installation. The quick-start example and `Simulate_europe.m` run without MATPOWER.

The European simulation uses [`NRsolver.m`](Simulation/Dependency/NRsolver.m) for Newton–Raphson power flow and [`Radau5.m`](Simulation/Dependency/Radau5.m) for Radau IIA time integration. If you use these routines, please also cite [Tyloo, Pagnier, and Jacquod (2019)](https://doi.org/10.1126/sciadv.aaw8359).

## Citation and license

If you use this code or data, please cite Y. Wang, A. N. Montanari, and A. E. Motter, *Nonnormal frequency dynamics in renewable-rich power grids*.

See the notices in the source files for licensing terms. The core nonnormality analysis files and the European simulation specify the GNU General Public License, version 2 or later.











L is the synchronizing Laplacian at the operating point. [Build_model.m](Nonnormal_analysis/Build_model.m) returns the state matrix A, the frequency-state projection P, and busOrder. The example counts the positive eigenvalues of Cw and passes that count to [Cal_nonnormal.m](Nonnormal_analysis/Cal_nonnormal.m) to evaluate the positive-mode sum used in the paper. Use busOrder to align Ni with other nodal metrics.

[Simulate_time_domain.m](Simulation/Simulate_time_domain.m) integrates the nonlinear swing equations for the single-machine infinite-bus, two-machine, three-machine, and IEEE 39-bus cases. Its function header documents the model parameters, initial conditions, disturbance inputs, and choice of ode45 or ode15s.
European grid case
[europe_3809.mat](Data/europe_3809.mat) contains the 3,809-bus European grid model. Its operating point represents generation conditions around the 28 April 2025 Iberian blackout. The simulation applies prescribed power losses in the Iberian Peninsula and computes the resulting frequency response.











## Nonnormal Analysis Module
This module contains the core implementation for non-normality analysis of power grid models. The main entry point is `Cal_nonnormal.m`, which computes the non-normality metrics based on the linearized system matrix `Build_model.m` and serves as the central routine of the analysis.

Supporting scripts are included for model construction and numerical routines. These files help ensure stable and efficient computation, especially for large-scale power systems.


## Simulation and Disturbance Analysis

This module contains the main code for time-domain simulation of power grid dynamics `Simulation.m`, along with the results obtained under representative multi-contingency disturbances. In particular, it includes simulations of N-5 and N-6 disturbances applied to the European power grid model. The resulting frequency responses are aggregated at the country level and provided as data files for further analysis and visualization. 

This component complements the nonnormality analysis by providing dynamic validation through large-scale transient simulations.



## Synthetic Inertia Allocation

This module implements a nonnormality-informed framework for synthetic inertia allocation in power grids. It provides tools `Test_allocation.m` to evaluate how redistributing inertia across generators affects system-level non-normality and transient frequency response. The main workflow supports allocating inertia to selected generators (either individually or in groups) and quantifying the resulting change in non-normality metrics. 

This module enables exploration of targeted inertia placement strategies based on nonnormality, offering a more efficient alternative to uniform allocation.



## European Grid Dataset and Operating Conditions

Using data from the respective transmission system operators (TSOs), Fig. S1(a–c) illustrates the electricity generation patterns for Portugal [3], Spain [3], and France [4] on April 28, 2025. A large-scale disturbance occurred at approximately 12:32 p.m. (UTC+01:00).

To construct a representative system state, the file `EUR_2025.mat` was prepared by adjusting generator outputs and power flows such that the modeled generation mix in these countries is consistent with typical operating conditions around that period. This setup is not intended to reproduce the real event, but rather to provide a realistic large-scale dynamical model for studying non-normality in power grids. Fig. S1(d) summarizes the disturbance setup used in the simulations, where multiple power-loss events are aggregated into six representative buses, each named after a nearby major city. The Bus ID corresponds to the disturbance location in the model and can be matched to the bus numbering in `EUR_2025.mat`.


<img width="1000"  alt="507376538-dea5d861-0b86-46ae-9681-8929a5b0bff8" src="https://github.com/user-attachments/assets/660a8785-0a82-43c3-9224-948f2e821d1d" />


**Fig. S1:**
(**a–c**) TSO-reported generation mixes for Portugal, Spain, and France on April 28, 2025. Portugal and Spain share a similar profile, with solar and wind power forming the bulk of their generation. In contrast, France relies primarily on nuclear power. (**d**) Locations and associated power losses of the initial disturbances.



## Usage

- `EUR_2025.mat` : **European power grid data.** The data file is provided in `mpc` format, which is compatible with MATPOWER [2].
- `Cal_nonnormal.m` : **Non-normality analysis of the European power grid.** This code first calls `Build_model.m` to construct the linearized system representation, then calculates the non-normality index by comparing the spectral properties of the system matrix and its symmetric part. 
- `Build_model.m` : **Linearized state-space representation of the European power grid.** This code identifies generator and load buses, computes the network Laplacian from branch parameters, and rearranges it into separate generator and load dynamics. Using the generator inertias, primary control gains, and load frequency coefficients, the function assembles the system matrices and returns the extended system matrix `A_ext` along with the total number of buses `N_bus`. This model serves as the foundation for the non-normality analysis.
- `Simulation.m ` : **Simulates the dynamic frequency response of the European power grid under multiple generator power disturbances.** The script loads the network model, identifies generator and load buses, and applies specified active power deviations to selected generators to emulate fault events. Using generator inertias, damping coefficients, and load frequency sensitivities, it integrates the system’s swing equations over time (via the `radau5.m` solver) to track generator frequencies and rotor angles.
- `Test_allocation.m ` : **Evaluation of nonnormality-informed inertia allocation strategies.** This script implements both uniform and nonnormality-based inertia allocation across selected generators (primarily renewable units in the Iberian region), and evaluates their impact on system performance through time-domain simulations. It quantifies improvements in transient frequency response under multi-contingency disturbances and summarizes the results for comparative analysis.
- Other auxiliary functions are documented within their respective `.m` files.


Matpower 6.0 (https://matpower.org/download/) is required for the power flow calculation.

## Dependency

The following codes were used for simulations presented in Ref. [5]. If you use them
in any future work, please provide proper credit by citing Ref. [5].

- `NRsolver.m` : Solves power flow equations using the Newton-Raphson method.
- `Radau5.m`   : Integrates stiff differential equations using the Radau IIA method.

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
