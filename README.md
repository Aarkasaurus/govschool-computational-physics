# Governor's School for Computational Physics (APSU, June 2026)

Coursework and project code from PHYS 2500/2501, a six credit hour
dual enrollment summer program in computational physics. Fortran 2008
compiled with gfortran; analysis and plotting in Python.

## ising/

3D Ising model solved by the Metropolis algorithm with single spin flip
proposals. A 30^3 lattice with periodic boundaries, 600 equilibration
sweeps and 2500 measurement sweeps at each of 1000 temperature points.
Measures energy per spin, absolute magnetization, and specific heat from
the energy variance. Temperatures are expressed in kelvin by fixing the
exchange coupling so that the known critical temperature of the 3D Ising
model maps onto the Curie temperature of nickel, which makes the
specific heat peak a consistency check on the sweep rather than an
independent measurement.

Parallelized with OpenMP across the temperature axis, one lattice per
thread inside a block construct, with deterministic per temperature
seeds so runs are reproducible.

```
gfortran -O2 -fopenmp -o ising isingmetro3d.f90
./ising > ising_results.txt
```

`monti.f90` is the earlier single threaded version, run on a 100^3
lattice at 50 temperature points in dimensionless units.
`ising_results.txt` is a saved sweep; `ising_plots_notebook_3d.ipynb`
plots magnetization and specific heat against temperature from it.

**Provenance.** The course supplied a 2D Metropolis implementation. The
extension to three dimensions and its neighbor indexing, the temperature
calibration, the specific heat measurement, and the OpenMP restructuring
are mine.

## integrators/

Forward Euler, RK4, and velocity Verlet, applied to two systems and
compared against measured data.

*RC discharge.* `circuit.f90` (Euler) and `circuitrk4.f90` (RK4) solve
the discharge of a 220 uF capacitor through a 470 kOhm resistor.
`mse_euler.f90` and `runtime_mse_euler.f90` interpolate the numerical
solution onto the times of 29 measured voltage readings and report mean
squared error. `circuitrk4_newRC.f90` reruns the integration with the time
constant and initial charge fitted from the measurements rather than
from nominal component values; the fitted time constant differs from the
nominal one by about twenty percent.

*Projectile motion.* `no_airdrag.f90` and `airdrag.f90` integrate a
launch with and without quadratic drag; `skydiving.f90` applies the same
integrator to a falling body under a canopy. `Verlet.ipynb` plots the
simulated trajectories, the distribution of five measured ranges for the
plastic ball launched at 30 degrees from 1.00 m, with a kernel density
estimate and one, two, and three sigma coverage, and the difference
between the simulated range with drag and the measured mean.

`euler_runtime_error.f90` and `rk4_runtime_error.f90` are the versions
instrumented to record squared error against the analytic solution and
cumulative CPU time at each step, for eight step sizes.
`Circuit_Euler_MSE.ipynb` and `Circuit_RK4_MSE.ipynb` plot them.

*Integrator check.* `euler.f90` applies forward Euler to dy/dx = cos x
at ten step sizes; `plot.ipynb` compiles it and plots the mean squared
error against sin x.

## quantum/

Grover's search on four qubits in Qiskit. The oracle is built as a
diagonal gate parameterized by an arbitrary target list, and the
diffusion operator from a multi controlled X conjugated by Hadamards, so
the same circuit handles both a single marked state and a larger marked
set. `GSCP26_Grover_Assignment.ipynb` runs one iteration on two single
state targets and on a ten state target set at 50,000 shots, compares
the results to classical random search over 2,000 trials, and checks
them against the analytic amplitude amplification expression. It also
sweeps iteration count from 0 to 6 and shot count from 10 to 50,000.
`QuantumComputingRuntimeplots.ipynb` runs three iterations on the single
targets and two on the ten state set, and compares runtime with ten
classical trials.

## AI assistance

In December 2026, Claude, an AI model, was used to fix build and runtime
errors in `integrators/` and to revise this README.
