# Changelog - DSPHChronoLib

All notable changes to DSPHChronoLib are documented in this file.

---

## Changes since v9.1.0
**DSPHChronoLib v9.1.X - June 03, 2026 - Ivan Martinez Estevez**

### [9.1.5] - 2026-12-05

### Added
- Chrono body-force CSV output now includes contact collision forces and moments, with units.

### Fixed
- Corrected the ordering of off-diagonal inertia components passed to Chrono for floating bodies.
- Chrono now advances to the end of the coupling step; exchange CSV output distinguishes input time from state time.
- After `FtPause`, Chrono starts at the actual SPH step start and integrates only the active step to its end.
- On the first active step after restart, validates the restored Chrono clock against the SPH step start. Checkpoints saved during the pause start Chrono when SPH activates the floating bodies.

### [9.1.4] - 2026-06-14

### Added
 - link_nodehinge to connect FEA nodes to rigid objects
 
### Improved
 - Code style and format
 - Improve CMakeLists.txt file to link the library with DualSPHysics
 - Rename JChBodyFEA to JChBodyFea
 
### [9.1.3] - 2026-06-06

### Added
- Chrono XML format examples for solver, timestepper, substepping, collision system, NSC and SMC options

### Improved
- Contact material defaults are obtained from `ChContactMaterialNSC` and `ChContactMaterialSMC` getters when XML values are omitted
- Material coefficients (`young`, `poisson`, `kfric`, `sfric`, `restitution`) are stored separately from NSC/SMC method-specific parameters
- Contact configuration data keeps material options separate from NSC/SMC method options

### Changed
- DSPHChronoLib interface version updated to `v9.1.3`

### [9.1.2] - 2026-06-05

### Added
- XML configuration for Chrono solver selection with preserved automatic defaults
- XML configuration for Chrono timestepper selection and bounded internal substepping
- XML configuration for SMC and NSC contact parameters

### Improved
- Chrono can reduce its internal step size during fast rigid/FEA motion without changing the external coupling time step
- SMC collision validation accepts global material fallbacks when body-local values are omitted
- NSC collision validation accepts global material fallbacks when body-local values are omitted

### [9.1.1] - 2026-06-03

### Added
- FEA node rotation export as quaternions in `JChBodyFEA`
- FEA node rotation data export for deformation workflows

### Improved
- Rectangular FEA beam section geometry can use Chrono node rotations when available
- FEA VTK beam geometry uses current node rotations for rectangular 3D sections

### Fixed
- Exported Chrono FEA node rotations are provided as relative, normalized quaternions to avoid frame-dependent initial jumps

### Changed
- DSPHChronoLib interface version updated to `v9.1.1`

### [9.1.0] - 2026-06-03

### Added
- Restart state export/import API for Chrono rigid bodies using `JBinaryData`
- Restart state export/import API for Chrono FEA nodes
- Generic binary restart payload support for Chrono state data

### Improved
- Chrono restart restore can read from generic extra binary data
- FEA body data is synchronized after Chrono restart restore

---

## Changes since v9.0.0
**DSPHChronoLib v9.0.X - October 13, 2025 - Ivan Martinez Estevez**

### [9.0.26] - 2025-10-13

### Added
- `link_free`
- Linear and torsional constraints for additional Chrono links

### [9.0.25] - 2025-10-13

### Added
- Coupling with Chrono 9.0.0

---

## Changes since v8.0.0
**DSPHChronoLib v8.0.X - October 24, 2023 - Ivan Martinez Estevez**

### [8.0.1] - 2023-10-24

### Added
- DSPHChronoLib license and version are printed in the execution output

### [8.0.0] - 2025-03-02

### Added
- Coupling with Chrono 8.0.0

---

## Changes since v6.0.0
**DSPHChronoLib v6.X - March 10, 2021 - Ivan Martinez Estevez**

### [6.25] - 2022-10-04

### Fixed
- Linux error when checking beam direction

### [6.24] - 2022-06-29

### Added
- Variable force scaling coefficient

### [6.23] - 2022-06-27

### Added
- Linear loads along beams

### [6.22] - 2022-06-21

### Added
- Initial velocities in FEA nodes

### [6.21] - 2022-01-03

### Added
- HHT integrator parameters using an `StHHT` structure

### [6.20] - 2021-11-22

### Changed
- Beam nodes are stored as copies instead of pointers

### [6.19] - 2021-11-19

### Added
- Modified Newton matrix option for HHT evaluation and assembly at each step

### [6.18] - 2021-09-22

### Improved
- SPH object mass and FEA beam mass remain independent

### [6.17] - 2021-07-21

### Added
- `FtPause` support with Chrono

### [6.16] - 2021-07-20

### Added
- OpenMP thread support for collision resolution

### [6.15] - 2021-07-01

### Added
- `link_pointframe` support to assign nodes directly to a rigid object

### [6.14] - 2021-07-01

### Added
- Mesh-vs-mesh collisions for FEA

### [6.13] - 2021-06-29

### Improved
- Beams can be built with shared nodes using a single mesh

### [6.12] - 2021-06-29

### Changed
- `BuilderFEA` renamed to `FeaBeam`

### [6.11] - 2021-06-18

### Fixed
- FEA collision detection error

### [6.10] - 2021-06-18

### Added
- Axial stiffness multiplier for FEA

### [6.09] - 2021-05-17

### Added
- Checks for initialized FEA linear and angular velocities

### [6.08] - 2021-05-15

### Added
- FEA elements as floating bodies

### [6.07] - 2021-05-08

### Added
- Function to apply a prescribed displacement to each node

### [6.06] - 2021-04-19

### Added
- Linear and angular initial velocities for FEA

### [6.05] - 2021-04-12

### Added
- Node rotation calculations for FEA

### [6.04] - 2021-04-05

### Added
- Manual beam creation between two points using a spacing of `Dp`

### [6.03] - 2021-03-29

### Added
- Manual beam creation from a node list

### [6.02] - 2021-03-17

### Added
- Euler beam simulations

### [6.01] - 2021-03-10

### Added
- Coupling with Chrono 6.0.0

---

## Changes since v4.0.0
**DSPHChronoLib v4.X - July 14, 2020 - Ivan Martinez Estevez**

### [4.11] - 2021-03-10

### Added
- Individual force scaling for each Chrono object

### [4.10] - 2021-03-01

### Added
- Dynamic (`Kfric`) and static (`Sfric`) friction coefficients

### [4.09] - 2020-11-15

### Added
- Force scaling

### [4.08] - 2020-11-09

### Added
- `ChLinkPointFrame` support to connect FEA nodes to rigid objects

### [4.07] - 2020-11-06

### Added
- Collision mode selection for flexible objects

### [4.06] - 2020-10-30

### Added
- Ability to impose one material friction value over others

### [4.05] - 2020-10-08

### Added
- Collisions between flexible objects and rigid objects using `chrono/fea/ChContactSurfaceMesh`

### [4.04] - 2020-10-04

### Added
- ChLink simulations with variable stiffness and damping coefficients

### [4.03] - 2020-09-28

### Added
- Flexible elements with 2D rectangular shapes

### [4.02] - 2020-07-14

### Added
- Flexible elements with 2D circular shapes

### [4.01] - 2020-07-14

### Added
- Simulations with FEA objects

---

## Changes since v3.0.0
**DSPHChronoLib v3.X - January 14, 2020 - Ivan Martinez Estevez**

### [3.07] - 2020-06-29

### Added
- `ApplyInitialVel` and `ApplyImposedVel` functions for external velocities

### [3.06] - 2020-04-17

### Added
- OpenMP execution with SMC

### [3.05] - 2020-02-27

### Added
- Coulomb damping

### [3.04] - 2020-02-24

### Added
- Pulleys

### [3.03] - 2020-02-07

### Added
- New files to manage single-core and multi-core modules: `DSPHChronoLibSC` and `DSPHChronoLibMC`

### [3.02] - 2020-01-16

### Added
- Poisson ratio and Young modulus read from external input data for SMC

### [3.01] - 2020-01-14

### Added
- SMC contact method

---

## Changes since v2.0.0
**DSPHChronoLib v2.X - December 20, 2019 - Ivan Martinez Estevez**

### [2.01] - 2019-12-20

### Added
- Chrono parallel module support

---

## Changes since v1.0.0
**DSPHChronoLib v1.X - December 13, 2019 - Ivan Martinez Estevez**

### [1.01] - 2019-12-13

### Added
- Coupling with Chrono 4.0.0
