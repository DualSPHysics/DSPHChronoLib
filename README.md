<p align="center">
  <img src="https://dual.sphysics.org/wp-content/uploads/logos/dsphchronolib.png" width="420" alt="DSPHChronoLib Logo">
</p>

<h1 align="center">DSPHChronoLib</h1>

<p align="center">
  <b>Two-way coupling between DualSPHysics and Project Chrono</b><br/>
  Fluid–structure interaction · Multibody dynamics · SPH–rigid body coupling
</p>

<p align="center">
  <img src="https://img.shields.io/badge/DSPHChronoLib-v9.1.5-blue" alt="DSPHChronoLib v9.1.5">
  <img src="https://img.shields.io/badge/CMake-%E2%89%A53.18-informational" alt="CMake >= 3.18">
  <img src="https://img.shields.io/badge/Chrono-v9-important" alt="Project Chrono v9">
  <img src="https://img.shields.io/badge/DualSPHysics-%E2%89%A55.4-success" alt="DualSPHysics >= 5.4">
  <img src="https://img.shields.io/badge/Eigen-%E2%89%A53.4.0-informational" alt="Eigen >= 3.4.0">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-LGPL--2.1-blue.svg" alt="License LGPL 2.1"></a>
</p>

---

## ✨ Overview

**DSPHChronoLib** is a C++ library that enables **two-way interaction** between **DualSPHysics** (SPH fluid solver) and **Project Chrono** (multibody dynamics engine).

It synchronizes forces, motion, and state data between both solvers, enabling:

- Fluid–structure interaction (FSI)
- Multibody systems interacting with SPH fluids
- Mechanisms and articulated bodies driven by hydrodynamics

The library is designed to be **modular**, **lightweight**, and **easy to integrate** into existing DualSPHysics workflows.

The current release is **DSPHChronoLib v9.1.5**. See **[Source/CHANGELOG.md](Source/CHANGELOG.md)** for release details.

---

## 🚀 Features

- 🔄 Two-way coupling between SPH fluid dynamics and multibody rigid dynamics
- 🧩 Modular and low-coupling architecture  
- 🌊 Fluid–structure interaction support  
- ⚙️ Compatible with **Chrono v9** and **DualSPHysics ≥ v5.4** 
- 🐧🪟 Cross-platform support (Windows & Linux)

---

## 📌 Important notes

- All binaries and patched source files **must belong to the same DualSPHysics version**.
- **Do not mix** `bin/` or `src/lib/` folders from different DualSPHysics versions.
- If DualSPHysics source files are patched, this must be done **before compiling DualSPHysics**.
- Build and integration instructions are in **[BUILD.md](BUILD.md)**.

---

## 📁 Repository Structure

```
DSPHChronoLib/
├─ Source/  # DSPHChronoLib source code and CMake project
│   ├─ CHANGELOG.md
│   └─ CMakeLists.txt
├─ BUILD.md              
├─ LICENSE
└─ README.md

```

---
## 🧩 Requirements

- CMake **≥ 3.18**
- C++ compiler toolchain
- Eigen **≥ 3.4.0** *(3.4.0 tested)*
- Project Chrono **v9** 
- DualSPHysics **≥ 5.4**

> Detailed build instructions are provided in **[BUILD.md](BUILD.md)**.


---

## 📚 Citation

If you use **DSPHChronoLib**  in your research, please cite:

### Coupling Library (DSPHChronoLib)

**Martínez-Estévez, I.**, Domínguez, J. M., Tagliafierro, B., Canelas, R. B., García-Feal, O., Crespo, A. J. C., & Gómez-Gesteira, M. (2023). *Coupling of an SPH-based solver with a multiphysics library*. Computer Physics Communications, 283, 108581. https://doi.org/10.1016/j.cpc.2022.108581


### FEA Coupling Usage

**Martínez-Estévez, I.**, Tagliafierro, B., El Rahi, J., Domínguez, J. M., Crespo, A. J. C., Troch, P., & Gómez-Gesteira, M. (2023). *Coupling an SPH-based solver with an FEA structural solver to simulate free surface flows interacting with flexible structures*. Computer Methods in Applied Mechanics and Engineering, 410, 115989. https://doi.org/10.1016/j.cma.2023.115989


---

## 🤝 Contributing

Contributions are welcome!  

You can help by:
- Reporting issues  
- Proposing improvements  
- Enhancing documentation  
- Submitting pull requests  

### Guidelines
1. Fork the repository
2. Create a feature or fix branch
3. Follow the existing code style and structure
4. Provide clear commit messages
5. Submit a pull request with a concise description

By contributing, you agree that your contributions will be released under the same license as this project.

---

## 📄 License

This project follows the licensing terms of **DualSPHysics** and **Project Chrono**.  
See **[LICENSE](LICENSE)** for details. [GNU Lesser General Public License v2.1](http://www.gnu.org/licenses/).

```
© 2026 Ivan Martinez-Estevez

EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo  
```

> This software is provided “as is,” without warranty of any kind. See the license for details.
