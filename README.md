# Orbital Simulator

![Python](https://img.shields.io/badge/Python-3.10+-blue?logo=python&logoColor=white)
![NumPy](https://img.shields.io/badge/NumPy-Scientific%20Computing-013243?logo=numpy)
![Matplotlib](https://img.shields.io/badge/Matplotlib-3D%20Visualization-11557c)
![Platform](https://img.shields.io/badge/Platform-Windows%20%7C%20Cross--Platform-lightgrey)

An interactive **3D Two-Body Orbital Mechanics Simulator** built in Python. Designed to visualize Keplerian trajectories, simulate impulsive velocity changes ($\Delta v$), and track real-time orbital parameters through an interactive desktop interface.

---

## Key Features

- **3D Orbital Visualization:** Interactive 3D rendering of spacecraft trajectories around a central body using Matplotlib, complete with camera rotation and zoom.
- **Impulsive Maneuvers ($\Delta v$):** Apply instantaneous velocity burns (prograde, retrograde, normal/anti-normal, radial) to observe orbital transfers, eccentricity shifts, and inclination changes in real time.
- **Live Telemetry & Maneuver Log:** Track orbital parameters (apogee, perigee, semi-major axis, eccentricity, orbital period, and velocity) alongside an interactive history log of executed maneuvers.
- **Modular Architecture:** Clean separation between physical constants, orbital mechanics propagation, and GUI/visualization logic.
- **Standalone Windows Executable:** Packaged via `PyInstaller` with a custom icon (`orbit_icon.ico`) for zero-dependency execution on Windows.

---

## Repository Structure

```text
Orbital-Simulator/
├── main.py            # Interactive 3D Matplotlib UI, maneuver controls, and log viewer
├── physics.py         # Two-body orbital mechanics equations, state vectors, and propagation
├── constants.py       # Gravitational parameters (μ), planetary radii, and unit conversions
├── orbit_icon.ico     # Custom application icon for the standalone build
└── README.md          # Project documentation
```
---

## Getting Started

### Option 1: Standalone Executable (Windows — No Python Required)
1. Go to the [**Releases**](../../releases) section on the right sidebar of this repository.
2. Download the latest `OrbitalSimulator.exe`.
3. Double-click to launch the simulator immediately.

### Option 2: Run from Source
1. **Clone the repository:**
   ```bash
   git clone https://github.com/Wildocado/Orbital-Simulator.git
   cd Orbital-Simulator
   ```
2. **Create a virtual environment (recommended):**
   ```bash
   python -m venv venv
   venv\Scripts\activate      # On Windows
   # source venv/bin/activate # On Linux/macOS
   ```
3. **Install dependencies:**
   ```bash
   pip install numpy scipy matplotlib
   ```
4. **Run the application:**
   ```bash
   python main.py
   ```

---

## Physical Model

The simulation models spacecraft motion under the **Restricted Two-Body Problem** assumption:

$$\ddot{\mathbf{r}} = -\frac{\mu}{\|\mathbf{r}\|^3}\mathbf{r}$$

where $\mathbf{r}$ is the position vector relative to the central body and $\mu = GM$ is the standard gravitational parameter. Impulsive maneuvers are modeled as instantaneous changes in the velocity vector ($\mathbf{v}^+ = \mathbf{v}^- + \Delta\mathbf{v}$) at the point of application, recomputing the resulting conic section (circular, elliptical, parabolic, or hyperbolic) and orbital elements.

---

## Known Limitations & Future Improvements
- **UI Scaling:** Interface layout is optimized for standard 1080p+ desktop displays; smaller screens may require manual window resizing.
- **Planned Enhancements:**
  - Hohmann and bi-elliptic transfer calculators
  - Multi-body perturbations ($J_2$ oblateness)
  - Ground-track 2D projection view

---

## Author
Developed by **Simone Franchi** ([@Wildocado](https://github.com/Wildocado)) — Aerospace Engineering Student.
