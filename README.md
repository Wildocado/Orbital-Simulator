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
