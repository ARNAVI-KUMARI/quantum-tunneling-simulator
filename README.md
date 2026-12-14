# Quantum Tunneling Simulator

An interactive desktop application that simulates **quantum tunneling** of an electron through a rectangular potential barrier. Move the sliders for particle energy, barrier height and barrier width, and the plots, the animated wavefunction and the transmission probability all update in real time.

Developed as a physics project at **VIT Chennai** under the guidance of **Dr. Priyanga K**.

---

## Table of Contents
- [About the Project](#about-the-project)
- [Features](#features)
- [The Physics](#the-physics)
- [Tech Stack](#tech-stack)
- [Installation and Running](#installation-and-running)
- [How to Use](#how-to-use)
- [Validating the Solver](#validating-the-solver)
- [Project Structure](#project-structure)
- [Limitations and Future Work](#limitations-and-future-work)
- [License](#license)

---

## About the Project

In classical physics, a particle with energy **E** below the barrier height **V₀** can never cross the barrier. In quantum mechanics, the wavefunction leaks into the barrier and emerges on the other side, so there is a non-zero probability of finding the particle beyond it. This is **quantum tunneling**.

This simulator lets you see that happen. Change a parameter and watch how the wavefunction, the transmission probability and the penetration depth respond.

## Features

- **Live potential plot** showing the barrier and the particle's energy level
- **Wavefunction plot** showing the probability density |ψ(x)|² and the animated real part Re ψ(x, t)
- **Three sliders** for particle energy (E), barrier height (V₀) and barrier width (a)
- **Readings panel** with transmission T, reflection R, T + R, decay constant κ, penetration depth 1/κ and the current regime (tunneling or over-barrier)
- **Transmission vs energy curve** for the current barrier, with a marker at the current E
- **Animate wave** toggle and **Reset** button
- Tiny transmission values are shown in scientific notation (for example 3.21 × 10⁻⁷)
- Exact analytic solution by boundary matching, with a built-in self-test

## The Physics

The barrier is centred at x = 0 and the electron comes in from the left:

```
V(x) = 0     for x < -a/2        (Region I,   free particle)
V(x) = V0    for |x| <= a/2      (Region II,  barrier)
V(x) = 0     for x > a/2         (Region III, free particle)
```

The time-independent Schrödinger equation is solved in each region:

```
Region I    ψ = e^(ikx) + B e^(-ikx)
Region II   ψ = C e^(κx) + D e^(-κx)
Region III  ψ = F e^(ikx)

k = sqrt(2mE) / ħ          κ = sqrt(2m(V0 - E)) / ħ
```

Requiring ψ and dψ/dx to be continuous at both edges of the barrier gives a 4×4 complex linear system for the unknowns B, C, D and F (the incident amplitude is set to 1). It is solved with NumPy. Then:

```
T = |F|²    (transmission probability)
R = |B|²    (reflection probability)
```

For E < V₀, κ is real and the wavefunction decays exponentially inside the barrier, with penetration depth 1/κ. For E > V₀, κ becomes imaginary and the particle passes over the barrier, but partial reflection still occurs.

The animated curve shows Re[ψ(x) e^(−iωt)], the stationary state evolving in time.

**Units:** energy in eV, length in nm, electron mass (ħ²/2mₑ = 0.0381 eV·nm²).

## Tech Stack

| Component | Library |
|-----------|---------|
| Language  | Python 3 |
| GUI       | Tkinter |
| Numerical solver | NumPy |
| Plotting  | Matplotlib (TkAgg backend) |

## Installation and Running

**1. Get the code**

```bash
git clone https://github.com/ARNAVI-KUMARI/quantum-tunneling-simulator.git
cd quantum-tunneling-simulator
```

**2. (Optional) create a virtual environment**

```bash
python -m venv venv
venv\Scripts\activate          # Windows
# source venv/bin/activate     # Linux / macOS
```

**3. Install dependencies**

```bash
pip install -r requirements.txt
```

Tkinter comes with the standard Python installer on Windows and macOS. On Ubuntu or WSL, install it with:

```bash
sudo apt install python3-tk
```

**4. Run the simulator**

```bash
python tunneling_simulator.py
```

## How to Use

| Control | Range | Default |
|---------|-------|---------|
| Particle energy E | 0.1 to 10 eV | 3.0 eV |
| Barrier height V₀ | 0.5 to 10 eV | 5.0 eV |
| Barrier width a | 0.1 to 2 nm | 0.2 nm |

1. Drag the sliders and watch the barrier, energy line and wavefunction change.
2. Read the transmission probability in the large number at the centre.
3. Try making the barrier wider or taller and see how quickly T falls.
4. Raise E above V₀ and watch the regime change to over-barrier transmission.
5. Use **Animate wave** to start or stop the wave motion, and **Reset** to return to the defaults.

## Validating the Solver

The physics file has a built-in self-test. Run it with:

```bash
python tunneling_physics.py
```

It checks, over a grid of energies, barrier heights and widths, that:
- R + T = 1 (probability is conserved)
- the numerical T matches the textbook closed-form T
- ψ is continuous at both barrier edges

## Project Structure

```
quantum-tunneling-simulator/
├── tunneling_simulator.py   # Tkinter GUI, plots and animation (run this)
├── tunneling_physics.py     # Physics engine: boundary matching, T and R, self-test
├── requirements.txt         # Dependencies
├── .gitignore
├── LICENSE
└── README.md
```


## Limitations and Future Work

- Models only a single **rectangular** barrier
- Could be extended to double barriers (resonant tunneling), triangular barriers and other shapes
- Could add wave-packet propagation and export of plots


## License

This project is licensed under the MIT License. See the [LICENSE](LICENSE) file for details.

---

<p align="center">
   <b>Built by a curious mess</b><br>
  <sub>Laziness is the mother of automation.</sub>
</p>