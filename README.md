![Series banner](media/banner.png)

One mechanical engineering build a day for 30 days, from **28 Nov to 27 Dec 2026**, covering machine design, structural FEA, CFD, heat transfer, mechanisms and vibration, and control systems.

Every build follows the same rule: **no result without a check.**

1. **Hand calc:** the answer I expect, worked out first.
2. **Model or code:** Fusion, OpenFOAM or my own Python solver.
3. **Compare:** the gap between the two, and where it comes from.
4. **Decide:** one design decision or one lesson on accuracy, stability or behaviour.

When the hand calc and the simulation disagree, the write-up says so and works out why.

Daily posts on X: **[@harrykesh067](https://x.com/harrykesh067)**

---

## The builds

💻 coding day · ⭐ block closer

### Block 1: Machine Design & CAD

| Day | Date | Build | Tools | Status |
|---|---|---|---|---|
| 01 | 28 Nov | [Gearbox output shaft: loads → fatigue sizing → parametric CAD](01_Gearbox_Output_Shaft/) | Python, Fusion | DONE✅️ |
| 02 | 29 Nov | [Spur gear pair: Lewis bending and AGMA contact stress](02_Spur_Gear_Pair/) | Python, Fusion | DONE✅️ |
| 03 | 30 Nov | [Bearing selection (L10 life) and split gearbox housing](03_Bearing_Selection_Housing/) | Python, Fusion | DONE✅️ |
| 04 | 01 Dec | [Eccentrically loaded bolted bracket + GD&T drawing](04_Bolted_Bracket_Drawing/) | Python, Fusion | DONE✅️ |
| 05 ⭐ | 02 Dec | [Single-stage gear reducer assembly](05_Single_Staged_Gear_Reducer_Assembly/) | Python, Fusion | IN PROGRESS🟡 |

### Block 2: Structural FEA

| Day | Date | Build | Tools | Status |
|---|---|---|---|---|
| 06 | 03 Dec | [Plate with a hole: stress concentration + mesh convergence](06_Plate_With_Hole/) | Fusion Simulation, Python | DONE✅️ |
| 07 | 04 Dec | [The floating slinky: a dropped spring modelled from scratch, checked against a real slinky](07_Slinky_Drop/) | Python (NumPy, Matplotlib) | DONE✅️ |
| 08 | 05 Dec | [Why falling chimneys snap in mid-air](08_Falling_Chimney/) | Python | DONE✅️ |
| 09 💻 | 06 Dec | [My own truss bridge solver: the diagonal that flips sign as a truck crosses](09_Truss_Bridge_Solver/) | Python (NumPy, Matplotlib) | DONE✅️ |
| 10 💻 ⭐ | 07 Dec | [Frame buckling and imperfection sensitivity](10_Frame_Buckling_Imperfections/) | Python (NumPy, SciPy, Matplotlib) | DONE✅️ |

### Block 3: CFD & Fluid Numerics

| Day | Date | Build | Tools | Status |
|---|---|---|---|---|
| 11 💻 | 08 Dec | TVD convection schemes, verified with manufactured solutions | Python | coming |
| 12 | 09 Dec | Turbulent backward-facing step vs experiment, with GCI | OpenFOAM, ParaView, Python | coming |
| 13 | 10 Dec | Cylinder wake: OpenFOAM vs my lattice Boltzmann solver | OpenFOAM, ParaView, Python | coming |
| 14 💻 | 11 Dec | Lid-driven cavity Navier–Stokes solver vs Ghia et al. | Python, OpenFOAM | coming |
| 15 ⭐ | 12 Dec | Orifice meter in CFD vs ISO 5167-2 | OpenFOAM, ParaView, Python | coming |

### Block 4: Heat Transfer

| Day | Date | Build | Tools | Status |
|---|---|---|---|---|
| 16 💻 | 13 Dec | 2D conduction solver: FTCS, Crank–Nicolson, ADI, verified by MMS | Python, Fusion Thermal | coming |
| 17 | 14 Dec | Heat sink optimisation: 30 W at 80 °C | Python, Fusion Thermal | coming |
| 18 | 15 Dec | Heated cavity vs de Vahl Davis, Ra 10³–10⁶ | OpenFOAM, ParaView, Python | coming |
| 19 💻 | 16 Dec | Shell-and-tube heat exchanger: design and optimisation | Python | coming |
| 20 ⭐ | 17 Dec | Shrink-fitted rotating hub: when does the fit let go? | Python, Fusion Simulation | coming |

### Block 5: Mechanisms & Vibration

| Day | Date | Build | Tools | Status |
|---|---|---|---|---|
| 21 💻 | 18 Dec | Wiper four-bar: optimal synthesis and inverse dynamics | Python, Fusion | coming |
| 22 | 19 Dec | Single-cylinder engine: burn model, balancing, flywheel | Python, Fusion | coming |
| 23 | 20 Dec | Cam design and follower jump: three motion laws, one spring | Python, Fusion | coming |
| 24 💻 | 21 Dec | Gearbox torsional model: Campbell diagram and forced response | Python, Fusion | coming |
| 25 ⭐ | 22 Dec | Motor bracket at resonance: stiffen it or add a tuned mass damper? | Fusion Simulation, Python | coming |

### Block 6: Control Systems

| Day | Date | Build | Tools | Status |
|---|---|---|---|---|
| 26 💻 | 23 Dec | DC motor: system ID, cascaded PI and a Kalman speed estimate | Python (python-control) | coming |
| 27 💻 | 24 Dec | Position servo by loop shaping, with backlash | Python (python-control) | coming |
| 28 💻 | 25 Dec | Active suspension: LQR, LQG and a random road | Python (python-control) | coming |
| 29 💻 | 26 Dec | Heated plate by MPC, on my own Day 16 conduction solver | Python (cvxpy, python-control) | coming |
| 30 💻 ⭐ | 27 Dec | Capstone: gearbox digital twin, start–stop duty vs Day 2 limits | Python (python-control) | coming |

The builds connect: the Day 5 gearbox returns on Days 24 and 30, and the Day 16 solver on Day 29.

---

## Warm-up projects

Built before the series started.

| Folder | What it is |
|---|---|
| [`-1_LatticeBoltzman_Solver`](-1_LatticeBoltzman_Solver/) | Interactive 2D wind tunnel in the browser: D2Q9 Lattice Boltzmann solver in NumPy, FastAPI WebSocket server, WebGL renderer. (A C++ rewrite is in progress). |
| [`00_Kalman_Filters`](00_Kalman_Filters/) | Linear and extended Kalman filters (work in progress). |
| [`-2_Cigeratte_Tip_CFD_Sim`](-2_Cigerrate_Tip_CFD_Sim)                                          | Simplified  Cigerrate  tip flume CFD simulation in OpenFOAM.                                                       |
| [`-3_Newton_Raphson`](-3_Newton_Raphson/) | Newton–Raphson root finder in Python, tested on √2 (quadratic convergence in 4 steps). |

---

## Repository layout

Each day gets its own folder, named `NN_Short_Name/`:

```
NN_Short_Name/
├── README.md        problem → hand calc → simulation or code → comparison → takeaway
├── *.py / *.ipynb   hand calcs, solvers, plotting
├── figures/         plots, contours and animations
└── cad/ or case/    Fusion exports and screenshots, or an OpenFOAM case (setup files only)
```

For OpenFOAM days, only the case setup (`0/`, `constant/`, `system/`) is committed. Run the case to regenerate the results.

## Running the code

Python 3.13, from the repository root:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r REQUIREMENTS.txt
```

Each day's README lists anything else it needs.

**Other tools:** Autodesk Fusion (CAD and Simulation), OpenFOAM in Docker, ParaView.

## Alongside this: Mathematics Behind Engineering

A slower, weekly series on X working through the mathematics under these tools: proofs, linear algebra, ODEs, PDEs and numerical analysis. Where a build uses an idea (the singular stiffness matrix on Day 9, eigenvalues on Day 24, least squares on Day 29), the maths posts pick it up.

One can check the side quest notes, code practice, [here](Mathematics_Series)

## Feedback

If you spot an error in a hand calc, a model set-up or the code, please open an issue or reply on X. Corrections get credited in the day's README.

**Anything that has used AI, directly or indirectly will be promptly reported in the code itself or README for that project, the goal is to learn and show up** !!

---

*Harikesh Pratap Verma · B.Tech Mechanical Engineering, IIT (ISM) Dhanbad*
