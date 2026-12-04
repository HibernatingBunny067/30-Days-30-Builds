# Cigarette Smoke Plume: CFD in OpenFOAM

![The plume at six moments: a mushroom cap climbs the box, then a steady thread breaks into curls higher up](figures/plume_snapshots.png)

A cigarette, 7 mm wide and 80 mm long, stands at the bottom centre of a 100 mm wide, 500 mm tall box of still room air. Its top 7 mm (the tip) is held hot. The tip heats the air next to it, the hot air becomes lighter, and gravity pushes it up as a plume. The smoke rides along with that hot air, so the temperature field shows where the smoke goes.

2D, laminar, `buoyantPimpleFoam`, OpenFOAM v2506 in Docker.

**Result in one line:** the hot air leaves the tip at 0.25 m/s (hand estimate 0.21 m/s), keeps speeding up to 0.68 m/s as it rises, at the rate laminar plume theory predicts, and then breaks into curls about 190 mm above the tip, like the smoke from a real cigarette.

## Setup

| | |
|---|---|
| Box | 100 mm wide × 500 mm tall. The floor is a wall; the left, right and top edges are open to the room |
| Cigarette | 7 mm × 80 mm, standing on the floor at the centre |
| Tip | top 7 mm × 7 mm of the cigarette, fixed at 800 K |
| Rest of cigarette, floor | walls that let no heat through |
| Air | starts still at 300 K and 1 bar |
| Gravity | 9.81 m/s² downward |
| Mesh | 55 406 cells, 0.35 mm at the tip, growing to 2–2.5 mm far from it |
| Run | 10 s, saved every 0.1 s, on 4 cores |

Nothing pushes the air: there is no inlet velocity. The flow comes only from the hot air being lighter than the cold air.

## Inputs

- **Tip temperature, 800 K (527 °C).** Measurements inside a smouldering cigarette coal give about 700–800 °C, and the outer surface is cooler. The plume speed hardly depends on this value: it scales with $\sqrt{g D (1 - T_{air}/T_{tip})}$, about 0.19 m/s at 600 K and 0.22 m/s at 1000 K.
- **Air properties.** Smoke is more than 99 % air, so it is simulated as air. Density comes from the ideal gas law, and viscosity from Sutherland's law, because it doubles between 300 K and 800 K.

## Why `buoyantPimpleFoam` and not `icoFoam`

`icoFoam` has no temperature, no gravity and a fixed density, so heating the tip would do nothing. `buoyantPimpleFoam` adds an energy equation, gravity, and a density that falls as the air heats up. That is what makes the air rise.

It solves for `p_rgh`, the pressure minus the weight of the air column, instead of `p`. `constant/hRef` puts the reference height at the top of the box. That makes the 1 bar held on the open top edge the real pressure there, so hot air can leave through the top. Without it, the lighter hot air meets a small pressure barrier at the top edge and spreads sideways along it.

## Hand calc first

Air heated by a tip of width $D$ from $T_{air}$ to $T_{tip}$ is lighter by the fraction $1 - T_{air}/T_{tip}$ (ideal gas, same pressure). Over a height of about $D$, buoyancy accelerates it to

$$U \approx \sqrt{g D \left(1 - \frac{T_{air}}{T_{tip}}\right)} = \sqrt{9.81 \times 0.007 \times \left(1 - \frac{300}{800}\right)} \approx 0.21 \text{ m/s}$$

This is a scale, not a prediction: it has no constant in front, so being within a few tens of percent is the most it can promise. It also says nothing about what happens higher up.

Higher up, the theory of a laminar plume rising from a hot line (a 2D plume) says the heat carried upward stays the same while the plume widens. The centreline speed then grows slowly with height $z$, as $z^{1/5}$, and the temperature rise falls as $z^{-3/5}$.

## Results

![Left: centreline speed against height, with the hand estimate and the z^(1/5) theory. Right: height of the first hot front against time](figures/plume_check.png)

| What | Hand calc or theory | Simulation | Gap |
|---|---|---|---|
| Speed 7 mm (one tip width) above the tip | 0.21 m/s | 0.25 m/s | +23 % |
| How the speed grows with height, 20–170 mm above the tip | $z^{0.20}$ | $z^{0.20}$ | none |
| How the temperature rise falls with height, same range | $z^{-0.60}$ | $z^{-0.58}$ | 3 % in the exponent |
| Fastest centreline speed (3–10 s average) | – | 0.68 m/s, 218 mm above the tip | – |
| Fastest air anywhere, any moment after 3 s | – | 0.95 m/s, inside the curls | – |
| Steady column ends (starts to sway) | – | about 190 mm above the tip | – |
| First hot front reaches the top of the box | – | 1.6 s, climbing at about 0.30 m/s | – |

Centreline values are averaged over 3–10 s, after the start-up cap has left the box. "Starts to sway" is the first height where the sideways velocity varies by more than 1 % of the upward speed.

**What the numbers say:**

1. **Near the tip, the hand calc is close.** 0.21 m/s against 0.25 m/s is a good result for a formula with no constant in it.
2. **The plume does not keep that speed.** It keeps speeding up: 0.42 m/s at 20 mm, 0.52 m/s at 50 mm, 0.68 m/s at 220 mm above the tip. The hand calc gives the speed of the air leaving the tip, not of the plume. A single speed for "the plume" does not exist.
3. **The steady part is a textbook laminar plume.** Fitting the simulation between 20 and 170 mm above the tip gives speed ∝ $z^{0.20}$ and temperature rise ∝ $z^{-0.58}$, against $z^{1/5}$ and $z^{-3/5}$ from theory. That's the strongest check in this project: the solver reproduces a known result I didn't put in.
4. **Above about 190 mm the column breaks up.** It starts to sway sideways, the sway grows as it rises, and it rolls up into curls (the 5 s and 8 s snapshots). The average speed drops because the hot air is no longer always on the centreline. Real cigarette smoke does the same: a smooth thread, then curls.
5. **The start-up puff is slower than the air behind it.** The first hot front climbs at about 0.30 m/s while the fastest air just below it moves at 0.6–0.9 m/s. The cap has to push still air out of the way, and the stem keeps feeding it, which is why it swells into a mushroom.

### Animation

<img src="figures/plume.gif" width="200" alt="Animation of the plume over 10 s">

10 s of simulated time, played in real time (one frame per saved step, 0.1 s). `figures/plume.mp4` is the same animation in 720 × 1280 for phones.

### Run

| | |
|---|---|
| Wall-clock time | 26 min on 4 cores (Docker on a Mac) |
| Time step | set by the Courant limit (max 0.5), about 0.35 ms by the end |
| Mass error | cumulative continuity error 6 × 10⁻⁶ |

## Files

| File | What it sets |
|---|---|
| `case/system/blockMeshDict` | the box and the cigarette (drawing at the top of the file) |
| `case/0/T` | 800 K on the tip, 300 K for incoming air |
| `case/0/U`, `p_rgh`, `p` | still air, open edges |
| `case/constant/thermophysicalProperties` | air |
| `case/constant/g`, `hRef` | gravity, pressure reference height (top of the box, 0.5 m) |
| `case/system/decomposeParDict` | split the mesh over 4 cores |
| `run.sh` | runs OpenFOAM through Docker |
| `plot_plume.py` | reads the results, prints the numbers in the table above and draws the figures |
| `figures/` | snapshots, comparison plot, animation |

## Running

```bash
./run.sh
```

This makes the mesh, runs the simulation on 4 cores and joins the pieces back together. Then open `case/case.foam` in ParaView and colour by `T`.

To get the numbers and figures (Python environment from the repository root, and `ffmpeg` for the animation):

```bash
./run.sh "postProcess -func writeCellCentres -latestTime"
python plot_plume.py
```

## Limits

- **2D.** The cigarette is really a cross-section of an infinitely long hot plate, so the plume is a sheet, not a round column. It rises in a similar way, but the numbers will not match a real cigarette exactly. A round plume follows different laws (its speed does not grow with height in the same way), and a 2D sheet breaks up differently from a 3D column.
- **No radiation and no burning.** The tip is just a surface held at 800 K.
- **The break-up height is not a firm number.** The set-up is perfectly symmetric and the air perfectly still, so the only thing that can start the sway is round-off error in the solver. In a room, draughts start it much sooner. The steady part of the plume is trustworthy; where exactly it starts to curl is not.
- **One mesh.** I haven't run a mesh study. Cells grow to 2 mm near the top, which is coarse for the curls up there.

## AI use

Claude (Claude Code) wrote `plot_plume.py` and helped write the hand calc and results sections of this README. All numbers come from this run's fields through that script. The modelling assumptions and case setup was done by me in OpenFOAM.
