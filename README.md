# Bruno Lima MathProject 2026
## Predator–prey dynamics: the Canada lynx and the snowshoe hare

For over a century, the Hudson's Bay Company recorded how many lynx and hare pelts trappers sold each year. The numbers rise and fall in a regular cycle of roughly 10 years. This project uses Python to show that the **Lotka–Volterra differential equations** reproduce that cycle closely.

### Research question
> **Can a simple mathematical model, the Lotka–Volterra predator–prey equations, explain the ~10-year boom-and-bust cycle of lynx and hare populations, and what does the model tell us about the cause of the cycle?**

Sub-questions:
1. How long is the cycle, and does the predator lag behind the prey?
2. Can the model be fitted to the data, and how well does it fit?
3. Does the fitted model *predict* the cycle length and average population levels we observe?

### Dataset
`data/hudson_bay_lynx_hare.csv`: annual pelt counts (thousands) for 1900–1920.
Source: Odum (1953), *Fundamentals of Ecology*, distributed with the [Stan example models](https://github.com/stan-dev/example-models/tree/master/knitr/lotka-volterra).

> Assumption: pelt counts stand in for population size (trapping effort is roughly proportional to abundance).

### Repository structure
```
├── README.md                     project description (this file)
├── index.html                    project website (GitHub Pages)
├── analysis.py                   all analyses + figure generation
├── requirements.txt              Python dependencies
├── results.txt                   printed output of analysis.py
├── data/
│   └── hudson_bay_lynx_hare.csv  dataset (with source in header)
└── figures/                      generated figures, PDF + PNG
    ├── 01_time_series            populations over time
    ├── 02_phase_plane            lynx vs hare (data)
    ├── 03_periodogram            Fourier analysis of cycle length
    ├── 04_model_fit              Lotka–Volterra fit vs data
    └── 05_phase_portrait         direction field + fitted orbit
```

### Website
**[https://thehollow18.github.io/Bruno-Lima-Tejada-MathProject-2026/](https://thehollow18.github.io/Bruno-Lima-Tejada-MathProject-2026/)**

The source is `index.html` in the repository root. It uses the PNG figures from `figures/` and is published with GitHub Pages from the `main` branch.

### How to run
```bash
pip install -r requirements.txt
python analysis.py          # prints results (see results.txt), writes PDF + PNG figures to figures/
```

### The model
Let H(t) be the number of hares (prey) and L(t) the number of lynx (predators):

$$\frac{dH}{dt} = aH - bHL \qquad \frac{dL}{dt} = cHL - dL$$

| Parameter | Meaning |
|---|---|
| a | hare birth rate (without predators) |
| b | rate at which lynx kill hares |
| c | how efficiently eaten hares become new lynx |
| d | lynx death rate (without prey) |

### Method
1. **Exploratory analysis:** time series, phase plane, and lagged correlation.
2. **Fourier analysis:** a periodogram (FFT) to measure the cycle length.
3. **Parameter estimation:** solve the ODE numerically (`scipy.integrate.solve_ivp`) and fit *a, b, c, d* and the initial conditions by nonlinear least squares on log-populations (`scipy.optimize.least_squares`, 40 random starts).
4. **Stability analysis:** equilibrium point, Jacobian, eigenvalues, period, and the conserved quantity.

### Results

| Result | Value |
|---|---|
| Lag between hare and lynx peaks | about **2 years** (corr = 0.93 at a 2-year lag vs 0.07 with no lag) |
| Cycle length from the data (FFT) | hare **10.5 yr**, lynx **9.9 yr** |
| Fitted parameters | a = 0.540, b = 0.0272, c = 0.0237, d = 0.796 |
| Goodness of fit | R² = **0.94** (hare), **0.93** (lynx) |
| Equilibrium H\* = d/c, L\* = a/b | (33.6, 19.9) vs data means (34.1, 20.2) |
| Jacobian eigenvalues | ±0.656 i (purely imaginary, so the equilibrium is a **centre**) |
| Predicted period | 2π/√(ad) = 9.6 yr (linearised); **10.3 yr** (full orbit) |

Summary of the findings:
* **Prey leads, predator follows.** Hares peak first, and lynx peak about 2 years later. With more food, lynx multiply. Then predation drives the hares down, and the lynx starve in turn.
* **The model's equilibrium matches the long-run averages** of the data almost exactly.
* **The eigenvalues are purely imaginary**, so the model predicts closed orbits rather than a steady state. The period predicted from the fitted parameters (10.3 yr) agrees with the period measured directly by the FFT (≈10 yr).
* **Conserved quantity.** V(H,L) = cH − d ln H + bL − a ln L stays constant along each solution (numerically to within 4 × 10⁻⁸), which is why the orbits close.

### Answer to the research question
**Yes, largely.** The Lotka–Volterra model fits both species with R² ≈ 0.93–0.94. Using only the four fitted rates, it predicts a cycle of 10.3 years, compared with the ≈10 years measured independently by the Fourier analysis. Its equilibrium point matches the 21-year averages to within 2%. In the model, the cycle comes entirely from the predator–prey interaction: hares feed lynx, lynx eat hares, and the 2-year lag between their peaks keeps the oscillation going. The model is still a simplification (see Limitations).

### Figures
| | |
|---|---|
| ![](figures/01_time_series.png) | ![](figures/02_phase_plane.png) |
| ![](figures/03_periodogram.png) | ![](figures/04_model_fit.png) |
| ![](figures/05_phase_portrait.png) | |

PDF versions (vector, generated by `analysis.py`): [Time series](figures/01_time_series.pdf) · [Phase plane (data)](figures/02_phase_plane.pdf) · [Periodogram](figures/03_periodogram.pdf) · [Model fit](figures/04_model_fit.pdf) · [Phase portrait (model)](figures/05_phase_portrait.pdf)

### Limitations
* Only 21 data points (two cycles), so the parameter estimates are uncertain.
* The basic model has neutral cycles: any disturbance moves the system to a different orbit, whereas real populations return to a stable *limit cycle*. Extensions include logistic prey growth and a Holling type II functional response.
* Pelt counts depend on trapping effort and fur prices, not only on population size.
* The model ignores other factors such as vegetation, weather, and other predators.
