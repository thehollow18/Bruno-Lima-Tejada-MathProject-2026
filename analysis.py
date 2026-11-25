"""
Predator-prey dynamics of the Canada lynx and snowshoe hare
(Hudson's Bay Company pelt records, 1900-1920).

Steps
  1. Explore the data (time series + phase plane).
  2. Measure the cycle length with a Fourier periodogram.
  3. Fit the Lotka-Volterra differential equations
         dH/dt = a*H - b*H*L        (hares: prey)
         dL/dt = c*H*L - d*L        (lynx: predator)
     by least squares on log-populations.
  4. Analyse the fitted model: equilibrium, Jacobian eigenvalues,
     predicted period, and the conserved quantity V(H, L).

Run:  python analysis.py      (PDF + PNG figures are written to ./figures)
"""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

ROOT = Path(__file__).parent
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)

# Chart styling: one color per species, used consistently in every figure.
HARE, LYNX = "#257de0", "#f47230"
TEXT, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({
    "figure.dpi": 150, "savefig.bbox": "tight", "font.size": 10,
    "axes.edgecolor": MUTED, "axes.labelcolor": TEXT, "axes.titlesize": 12,
    "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "xtick.color": MUTED, "ytick.color": MUTED, "legend.frameon": False,
    "lines.linewidth": 2,
})


def save(fig, name):
    """Export each figure as PDF (vector, for the report) and PNG (for the web)."""
    fig.savefig(FIG / f"{name}.pdf")
    fig.savefig(FIG / f"{name}.png")


# ----------------------------------------------------------------------------
# 1. Data
# ----------------------------------------------------------------------------
df = pd.read_csv(ROOT / "data" / "hudson_bay_lynx_hare.csv", comment="#")
t = df["Year"].to_numpy(float)
H = df["Hare"].to_numpy(float)
L = df["Lynx"].to_numpy(float)
t0 = t[0]

print("=== 1. Descriptive statistics (thousands of pelts) ===")
print(df[["Hare", "Lynx"]].describe().round(2).to_string())
print(f"Peak hare years: {t[np.argsort(H)[-2:]].astype(int)}  "
      f"Peak lynx years: {t[np.argsort(L)[-2:]].astype(int)}")
r = np.corrcoef(H, L)[0, 1]
lags = range(0, 5)
lagcorr = {k: np.corrcoef(H[: len(H) - k], L[k:])[0, 1] for k in lags}
best_lag = max(lagcorr, key=lagcorr.get)
print(f"Correlation hare vs lynx (same year): {r:.3f}")
print("Lagged correlation corr(H[t], L[t+k]): "
      + ", ".join(f"k={k}: {v:.3f}" for k, v in lagcorr.items()))
print(f"-> Lynx lag hares by about {best_lag} year(s).\n")

fig, ax = plt.subplots(figsize=(8, 4))
ax.plot(t, H, color=HARE, marker="o", ms=4, label="Hare (prey)")
ax.plot(t, L, color=LYNX, marker="o", ms=4, label="Lynx (predator)")
ax.text(t[-1] + 0.3, H[-1], "Hare", color=TEXT, va="center")
ax.text(t[-1] + 0.3, L[-1], "Lynx", color=TEXT, va="center")
ax.set(title="Hare and lynx pelts, Hudson's Bay Company, 1900–1920",
       xlabel="Year", ylabel="Pelts (thousands)", xlim=(t0 - 0.5, t[-1] + 2))
ax.xaxis.set_major_locator(plt.MultipleLocator(5))
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2)
save(fig, "01_time_series")
plt.close(fig)

fig, ax = plt.subplots(figsize=(5.5, 5))
ax.plot(H, L, color=MUTED, lw=1, zorder=1)
sc = ax.scatter(H, L, c=t, cmap=ListedColormap(plt.cm.Blues(np.linspace(0.35, 1, 256))), s=40, edgecolor="white",
                linewidth=1.5, zorder=2)
for i in (0, 4, 13, len(t) - 1):
    ax.annotate(int(t[i]), (H[i], L[i]), textcoords="offset points",
                xytext=(6, 4), fontsize=8, color=TEXT)
fig.colorbar(sc, ax=ax, label="Year", ticks=[1900, 1905, 1910, 1915, 1920])
ax.set(title="Phase plane: the populations orbit (counter-clockwise)",
       xlabel="Hare pelts (thousands)", ylabel="Lynx pelts (thousands)")
save(fig, "02_phase_plane")
plt.close(fig)


# ----------------------------------------------------------------------------
# 2. Periodogram (discrete Fourier transform)
# ----------------------------------------------------------------------------
def periodogram(x):
    x = x - x.mean()
    n = len(x)
    pad = 512  # zero-padding interpolates the spectrum for a smoother peak
    power = np.abs(np.fft.rfft(x, pad)) ** 2 / n
    freq = np.fft.rfftfreq(pad, d=1.0)  # cycles per year
    return freq[1:], power[1:]

print("=== 2. Fourier periodogram ===")
fig, ax = plt.subplots(figsize=(8, 4))
fft_period = {}
for name, x, col in (("Hare", H, HARE), ("Lynx", L, LYNX)):
    f, p = periodogram(x)
    mask = f >= 1 / 20  # ignore periods longer than the record
    peak = f[mask][np.argmax(p[mask])]
    fft_period[name] = 1 / peak
    print(f"{name}: dominant period = {1 / peak:.2f} years")
    ax.plot(1 / f[mask], p[mask] / p[mask].max(), color=col, label=name)
ax.set(title="Periodogram: both species cycle every ~10 years",
       xlabel="Period (years)", ylabel="Relative power", xlim=(2, 20))
ax.legend()
save(fig, "03_periodogram")
plt.close(fig)
print()


# ----------------------------------------------------------------------------
# 3. Fit the Lotka-Volterra model
# ----------------------------------------------------------------------------
def lotka_volterra(_, z, a, b, c, d):
    h, l = z
    return [a * h - b * h * l, c * h * l - d * l]


def simulate(theta, t_eval):
    a, b, c, d, h0, l0 = theta
    sol = solve_ivp(lotka_volterra, (t_eval[0], t_eval[-1]), [h0, l0],
                    args=(a, b, c, d), t_eval=t_eval, method="LSODA",
                    rtol=1e-8, atol=1e-10)
    return sol.y


def residuals(log_theta):
    theta = np.exp(log_theta)  # optimise on log-scale -> all params > 0
    y = simulate(theta, t)
    if y.shape[1] != len(t) or np.any(y <= 0):
        return np.full(2 * len(t), 1e3)
    # Log residuals: errors are multiplicative, peaks don't dominate the fit.
    return np.concatenate([np.log(y[0]) - np.log(H), np.log(y[1]) - np.log(L)])


# Multi-start: the loss surface of an ODE fit has many local minima.
rng = np.random.default_rng(0)
guess = np.array([0.55, 0.028, 0.024, 0.80, H[0], L[0]])
best = None
for k in range(40):
    start = np.log(guess) + (0 if k == 0 else rng.normal(0, 0.3, 6))
    fit = least_squares(residuals, start, method="lm", max_nfev=4000)
    if best is None or fit.cost < best.cost:
        best = fit
a, b, c, d, h0, l0 = theta = np.exp(best.x)

t_fine = np.linspace(t[0], t[-1], 600)
Hf, Lf = simulate(theta, t_fine)
Hm, Lm = simulate(theta, t)


def r2(obs, pred):
    return 1 - np.sum((obs - pred) ** 2) / np.sum((obs - obs.mean()) ** 2)


rmse = np.sqrt(np.mean(best.fun ** 2))
print("=== 3. Lotka-Volterra fit ===")
print(f"a (hare growth rate)        = {a:.4f} per year")
print(f"b (predation rate)          = {b:.5f} per (thousand lynx * year)")
print(f"c (lynx growth per hare)    = {c:.5f} per (thousand hares * year)")
print(f"d (lynx death rate)         = {d:.4f} per year")
print(f"H(1900) = {h0:.2f},  L(1900) = {l0:.2f}")
print(f"R^2 hare = {r2(H, Hm):.3f},  R^2 lynx = {r2(L, Lm):.3f},  "
      f"RMSE(log) = {rmse:.3f}\n")

fig, ax = plt.subplots(figsize=(8, 4))
ax.plot(t_fine, Hf, color=HARE, label="Hare – model")
ax.plot(t_fine, Lf, color=LYNX, label="Lynx – model")
ax.scatter(t, H, color=HARE, s=36, edgecolor="white", linewidth=1.5,
           zorder=3, label="Hare – data")
ax.scatter(t, L, color=LYNX, s=36, edgecolor="white", linewidth=1.5,
           zorder=3, label="Lynx – data")
ax.set(title="Lotka–Volterra model (lines) vs observed pelts (dots)",
       xlabel="Year", ylabel="Pelts (thousands)")
ax.xaxis.set_major_locator(plt.MultipleLocator(5))
ax.legend(ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.15))
save(fig, "04_model_fit")
plt.close(fig)


# ----------------------------------------------------------------------------
# 4. Mathematical analysis of the fitted model
# ----------------------------------------------------------------------------
H_eq, L_eq = d / c, a / b
J = np.array([[a - b * L_eq, -b * H_eq],
              [c * L_eq, c * H_eq - d]])          # Jacobian at equilibrium
eig = np.linalg.eigvals(J)
period_lin = 2 * np.pi / np.sqrt(a * d)

# Exact period of the fitted orbit: time between successive hare peaks.
t_long = np.linspace(t[0], t[0] + 60, 60001)
H_long = simulate(theta, t_long)[0]
pk = np.where((H_long[1:-1] > H_long[:-2]) & (H_long[1:-1] > H_long[2:]))[0] + 1
period_orbit = np.diff(t_long[pk]).mean()


def V(h, l):
    """Conserved quantity of Lotka-Volterra: constant along every orbit."""
    return c * h - d * np.log(h) + b * l - a * np.log(l)


v_vals = V(Hf, Lf)
print("=== 4. Model analysis ===")
print(f"Equilibrium (dH/dt = dL/dt = 0): H* = d/c = {H_eq:.1f},  "
      f"L* = a/b = {L_eq:.1f}")
print(f"Data means for comparison:      H  = {H.mean():.1f},  "
      f"L  = {L.mean():.1f}")
print(f"Jacobian at equilibrium:\n{np.round(J, 4)}")
print(f"Eigenvalues: {np.round(eig, 4)}  -> purely imaginary: a centre, "
      "so solutions are closed orbits (neutral cycles)")
print(f"Period, linearised 2*pi/sqrt(ad): {period_lin:.2f} years")
print(f"Period, full nonlinear orbit:     {period_orbit:.2f} years")
print(f"Period, data (FFT):               hare {fft_period['Hare']:.2f}, "
      f"lynx {fft_period['Lynx']:.2f} years")
print(f"Conserved quantity V along the fitted orbit: "
      f"min {v_vals.min():.6f}, max {v_vals.max():.6f} "
      f"(relative spread {np.ptp(v_vals) / abs(v_vals.mean()):.1e})")

# Phase portrait: direction field + family of orbits (level sets of V).
fig, ax = plt.subplots(figsize=(6, 5.5))
hg, lg = np.meshgrid(np.linspace(1, 95, 22), np.linspace(1, 75, 22))
dh, dl = lotka_volterra(0, [hg, lg], a, b, c, d)
norm = np.hypot(dh, dl)
ax.quiver(hg, lg, dh / norm, dl / norm, color="#c4c4c4", width=0.003,
          scale=30)
hh, ll = np.meshgrid(np.linspace(0.5, 100, 400), np.linspace(0.5, 80, 400))
ax.contour(hh, ll, V(hh, ll), levels=12, colors=MUTED, linewidths=0.7,
           alpha=0.6)
ax.plot(Hf, Lf, color=HARE, label="Fitted orbit")
ax.scatter(H, L, color=LYNX, s=36, edgecolor="white", linewidth=1.5,
           zorder=3, label="Data")
ax.scatter([H_eq], [L_eq], marker="X", s=90, color=TEXT, zorder=4,
           label=f"Equilibrium ({H_eq:.0f}, {L_eq:.0f})")
ax.set(title="Phase portrait of the fitted model",
       xlabel="Hares (thousands)", ylabel="Lynx (thousands)",
       xlim=(0, 100), ylim=(0, 80))
ax.legend(loc="upper right")
save(fig, "05_phase_portrait")
plt.close(fig)

print(f"\nFigures saved to {FIG.relative_to(ROOT)}/")
