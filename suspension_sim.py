"""
Motorcycle suspension simulation (single wheel, mass-spring-damper).

Model:   m * x'' = -k * (x - y) - c * (x' - y')
    x = body (sprung mass) displacement [m]
    y = road profile (input) [m]

The ODE is solved with a 4th-order Runge-Kutta (RK4) method written from scratch.
The simulation drives the motorcycle body over a smooth raised-cosine bump and compares
several damping ratios. A validation step checks the RK4 solver against the analytical
free-vibration solution.

Simplified educational model with illustrative parameters: a personal project,
not a Honda model and not based on any company data.
"""

import os
import numpy as np
import matplotlib.pyplot as plt

# ----------------------------- Parameters ---------------------------------
M = 90.0             # sprung mass carried by one wheel (bike + rider share) [kg]
K = 20000.0          # spring stiffness [N/m]
BUMP_HEIGHT = 0.05   # bump height [m]
BUMP_LENGTH = 1.0    # bump length [m]
SPEED = 30 / 3.6     # vehicle speed [m/s] (30 km/h)
T_END = 3.0          # simulation time [s]
DT = 0.001           # time step [s]
ZETAS = [0.1, 0.3, 0.7, 1.0]   # damping ratios to compare

OMEGA_N = np.sqrt(K / M)        # natural frequency [rad/s]
C_CRIT = 2 * np.sqrt(K * M)     # critical damping [N.s/m]


# ----------------------------- Road input ---------------------------------
def road(t):
    """Smooth raised-cosine bump: returns road height y and its derivative y'.

    The profile starts and ends with zero slope, so the road velocity input
    has no sudden jumps.
    """
    t_bump = BUMP_LENGTH / SPEED
    if 0.0 <= t <= t_bump:
        w = 2 * np.pi / t_bump
        y = 0.5 * BUMP_HEIGHT * (1 - np.cos(w * t))
        dy = 0.5 * BUMP_HEIGHT * w * np.sin(w * t)
        return y, dy
    return 0.0, 0.0


# ----------------------------- ODE + RK4 ----------------------------------
def derivatives(t, state, c, road_fn):
    """state = [x, v]; returns [x', v']."""
    x, v = state
    y, dy = road_fn(t)
    a = (-K * (x - y) - c * (v - dy)) / M
    return np.array([v, a])


def rk4_step(t, state, dt, c, road_fn):
    k1 = derivatives(t, state, c, road_fn)
    k2 = derivatives(t + dt / 2, state + dt / 2 * k1, c, road_fn)
    k3 = derivatives(t + dt / 2, state + dt / 2 * k2, c, road_fn)
    k4 = derivatives(t + dt, state + dt * k3, c, road_fn)
    return state + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)


def simulate(c, road_fn=road, x0=0.0, v0=0.0):
    """Integrate the system; returns time, displacement, velocity, acceleration, road."""
    n = int(T_END / DT) + 1
    t = np.linspace(0.0, T_END, n)
    states = np.zeros((n, 2))
    states[0] = [x0, v0]
    for i in range(n - 1):
        states[i + 1] = rk4_step(t[i], states[i], DT, c, road_fn)
    accel = np.array([derivatives(t[i], states[i], c, road_fn)[1] for i in range(n)])
    road_profile = np.array([road_fn(ti)[0] for ti in t])
    return t, states[:, 0], states[:, 1], accel, road_profile


# ----------------------------- Validation ---------------------------------
def validate(zeta=0.2, x0=0.05):
    """Compare RK4 with the analytical free-vibration solution (no road input)."""
    c = zeta * C_CRIT
    t, x_num, _, _, _ = simulate(c, road_fn=lambda t: (0.0, 0.0), x0=x0)
    wd = OMEGA_N * np.sqrt(1 - zeta**2)
    x_exact = x0 * np.exp(-zeta * OMEGA_N * t) * (
        np.cos(wd * t) + zeta * OMEGA_N / wd * np.sin(wd * t))
    return np.max(np.abs(x_num - x_exact))


# ----------------------------- Metrics ------------------------------------
def metrics(t, x, accel):
    """Peak displacement, peak acceleration, and settling time (2% of peak)."""
    peak_x = np.max(np.abs(x))
    peak_a = np.max(np.abs(accel))
    band = 0.02 * peak_x
    outside = np.where(np.abs(x) > band)[0]
    settling = t[outside[-1]] if len(outside) else 0.0
    return peak_x, peak_a, settling


# ----------------------------- Main ---------------------------------------
def main():
    os.makedirs("results", exist_ok=True)

    err = validate()
    print(f"Validation: max |RK4 - analytical| = {err:.2e} m\n")

    print(f"{'zeta':>5} {'peak x [mm]':>12} {'peak a [m/s2]':>14} {'settling [s]':>13}")
    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True)

    for zeta in ZETAS:
        c = zeta * C_CRIT
        t, x, v, a, y = simulate(c)
        px, pa, ts = metrics(t, x, a)
        print(f"{zeta:>5.1f} {px*1000:>12.1f} {pa:>14.2f} {ts:>13.2f}")
        axes[0].plot(t, x * 1000, label=f"zeta = {zeta}")
        axes[1].plot(t, a, label=f"zeta = {zeta}")

    axes[0].plot(t, y * 1000, "k--", label="road bump")
    axes[0].set_ylabel("Body displacement [mm]")
    axes[0].set_title("Motorcycle suspension (single wheel): response to a smooth bump")
    axes[1].set_ylabel("Body acceleration [m/s^2]")
    axes[1].set_xlabel("Time [s]")
    for ax in axes:
        ax.grid(True, alpha=0.3)
        ax.legend()
    plt.tight_layout()
    plt.savefig("results/response.png", dpi=150)
    print("\nSaved plot to results/response.png")


if __name__ == "__main__":
    main()
