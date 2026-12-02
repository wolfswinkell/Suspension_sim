# Motorcycle Suspension Simulation (Python)

A personal learning project: simulating how a motorcycle body responds to a road bump using a
simplified single-wheel model (one mass, one spring, one damper), solved with a 4th-order
Runge-Kutta (RK4) method written from scratch.

> Educational model with illustrative parameters. It is not a Honda model and uses no company data.

## Model

```
m * x'' = -k * (x - y) - c * (x' - y')
```

- `x`: body displacement, `y`: road profile (smooth raised-cosine bump)
- `m = 90 kg` (sprung mass carried by one wheel), `k = 20000 N/m`, natural frequency about 2.4 Hz
- Damping compared through the damping ratio `zeta = c / (2 * sqrt(k * m))`
- Bump: 5 cm high, 1 m long, ridden over at 30 km/h

## Validation

The RK4 solver was checked against the analytical free-vibration solution (underdamped case,
`zeta = 0.2`). Maximum difference: about `4e-11 m`.

## Results

| zeta | Peak displacement [mm] | Peak acceleration [m/s^2] | Settling time [s] |
|-----:|-----------------------:|--------------------------:|------------------:|
| 0.1  | 37.3 | 10.5 | 2.72 |
| 0.3  | 34.4 | 16.6 | 0.86 |
| 0.7  | 38.2 | 31.0 | 0.44 |
| 1.0  | 40.9 | 38.9 | 0.41 |

![Response](results/response.png)

**Observations**
- Low damping (`zeta = 0.1`) keeps oscillating long after the bump.
- Higher damping settles much faster, but the peak body acceleration grows. The bump is short, so
  it excites frequencies above the natural frequency, where a stiff damper passes more force to
  the body. This is the classic comfort versus settling-time trade-off in suspension tuning.

## Limitations

- Single mass only: no tire stiffness, unsprung mass, or nonlinear (asymmetric) damper.
- Parameters are illustrative, not measured from a real motorcycle.
- Peak accelerations are likely overestimated by the linear damper assumption.

## Run

```bash
pip install -r requirements.txt
python suspension_sim.py
```

## Next steps

- [ ] Add a two-mass model (body plus wheel with tire stiffness)
- [ ] Try different bump shapes and speeds
- [ ] Frequency response (Bode plot)

Author: [Ahmad Ilham Rama] | Physics, Universitas Gadjah Mada
