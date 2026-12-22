"""Analysis helpers for OC6 Phase Ia LC2.1 (forced surge oscillation of the DeepCwind semisubmersible).

All quantities are handled at FULL scale (Froude scaling, rho = 1025 kg/m^3), matching the
OC6 Phase Ia convention. Kynema runs are performed at 1:50 model scale and converted here.

Methods follow:
  - OC6 Phase Ia definition document (NREL/TP-5000-80803): .hyd files = hydrodynamic load only,
    20 oscillation periods, force Fx and moment My about the origin (main-column centre, SWL).
  - Robertson et al. 2020 (J. Phys. Conf. Ser. 1618 032033): "PSD sum" metric over +/-10% of the
    oscillation frequency (Figs. 5a, 6a).
  - Li & Bachynski-Polic 2021 (Ocean Eng. 232 109130): first-harmonic decomposition into
    added mass (in phase with acceleration) and damping (in phase with velocity).
"""
import re
import numpy as np

LF = 50.0                 # model scale factor
RHO = 1025.0              # full-scale water density (kg/m^3)
VOL = 14039.8             # full-scale displaced volume (m^3), definition document Table 3
AMPLITUDE_FS = 40.11      # LC2.1 amplitude (m), full scale
PERIOD_FS = 105.0         # LC2.1 period (s), full scale (definition document Table 10)


# --------------------------------------------------------------------------------------------
# Loading
# --------------------------------------------------------------------------------------------
class Series:
    """Time series of forced motion x, surge force Fx, pitch moment My (full scale)."""

    def __init__(self, label, t, x, Fx, My, style=None):
        self.label = label
        self.t = np.asarray(t, float)
        self.x = np.asarray(x, float)
        self.Fx = np.asarray(Fx, float)
        self.My = np.asarray(My, float)
        self.style = style or {}

    def window(self, t0, t1):
        m = (self.t >= t0) & (self.t < t1)
        return Series(self.label, self.t[m], self.x[m], self.Fx[m], self.My[m], self.style)


def load_oc6(file, label, style=None):
    """Load an OC6 LC2 .hyd file (participant formats vary: tabs/commas/spaces, optional header)."""
    rows = []
    with open(file, encoding='latin-1') as f:  # some participant headers contain non-UTF-8 bytes
        for line in f:
            parts = [p for p in re.split(r'[,\s]+', line.strip()) if p]
            try:
                vals = [float(p) for p in parts[:4]]
            except ValueError:
                continue  # header line
            if len(vals) == 4:
                rows.append(vals)
    d = np.array(rows)
    return Series(label, d[:, 0], d[:, 1], d[:, 2], d[:, 3], style)


def load_kynema(file, label, amplitude=AMPLITUDE_FS / LF, period=PERIOD_FS / np.sqrt(LF), style=None,
                rho_model=RHO):
    """Load Kynema-UGF surface_force_and_moment output (model scale) and convert to full scale.

    Columns: Time Fpx Fpy Fpz Fvx Fvy Fvz Mtx Mty Mtz Y+min Y+max.
    Motion is the prescribed x = A sin(2 pi t / T). Moments are output about the fixed origin;
    My is shifted to the displaced body origin (My + Fz * x), as in the OC6 outputs.
    rho_model is the water density used in the simulation. Like the OC6 data, full-scale loads
    use rho = 1025 kg/m^3, so loads are scaled by (RHO / rho_model) * LF^3 (forces) or LF^4
    (moments). Runs before Nov 2026 used 1025 at model scale; the MARIN basin water is 998.6.
    """
    d = np.loadtxt(file, skiprows=1)
    t = d[:, 0]
    x = amplitude * np.sin(2.0 * np.pi / period * t)
    Fx = d[:, 1] + d[:, 4]
    Fz = d[:, 3] + d[:, 6]
    My = d[:, 8] + Fz * x
    rr = RHO / rho_model
    return Series(label, t * np.sqrt(LF), x * LF, rr * Fx * LF**3, rr * My * LF**4, style)


# --------------------------------------------------------------------------------------------
# Harmonic analysis
# --------------------------------------------------------------------------------------------
def harmonic_fit(t, y, omega, nharm=5):
    """Least-squares fit y = c0 + sum_n [a_n cos(n w t) + b_n sin(n w t)].
    Returns c0 and complex coefficients C_n = a_n - i b_n (so y_n = Re(C_n e^{i n w t}))."""
    cols = [np.ones_like(t)]
    for n in range(1, nharm + 1):
        cols += [np.cos(n * omega * t), np.sin(n * omega * t)]
    A = np.column_stack(cols)
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    C = np.array([coef[2 * n - 1] - 1j * coef[2 * n] for n in range(1, nharm + 1)])
    return coef[0], C


def analyze(s, omega=2 * np.pi / PERIOD_FS, nharm=5):
    """Harmonic decomposition of Fx and My relative to the measured/prescribed motion.

    With x = Re(X e^{iwt}) and F = -m_a xdd - B xd (first harmonic):
        F1 / X1 = w^2 m_a - i w B   ->   m_a = Re(F1/X1)/w^2,  B = -Im(F1/X1)/w
    Ca = m_a / (rho V). B_q = B / (8/(3 pi) w A) is the equivalent quadratic damping coefficient
    (N s^2/m^2) whose linearization gives B (Li & Bachynski-Polic 2021).
    The same decomposition of My gives the moment "added inertia coupling" and "damping coupling".
    """
    _, X = harmonic_fit(s.t, s.x, omega, nharm)
    X1 = X[0]
    A = abs(X1)
    out = {'label': s.label, 'A': A, 'omega': omega}
    for name, y in (('Fx', s.Fx), ('My', s.My)):
        mean, C = harmonic_fit(s.t, y, omega, nharm)
        H = C[0] / X1
        out[name] = {
            'mean': mean,
            'amp': np.abs(C),                      # harmonic amplitudes n = 1..nharm
            'phase_deg': np.degrees(np.angle(H)),  # phase of 1st harmonic relative to motion
            'inertia': H.real / omega**2,          # in phase with -acceleration (added mass for Fx)
            'damping': -H.imag / omega,            # in phase with -velocity
        }
    out['Ca'] = out['Fx']['inertia'] / (RHO * VOL)
    out['B'] = out['Fx']['damping']
    out['Bq'] = out['B'] / (8.0 / (3.0 * np.pi) * omega * A)
    out['x_phase'] = np.angle(X1)
    return out


# --------------------------------------------------------------------------------------------
# OC6 PSD-sum metric (Robertson et al. 2020)
# --------------------------------------------------------------------------------------------
def psd_sum(t, y, f0=1.0 / PERIOD_FS, band=0.10):
    """Sum of the one-sided, unsmoothed PSD over f0*(1 +/- band), times df (i.e. band variance)."""
    dt = np.median(np.diff(t))
    y = y - np.mean(y)
    n = len(y)
    Y = np.fft.rfft(y)
    f = np.fft.rfftfreq(n, dt)
    S = 2.0 * np.abs(Y) ** 2 * dt / n
    S[0] /= 2.0
    if n % 2 == 0:
        S[-1] /= 2.0
    df = f[1] - f[0]
    m = (f >= f0 * (1 - band)) & (f <= f0 * (1 + band))
    return np.sum(S[m]) * df


# --------------------------------------------------------------------------------------------
# Phase averaging
# --------------------------------------------------------------------------------------------
def motion_phase(s, omega=2 * np.pi / PERIOD_FS):
    """Phase theta in [0, 1) of each sample, defined so that x ~ A sin(2 pi theta)."""
    _, X = harmonic_fit(s.t, s.x, omega, 1)
    # x1 = Re(X e^{iwt}) = |X| cos(wt + arg X) = |X| sin(wt + arg X + pi/2)
    return np.mod((omega * s.t + np.angle(X[0]) + np.pi / 2) / (2 * np.pi), 1.0)


def phase_average(s, y, nbins=100, omega=2 * np.pi / PERIOD_FS):
    th = motion_phase(s, omega)
    idx = np.minimum((th * nbins).astype(int), nbins - 1)
    centers = (np.arange(nbins) + 0.5) / nbins
    mean = np.array([y[idx == k].mean() if np.any(idx == k) else np.nan for k in range(nbins)])
    std = np.array([y[idx == k].std() if np.any(idx == k) else np.nan for k in range(nbins)])
    return centers, mean, std


def cycles(s, y, omega=2 * np.pi / PERIOD_FS):
    """Split into individual cycles; returns list of (theta, y) per complete cycle."""
    th = motion_phase(s, omega)
    wraps = np.where(np.diff(th) < -0.5)[0] + 1
    return [(th[a:b], y[a:b]) for a, b in zip(wraps[:-1], wraps[1:])]
