"""Number-counts slope x measurement (Session 5; blind-safe -- non-directional).

x is the Ellis-Baldwin integral count slope at the flux/mag limit, x = 2.5 * dlog10 N/dm.
For a magnitude-limited sample with no incompleteness rollover, x is the local log-counts
slope evaluated AT the limit; the systematic is the fit-window choice (the log-counts are
mildly convex). We fit by Poisson-weighted linear regression over a band of windows ending
at the limit and report the central value + statistical (fit) + systematic (window) errors.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

MAG_TO_X = 2.5  # x = 2.5 * dlog10 N / dm  (flux S ~ 10^(-0.4 m) -> dlogS = -0.4 dm)

# WISE Vega zero-point flux densities [Jy] and band wavelengths [um] (Wright et al. 2010 /
# Jarrett et al. 2011) for the W1-W2 -> spectral-index conversion. f_nu ~ nu^-alpha.
W1_F0_JY, W2_F0_JY = 309.54, 171.787
W1_LAM_UM, W2_LAM_UM = 3.3526, 4.6028
_LOG_NU_RATIO = np.log10(W2_LAM_UM / W1_LAM_UM)          # log10(nu_W1/nu_W2)
_LOG_F0_RATIO = np.log10(W1_F0_JY / W2_F0_JY)


def alpha_from_w1w2(w1_minus_w2: np.ndarray) -> np.ndarray:
    """Ellis-Baldwin spectral index alpha (S_nu ~ nu^-alpha) from the WISE W1-W2 Vega color.

    Verified to reproduce the CatWISE catalog's alpha_W1 column at the median (1.12).
    """
    w1_minus_w2 = np.asarray(w1_minus_w2, float)
    log_f_ratio = _LOG_F0_RATIO - 0.4 * w1_minus_w2     # log10(f_nu(W1)/f_nu(W2))
    return -log_f_ratio / _LOG_NU_RATIO


@dataclass(frozen=True)
class CountSlope:
    x_central: float
    x_stat: float          # statistical (Poisson fit) error at the central window
    x_syst: float          # systematic spread across the window band
    x_total: float         # stat (+) syst in quadrature
    turnover_mag: float     # differential-count peak (incompleteness onset; nan if none below lim)
    central_window: tuple
    per_window: list        # [(lo, hi, x, x_err), ...]


def differential_counts(mags: np.ndarray, lo: float, hi: float, binwidth: float):
    edges = np.arange(lo, hi + 1e-9, binwidth)
    N, _ = np.histogram(mags, bins=edges)
    centers = 0.5 * (edges[:-1] + edges[1:])
    return centers, N


def _fit_slope(centers, N, wlo, whi):
    """Poisson-weighted linear fit of log10 N vs mag in [wlo, whi]; returns (slope, slope_err)."""
    m = (centers >= wlo) & (centers <= whi) & (N > 0)
    x = centers[m]
    y = np.log10(N[m])
    sigma = 1.0 / (np.log(10) * np.sqrt(N[m]))  # Poisson error on log10 N
    w = 1.0 / sigma**2
    # weighted least squares for slope
    Sw = w.sum(); Sx = (w * x).sum(); Sy = (w * y).sum()
    Sxx = (w * x * x).sum(); Sxy = (w * x * y).sum()
    denom = Sw * Sxx - Sx**2
    slope = (Sw * Sxy - Sx * Sy) / denom
    slope_err = np.sqrt(Sw / denom)
    return slope, slope_err


def measure_x_integral(mags: np.ndarray, mag_lim: float, pinned_width: float = 1.0,
                       widths=(0.4, 0.6, 0.8, 1.0, 1.2, 1.4), binstep: float = 0.1) -> CountSlope:
    """A3-pinned x: slope of the INTEGRAL counts N(<m) at the limit (the literal Ellis-Baldwin
    object), x = 2.5 * dlog10 N(<m)/dm, Poisson-weighted over [mag_lim - width, mag_lim].

    The integral-count slope is the quantity in the E-B formula and is far more window-stable
    than the differential slope. The pinned central uses `pinned_width` (the standard 1 mag);
    the systematic is the spread across `widths`.
    """
    mags = mags[mags <= mag_lim]

    def slope_for(width):
        ms = np.arange(mag_lim - width, mag_lim + 1e-9, binstep)
        Ncum = np.array([np.count_nonzero(mags < m) for m in ms], float)
        good = Ncum > 0
        ms, Ncum = ms[good], Ncum[good]
        y = np.log10(Ncum)
        wts = (np.log(10) * np.sqrt(Ncum)) ** 2  # 1/sigma^2, sigma = 1/(ln10 sqrt N)
        Sw = wts.sum(); Sx = (wts * ms).sum(); Sy = (wts * y).sum()
        Sxx = (wts * ms * ms).sum(); Sxy = (wts * ms * y).sum()
        den = Sw * Sxx - Sx**2
        slope = (Sw * Sxy - Sx * Sy) / den
        serr = np.sqrt(Sw / den)
        return MAG_TO_X * slope, MAG_TO_X * serr

    per = [(mag_lim - w, mag_lim, *slope_for(w)) for w in widths]
    xs = np.array([p[2] for p in per])
    cw = [p for p in per if abs((p[1] - p[0]) - pinned_width) < 1e-9][0]
    x_central, x_stat = cw[2], cw[3]
    x_syst = float(np.std(xs))
    return CountSlope(
        x_central=float(x_central), x_stat=float(x_stat), x_syst=x_syst,
        x_total=float(np.hypot(x_stat, x_syst)), turnover_mag=float("nan"),
        central_window=(cw[0], cw[1]), per_window=[(p[0], p[1], p[2], p[3]) for p in per],
    )


def measure_x(mags: np.ndarray, mag_lim: float, window_widths=(0.4, 0.6, 0.8, 1.0, 1.2),
              central_width: float = 0.8, binwidth: float = 0.1) -> CountSlope:
    """Measure x at mag_lim over a band of windows [mag_lim - width, mag_lim]."""
    mags = mags[mags <= mag_lim]
    centers, N = differential_counts(mags, mag_lim - max(window_widths) - 0.5, mag_lim, binwidth)
    # incompleteness check: differential-count peak below the limit would indicate a turnover
    turn = centers[np.argmax(N)] if len(N) else float("nan")

    per = []
    for wdt in window_widths:
        slope, serr = _fit_slope(centers, N, mag_lim - wdt, mag_lim - binwidth / 2)
        per.append((mag_lim - wdt, mag_lim, MAG_TO_X * slope, MAG_TO_X * serr))

    xs = np.array([p[2] for p in per])
    cw = [p for p in per if abs((p[1] - p[0]) - central_width) < 1e-9][0]
    x_central, x_stat = cw[2], cw[3]
    x_syst = float(np.std(xs))
    x_total = float(np.hypot(x_stat, x_syst))
    return CountSlope(
        x_central=float(x_central), x_stat=float(x_stat), x_syst=x_syst, x_total=x_total,
        turnover_mag=float(turn), central_window=(cw[0], cw[1]), per_window=per,
    )
