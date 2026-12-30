"""# BIPM Circular T intervals
"""

from datetime import datetime, timezone

import numpy as np

import tintervals as ti


def cirt_to_year_month(cirt):
    """Convert Circular T numbers to years and months."""
    years, months = np.divmod(np.asarray(cirt) - 313, 12)
    return 2014 + years, months + 1


def year_month_to_cirt(year, month):
    """Convert years and months to Circular T numbers."""
    year = np.asarray(year)
    month = np.asarray(month)

    if np.any((month < 1) | (month > 12)):
        raise ValueError("Month must be between 1 and 12")

    return 312 + 12 * (year - 2014) + month


def cirt_to_yymm(cirt):
    """Convert Circular T numbers to YYMM strings."""
    year, month = cirt_to_year_month(cirt)

    return np.char.mod("%04d", (year % 100) * 100 + month)[()]


def yymm_to_cirt(yymm):
    """Convert YYMM strings to Circular T numbers."""
    yymm = np.asarray(yymm)

    if np.any((np.char.str_len(yymm) != 4) | ~np.char.isdecimal(yymm)):
        raise ValueError("YYMM must contain exactly four digits")

    year, month = np.divmod(yymm.astype(int), 100)

    return year_month_to_cirt(2000 + year, month)


def cirt_to_mjd(cirt):
    """Convert Circular T numbers to MJD start-stop intervals."""
    cirt = np.asarray(cirt)

    month = np.datetime64("2014-01", "M") + (cirt - 313)
    next_month = month + 1

    epoch = np.datetime64("1858-11-17", "D")  # MJD 0

    start = (month.astype("datetime64[D]") - epoch).astype(int) - 1
    stop = (next_month.astype("datetime64[D]") - epoch).astype(int) - 1

    start -= (start + 1) % 5
    stop -= (stop + 1) % 5

    return np.stack((start, stop), axis=-1)


def mjd_to_cirt(mjd):
    """Return Circular T numbers containing the given MJD dates.

    Circular T intervals are considered half-open: [start, stop).
    """
    mjd = np.asarray(mjd)

    days = (mjd - (mjd + 1) % 5 + 5).astype("timedelta64[D]")

    dates = np.datetime64("1858-11-17", "D") + days
    months = dates.astype("datetime64[M]")

    return (months - np.datetime64("2014-01", "M")).astype(int) + 313


def yymm_to_mjd(yymm):
    """Convert Circular T YYMM strings to MJD start-stop intervals."""
    return cirt_to_mjd(yymm_to_cirt(yymm))


def mjd_to_yymm(mjd):
    """Return Circular T YYMM strings corresponding to the given MJD dates."""
    return cirt_to_yymm(mjd_to_cirt(mjd))


def cirt_vals(start, stop=None):
    """Return MJD intervals for Circular Ts between start and stop.

    Parameters
    ----------
    start : float or datetime
        Starting MJD or date.
    stop : float or datetime, optional
        Ending MJD or date. Defaults to the present day.

    Returns
    -------
    np.ndarray
        Array of shape (n, 2) containing MJD start-stop intervals.

    Notes
    -----
    Both the Circular T containing start and the Circular T
    containing stop are included, even when stop coincides with
    a Circular T boundary.
    """
    if isinstance(start, datetime):
        start = ti.datetime2mjd(start)

    if stop is None:
        stop = datetime.now(timezone.utc)

    if isinstance(stop, datetime):
        stop = ti.datetime2mjd(stop)

    first = mjd_to_cirt(start)
    last = mjd_to_cirt(stop)

    return cirt_to_mjd(np.arange(first, last + 1))
