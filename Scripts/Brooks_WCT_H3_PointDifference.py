"""Adapted Brooks (2003) Wavelet Covariance Transform (H3-only) and
all-day point-difference spike removal for CL51 ceilometer BLH retrieval.
"""

from __future__ import annotations

import numpy as np


def haar_cov(z, profile, dilations, translations=None):
    """Compute the Haar Wavelet Covariance Transform W_f(a, b) on a regular height grid.

    Parameters
    ----------
    z : array_like, shape (nz,)
        Regularly spaced height grid (meters).
    profile : array_like, shape (nz,)
        Vertical backscatter profile aligned with ``z``.
    dilations : float or array_like
        Wavelet dilation(s) ``a`` (meters).
    translations : array_like, optional
        Wavelet translation heights ``b``. Defaults to grid midpoints.

    Returns
    -------
    transform : ndarray, shape (len(b), len(a_values))
    a_values : ndarray, shape (len(a_values),)
    b : ndarray, shape (len(b),)
    variance : ndarray, shape (len(a_values),)
    """
    z = np.asarray(z, dtype=float)
    profile = np.asarray(profile, dtype=float)
    if z.ndim != 1 or profile.ndim != 1 or len(z) != len(profile) or len(z) < 2:
        raise ValueError("Brooks WCT requires 1D aligned z and profile arrays with len >= 2.")

    dz = float(z[1] - z[0])
    if dz <= 0 or not np.allclose(np.diff(z), dz, rtol=1e-5, atol=1e-8):
        raise ValueError("Brooks WCT requires a strictly increasing, regular height grid.")

    b = z[:-1] + dz / 2.0 if translations is None else np.asarray(translations, dtype=float)
    a_values = np.atleast_1d(dilations).astype(float)
    transform = np.full((len(b), len(a_values)), np.nan, dtype=float)

    finite = np.isfinite(profile)
    sums = np.r_[0.0, np.cumsum(np.where(finite, profile, 0.0))]
    missing = np.r_[0, np.cumsum(~finite)]
    eps = 1e-9 * dz

    for j, a in enumerate(a_values):
        if not np.isfinite(a) or a <= 0:
            continue
        half_a = 0.5 * a
        lo = np.searchsorted(z, b - half_a - eps, side="left")
        middle_left = np.searchsorted(z, b + eps, side="right")
        middle_right = np.searchsorted(z, b - eps, side="left")
        hi = np.searchsorted(z, b + half_a + eps, side="right")

        valid = ((b - z[0] + dz) > half_a) & (b < (z[-1] - half_a))
        valid &= (middle_left > lo) & (hi > middle_right)
        valid &= (missing[hi] - missing[lo]) == 0

        # Use symmetric half-window averages so odd a/dz cannot introduce DC bias
        n_low = np.maximum(middle_left - lo, 1)
        n_high = np.maximum(hi - middle_right, 1)
        mean_low = (sums[middle_left] - sums[lo]) / n_low
        mean_high = (sums[hi] - sums[middle_right]) / n_high
        coefficients = 0.5 * (mean_low - mean_high)
        transform[valid, j] = coefficients[valid]

    db = float(b[1] - b[0]) if len(b) > 1 else dz
    variance = np.nansum(transform ** 2, axis=0) * db
    return transform, a_values, b, variance


def brooks_h3_profile(
    z,
    profile,
    small_dilation=30.0,
    envelope_dilation=None,
    initial_dilation=180.0,
    max_iter=50,
):
    """Retrieve only H3 (height of maximum envelope Haar WCT) from a single profile.

    Fixes applied over the earlier adaptation:
    - Uses only H3 (envelope WCT peak height), avoiding false NaN failures when
      short-dilation H1/H2 inversion-limit peaks are absent.
    - Fixes the inverted fallback bounds (b1/b2) during iterative ``a2`` dilation
      estimation when the WCT curve does not drop below 0.5 * peak on one side.

    Returns
    -------
    dict
        Keys: ``H3``, ``A2``, ``fallback``, ``status``.
    """
    z = np.asarray(z, dtype=float)
    profile = np.asarray(profile, dtype=float)
    result = {
        "H3": np.nan,
        "A2": np.nan,
        "fallback": False,
        "status": "unresolved",
    }

    if len(z) < 4 or np.count_nonzero(np.isfinite(profile)) < 4:
        result["status"] = "insufficient_valid_data"
        return result

    if z[0] == 0.0:
        z, profile = z[1:], profile[1:]
        if len(z) < 4 or np.count_nonzero(np.isfinite(profile)) < 4:
            result["status"] = "insufficient_valid_data"
            return result

    dz = float(z[1] - z[0])
    da = 2.0 * dz
    minimum = max(da, np.floor(small_dilation / da) * da)
    a2 = float(envelope_dilation) if envelope_dilation is not None else float(initial_dilation)

    if envelope_dilation is None:
        power = 1.1
        for iteration in range(max_iter + 1):
            wf, _, b, _ = haar_cov(z, profile, [a2])
            w = wf[:, 0]
            finite_mask = np.isfinite(w)
            if not finite_mask.any():
                result["status"] = "no_positive_supported_peak"
                return result
            peak = float(np.nanmax(w))
            if peak <= 0.0:
                result["status"] = "no_positive_supported_peak"
                return result

            bp = float(np.min(b[w == peak]))
            finite_b = b[finite_mask]
            lower = b[finite_mask & (w < 0.5 * peak) & (b < bp)]
            upper = b[finite_mask & (w < 0.5 * peak) & (b > bp)]

            # Fixed fallback bounds: lower defaults to min finite height, upper to max
            b1 = float(lower.max()) if lower.size else float(finite_b.min())
            b2 = float(upper.min()) if upper.size else float(finite_b.max())

            previous = a2
            a2 = max(minimum, float(np.trunc((b2 - b1) / (power * da)) * da))
            if abs(a2 - previous) < 3.0 * da:
                break
            if (a2 - previous) > (z[-1] / 2.0):
                power *= 1.2
                a2 = float(initial_dilation)
            if iteration == max_iter:
                a2 = float(initial_dilation)
                result["fallback"] = True

    wf, _, b, _ = haar_cov(z, profile, [a2])
    envelope = wf[:, 0]
    if not np.isfinite(envelope).any():
        result["status"] = "no_positive_supported_peak"
        return result

    peak = float(np.nanmax(envelope))
    if peak <= 0.0:
        result["status"] = "no_positive_supported_peak"
        return result

    h3 = float(np.max(b[envelope == peak]))
    result.update({"H3": h3, "A2": float(a2), "status": "ok"})
    return result


def brooks_profile(z, profile, small_dilation=30.0, envelope_dilation=None):
    """Backward-compatible wrapper returning H3-only retrieval from Brooks WCT."""
    return brooks_h3_profile(
        z,
        profile,
        small_dilation=small_dilation,
        envelope_dilation=envelope_dilation,
    )


def _to_minutes(times, n, default_step_min=10.0):
    """Convert timestamps (datetime64, pandas Index/Series, or numeric) to float minutes."""
    if times is None:
        return np.arange(n, dtype=float) * float(default_step_min)

    arr = np.asarray(times)
    if len(arr) != n:
        raise ValueError(f"Length of times ({len(arr)}) must match length of h3 ({n}).")

    if np.issubdtype(arr.dtype, np.datetime64):
        t0 = arr[0]
        return (arr - t0).astype("timedelta64[ns]").astype(float) / 60e9

    return arr.astype(float)


def despike_h3_allday(
    h3,
    times=None,
    default_step_min=10.0,
    max_step_jump=600.0,
    rate_per_10min=150.0,
    max_bridge_jump=1200.0,
    max_gap_min=360.0,
    local_spike_jump=350.0,
    smooth_penalty=5e-4,
    interpolate=False,
):
    """Remove H3 spikes directly from all-day pairwise point differences |H3[i] - H3[j]|.

    How it works
    ------------
    1. **All-day pairwise point-difference backbone (Dynamic Programming)**:
       Computes the full pairwise difference matrix ``|H3[i] - H3[j]|`` and time
       separation ``t[i] - t[j]`` across all finite points in the day. Finds the
       longest (and smoothest) sequence of points whose pairwise jumps satisfy:
           ``|H3[i] - H3[j]| <= min(max_step_jump + rate_per_10min * (gap_steps - 1), max_bridge_jump)``
       Because cloud-induced spikes (single points, multi-point plateaus, or
       start/end-of-day jumps) sit far from the continuous diurnal BLH backbone,
       they are cleanly excluded even when consecutive cloud points are close
       to each other.
    2. **Local V-spike refinement**:
       Iteratively removes any remaining isolated 1-point extremum whose signed
       differences to both immediate kept neighbors share the same sign and exceed
       ``local_spike_jump`` (preserving real monotonic growth and collapse).

    Parameters
    ----------
    h3 : array_like, shape (n,)
        All-day WCT H3 time series (meters). May contain NaNs.
    times : array_like, optional
        Timestamps (datetime64 / pandas DatetimeIndex) or numeric time in minutes.
        If omitted, assumes uniform ``default_step_min`` spacing.
    default_step_min : float, default 10.0
        Time step in minutes when ``times`` is None.
    max_step_jump : float, default 600.0
        Maximum allowed physical H3 change (m) over a single 10-minute step.
    rate_per_10min : float, default 150.0
        Additional allowed H3 change (m) per extra 10-minute step across a gap.
    max_bridge_jump : float, default 1200.0
        Hard cap (m) on the height difference allowed when bridging a multi-step gap.
    max_gap_min : float, default 360.0
        Maximum time gap (minutes) across which two backbone points can connect.
    local_spike_jump : float or None, default 350.0
        Threshold (m) for removing sharp 1-point V-spikes after backbone extraction.
        Set to None or 0 to disable Stage 2.
    smooth_penalty : float, default 5e-4
        Small tie-breaking penalty favoring smoother jumps when path lengths match.
    interpolate : bool, default False
        If True, linearly interpolate interior removed spike gaps; otherwise set to NaN.

    Returns
    -------
    cleaned : ndarray, shape (n,)
        Despiked H3 series (meters), with spikes set to NaN (or interpolated).
    spike_mask : ndarray of bool, shape (n,)
        True at indices where a finite H3 point was flagged and removed as a spike.
    """
    h3 = np.asarray(h3, dtype=float)
    n = len(h3)
    t_all = _to_minutes(times, n, default_step_min=default_step_min)

    valid_idx = np.flatnonzero(np.isfinite(h3) & np.isfinite(t_all))
    m = len(valid_idx)
    if m < 3:
        return h3.copy(), np.zeros(n, dtype=bool)

    # Sort valid points by time in case input is unsorted
    order = np.argsort(t_all[valid_idx], kind="mergesort")
    valid_idx = valid_idx[order]
    t = t_all[valid_idx]
    y = h3[valid_idx]

    # Full all-day pairwise height-difference matrix: dh[j, i] = |H3[i] - H3[j]|
    dh = np.abs(y[:, None] - y[None, :])

    # Stage 1: Longest physically consistent trajectory via Dynamic Programming
    best = np.ones(m, dtype=float)
    parent = np.full(m, -1, dtype=int)
    denom = max(float(max_step_jump), 1.0)

    for i in range(1, m):
        for j in range(i - 1, -1, -1):
            gap_min = t[i] - t[j]
            if gap_min <= 0.0:
                continue
            if gap_min > max_gap_min:
                break
            gap_steps = gap_min / 10.0
            allowed = min(
                max_step_jump + rate_per_10min * max(0.0, gap_steps - 1.0),
                max_bridge_jump,
            )
            if dh[j, i] <= allowed:
                cand = best[j] + 1.0 - smooth_penalty * (dh[j, i] / denom)
                if cand > best[i]:
                    best[i] = cand
                    parent[i] = j

    end = int(np.argmax(best))
    keep_local = np.zeros(m, dtype=bool)
    cur = end
    while cur != -1:
        keep_local[cur] = True
        cur = parent[cur]

    # Stage 2: Remove sharp isolated 1-point V-spikes (same-sign jump up & back down)
    if local_spike_jump is not None and local_spike_jump > 0:
        changed = True
        while changed:
            changed = False
            kept = np.flatnonzero(keep_local)
            if len(kept) < 3:
                break
            for k in range(1, len(kept) - 1):
                p, c, q = kept[k - 1], kept[k], kept[k + 1]
                d_prev = y[c] - y[p]
                d_next = y[c] - y[q]
                if d_prev * d_next > 0.0:
                    span = max(t[q] - t[p], 1e-9)
                    frac = (t[c] - t[p]) / span
                    y_interp = y[p] + frac * (y[q] - y[p])
                    excursion = abs(y[c] - y_interp)
                    if (
                        excursion > local_spike_jump
                        and min(abs(d_prev), abs(d_next)) > local_spike_jump
                    ):
                        keep_local[c] = False
                        changed = True

    keep = np.zeros(n, dtype=bool)
    keep[valid_idx[keep_local]] = True
    spike_mask = np.isfinite(h3) & (~keep)

    cleaned = h3.copy()
    cleaned[spike_mask] = np.nan

    if interpolate and np.any(keep):
        kept_idx = np.flatnonzero(keep)
        t_min, t_max = t_all[kept_idx[0]], t_all[kept_idx[-1]]
        interp_mask = spike_mask & (t_all > t_min) & (t_all < t_max)
        if np.any(interp_mask):
            cleaned[interp_mask] = np.interp(
                t_all[interp_mask], t_all[kept_idx], cleaned[kept_idx]
            )

    return cleaned, spike_mask


def retrieve_and_despike_h3(
    z,
    backscatter_2d,
    times=None,
    small_dilation=30.0,
    envelope_dilation=None,
    mask_negative=True,
    **despike_kwargs,
):
    """Run H3-only Brooks WCT across a full day of profiles and remove spikes.

    Parameters
    ----------
    z : array_like, shape (nz,)
        Height grid (meters).
    backscatter_2d : array_like, shape (nt, nz)
        2D backscatter profiles (time x height), e.g. 10-minute averaged CL51 data.
    times : array_like, shape (nt,), optional
        Timestamps or minutes corresponding to each profile.
    mask_negative : bool, default True
        If True, mask negative backscatter values to NaN before WCT retrieval.
    **despike_kwargs
        Forwarded to :func:`despike_h3_allday`.

    Returns
    -------
    dict
        ``h3_raw``, ``h3_clean``, ``spike_mask``, ``a2``, ``status``.
    """
    profiles = np.asarray(backscatter_2d, dtype=float)
    if profiles.ndim != 2:
        raise ValueError("backscatter_2d must be a 2D array with shape (nt, nz).")

    nt = profiles.shape[0]
    h3_raw = np.full(nt, np.nan, dtype=float)
    a2_arr = np.full(nt, np.nan, dtype=float)
    statuses = []

    for i in range(nt):
        prof = profiles[i]
        if mask_negative:
            prof = np.where(prof < 0.0, np.nan, prof)
        res = brooks_h3_profile(
            z,
            prof,
            small_dilation=small_dilation,
            envelope_dilation=envelope_dilation,
        )
        h3_raw[i] = res["H3"]
        a2_arr[i] = res["A2"]
        statuses.append(res["status"])

    h3_clean, spike_mask = despike_h3_allday(h3_raw, times=times, **despike_kwargs)
    return {
        "h3_raw": h3_raw,
        "h3_clean": h3_clean,
        "spike_mask": spike_mask,
        "a2": a2_arr,
        "status": statuses,
    }


def plot_backscatter_jet_h3(
    times,
    z,
    backscatter_2d,
    h3_clean,
    h3_connected,
    spike_mask,
    title="Kolkata CL51 | Raw Backscatter (Jet) and Despiked WCT H3 (Connected)",
    subtitle="All-day point-difference spike removal; removed spike gaps linearly connected",
    vmin=0.0,
    vmax=10000.0,
    ylim=(0.0, 4500.0),
    save_path=None,
):
    """Plot 2D backscatter with Jet colormap and overlay connected despiked WCT H3.

    Parameters
    ----------
    times : array_like, shape (nt,)
        10-minute window timestamps (datetime64 or pandas DatetimeIndex).
    z : array_like, shape (nz,)
        Height grid (meters).
    backscatter_2d : array_like, shape (nt, nz)
        2D backscatter array (time x height); NaNs render in neutral grey.
    h3_clean : array_like, shape (nt,)
        Despiked H3 with spikes masked as NaN (``interpolate=False``).
    h3_connected : array_like, shape (nt,)
        Despiked H3 with removed interior spike gaps connected (``interpolate=True``).
    spike_mask : array_like of bool, shape (nt,)
        Boolean mask of removed spike points.
    save_path : str or Path, optional
        If provided, saves the PNG figure at 180 dpi.

    Returns
    -------
    fig, ax : matplotlib Figure and Axes
    """
    import matplotlib.pyplot as plt
    import matplotlib.dates as mdates

    t = np.asarray(times)
    z = np.asarray(z, dtype=float)
    bs = np.asarray(backscatter_2d, dtype=float)
    h3_clean = np.asarray(h3_clean, dtype=float)
    h3_connected = np.asarray(h3_connected, dtype=float)
    spike_mask = np.asarray(spike_mask, dtype=bool)

    kept_mask = np.isfinite(h3_clean)
    bridged_mask = spike_mask & np.isfinite(h3_connected)

    cmap = plt.get_cmap("jet").copy()
    cmap.set_bad(color="#808080")

    fig, ax = plt.subplots(figsize=(13.5, 5.8))
    fig.patch.set_facecolor("white")

    pcm = ax.pcolormesh(
        t,
        z,
        np.ma.masked_invalid(bs.T),
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
        shading="auto",
    )

    ax.plot(t, h3_connected, color="white", lw=3.2, alpha=0.9, zorder=4)
    ax.plot(
        t,
        h3_connected,
        color="#ff00ff",
        lw=1.8,
        zorder=5,
        label=f"Despiked WCT H3 — connected ({kept_mask.sum()} kept + {bridged_mask.sum()} connected)",
    )
    ax.scatter(
        t[kept_mask],
        h3_clean[kept_mask],
        facecolor="#ff00ff",
        edgecolor="white",
        linewidth=0.6,
        s=24,
        zorder=6,
        label=f"Kept WCT H3 points ({kept_mask.sum()})",
    )
    ax.scatter(
        t[bridged_mask],
        h3_connected[bridged_mask],
        facecolor="#00ffff",
        edgecolor="black",
        linewidth=0.8,
        s=34,
        marker="D",
        zorder=7,
        label=f"Connected gap points ({bridged_mask.sum()} removed spikes bridged)",
    )

    ax.set_ylim(*ylim)
    ax.set_ylabel("Height (m)", fontsize=11, fontweight="bold")
    ax.set_xlabel("Time (IST) — 10-minute window ends", fontsize=11, fontweight="bold")
    if np.issubdtype(t.dtype, np.datetime64):
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
        ax.xaxis.set_major_locator(mdates.HourLocator(interval=2))
    ax.set_title(f"{title}\n{subtitle}", fontsize=11.5, fontweight="bold", pad=8)
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=9)

    cbar = fig.colorbar(pcm, ax=ax, pad=0.015, aspect=26)
    cbar.set_label("Backscatter", fontsize=10.5, fontweight="bold")

    fig.tight_layout()
    if save_path is not None:
        fig.savefig(save_path, dpi=180, bbox_inches="tight")
    return fig, ax
