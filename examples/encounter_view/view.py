#!/usr/bin/env python3
## @file view.py
# @brief Draw an offline SciencePlots encounter sheet from a CDM and native Conjkit calculations.
# @author Watson
"""Render one page per message. Each page is an independent ground study."""
import argparse
from decimal import Decimal, InvalidOperation
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Circle
from matplotlib.ticker import MaxNLocator
import numpy as np
import scienceplots  # noqa: F401  Imported to register its styles before selecting them.


## @brief Method labels for the numerical selector codes in sequence.hpp.
METHOD = {0: "Unresolved", 10: "2D disk", 20: "Hall reduction", 25: "Hall reduction",
          26: "Reduced plane", 30: "Hall 3D", 35: "Extended 3D", 36: "Plane substitution"}
## @brief Page size in inches and the print palette.
W, H = 7.16, 8.86
## @brief Main type, secondary labels and grid lines.
INK, MUTED, GRID = "#132e44", "#465e70", "#cbd8df"
## @brief Geometry, rate and combined-radius colors.
BLUE, TEAL, RUST = "#185c96", "#006d65", "#b43b0b"


## @brief Read display labels from the same KVN bytes sent to Conjkit.
# @param raw Original CDM bytes.
# @return Header and two object dictionaries. Conjkit validates numerical inputs.
def fields(raw):
    header, objects = {}, []
    for line in raw.decode("utf-8-sig").splitlines():
        key, sep, value = line.partition("=")
        key = key.strip()
        if not sep or key.startswith("COMMENT"):
            continue
        if key == "OBJECT":
            objects.append({})
        target = objects[-1] if objects else header
        if key in target:
            raise ValueError("duplicate CDM field " + key)
        target[key] = value.strip()
    if len(objects) != 2:
        raise ValueError("expected two CDM objects")
    return header, objects


## @brief Retain the decimal token for a provider probability, including subnormal tails.
# @param header Original message labels.
# @return Valid decimal probability or None when absent.
def provider_pc(header):
    if "COLLISION_PROBABILITY" not in header:
        return None
    try:
        value = Decimal(header["COLLISION_PROBABILITY"])
    except InvalidOperation as error:
        raise ValueError("invalid reported probability") from error
    if not value.is_finite() or not 0 <= value <= 1:
        raise ValueError("invalid reported probability")
    return value


## @brief Compute a log coordinate without first rounding decimal probabilities to binary64.
# @param value Positive native or provider estimate.
# @return Dimensionless base-ten logarithm.
def log_pc(value):
    return float(value.log10()) if isinstance(value, Decimal) else math.log10(value)


## @brief Project the relative orbit onto the primary RTN frame frozen at reported TCA.
# @param rec Native inertial states and time-tagged relative positions.
# @return Array of seconds and fixed radial, transverse and normal components in meters.
def rtn_track(rec):
    r, v = np.asarray(rec["state"])[0].reshape(2, 3)
    radial = r / np.linalg.norm(r)
    normal = np.cross(radial, v)
    normal /= np.linalg.norm(normal)
    frame = np.column_stack([radial, np.cross(normal, radial), normal])
    track = np.asarray(rec["track"])
    return np.column_stack([track[:, 0], track[:, 1:] @ frame])


## @brief Embed a nominal track and encounter summary, escaping HTML in object labels.
# @param events Individual snapshots in the order used for the static report.
# @return One offline HTML viewer with no references to local paths or other files.
def orbit_page(events):
    pages = []
    for index, event in enumerate(events, 1):
        rec = event["selected"]
        rows = estimates(event)
        names = [obj.get("OBJECT_NAME") or obj["OBJECT_DESIGNATOR"] for obj in event["objects"]]
        tca = event["header"]["TCA"].rstrip("Z").replace("T", " ") + " UTC"
        track = rec.get("track_rtn_m")
        if track is None:
            track = rtn_track(rec).tolist() if rec.get("track") else []
        pages.append(dict(title=f"{index:02d}    " + " / ".join(names) + "   ·   " + tca[:19],
                          tca=tca, radius_m=rec["radius_m"], track=track,
                          status=highlight(rec, rows, event["cut"], event["alternative"]),
                          values=[name + "   " + display_pc(prob, event["cut"])
                                  for name, _, prob, _, _ in rows],
                          method=METHOD.get(rec.get("method"), "Unavailable"), cut=event["cut"],
                          forced=rec.get("forced", False),
                          rate_status=rec.get("diagnostic", {}).get("status", "unknown"),
                          peak_s=rec["peak_s"] if rec.get("nc") else None))
    data = json.dumps(pages, allow_nan=False, ensure_ascii=True).replace("<", r"\u003c")
    template = Path(__file__).with_name("orbit.html").read_text(encoding="utf-8")
    if template.count("/*CONJKIT_DATA*/[]") != 1:
        raise ValueError("invalid orbit viewer template")
    return template.replace("/*CONJKIT_DATA*/[]", data)


## @brief Hash a finite scientific record using deterministic key order.
# @param record Scientific data without timing telemetry or host paths.
# @return Hexadecimal SHA-256 digest.
def digest(record):
    canonical = json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(canonical.encode("ascii")).hexdigest()


## @brief Name unresolved selector issues independently of the selected method's short name.
# @param selected Native snapshot with the complete stage evidence.
# @return Ordered, unique unresolved issue labels.
def issues(selected):
    names = ("missing support", "time span", "accuracy", "covariance", "execution",
             "saturation", "count only", "precision")
    return list(dict.fromkeys(names[r["issue"]] for r in selected.get("reasons", [])
                              if r["resolved_by"] is None))


## @brief Run the example driver with explicit authority for additional native work.
# @param raw Unmodified KVN input.
# @param driver Trusted local Conjkit executable.
# @param offset TAI minus UTC in seconds at TCA.
# @param shared Enable the paired density responses.
# @param radius Optional combined radius override in meters.
# @param rate_samples Optional extra integration budget. Omit to use only automatic work.
# @param allow_unavailable Keep a validated observation even if the local plane is unavailable.
# @return Decoded numeric snapshot with isolated selected and diagnostic identities.
def snapshot(raw, driver, offset, shared, radius, rate_samples=None, allow_unavailable=False):
    cmd = [str(Path(driver).resolve()), "--tai-minus-utc", str(offset),
           "--shared" if shared else "--independent"]
    if radius is not None:
        cmd += ["--radius-m", str(radius)]
    if rate_samples is not None:
        cmd += ["--rate-samples", str(rate_samples)]
    run = subprocess.run(cmd, input=raw, capture_output=True)
    if run.returncode and not (allow_unavailable and run.returncode == 4):
        raise ValueError(run.stderr.decode(errors="replace").strip() or "Conjkit failed")
    native = json.loads(run.stdout)
    if run.returncode == 4 and (native.get("status") != "unavailable" or not native.get("reason")):
        raise ValueError("invalid unavailable record")
    if native.get("status") == "unavailable" and "reason" not in native:
        native["reason"] = "no_selected_probability"
    source = native.get("rate_source", "none")
    series = ("integral_flags", "integral_error", "rates", "underflow", "nc", "peak_s",
              "rate_work")
    extras = {"rate_source", "rate_budget", "rate_status", "forced"}
    if source != "selected_work":
        extras.update(series)
    record = {k: v for k, v in native.items() if k not in extras}
    record.update(source_sha256=hashlib.sha256(raw).hexdigest(), tai_minus_utc=offset, shared=shared)
    selected_hash = digest(record)
    rates = native.get("rates", [])
    status = native.get("rate_status")
    if status is None:
        status = "present" if rates else "failed" if rate_samples or source != "none" else "disabled"
    diagnostic = dict(parent=selected_hash, scope="inward crossings per second relative to reported TCA",
                      source=source, status=status, samples=len(rates),
                      max_samples=native.get("rate_budget", 0), requested_samples=rate_samples,
                      interval_s=[rates[0][0], rates[-1][0]] if rates else None,
                      **{key: native.get(key) for key in series})
    diagnostic["id"] = digest(diagnostic)
    native.update(shared=shared, selected_sha256=selected_hash, selected_record=record, diagnostic=diagnostic)
    return native


## @brief Construct a two-dimensional Gaussian probability contour in physical units.
# @param mu Projected mean position.
# @param cov Projected covariance in the same basis.
# @param mass Enclosed probability, between zero and one.
# @return Closed contour, one row per vertex.
def contour(mu, cov, mass):
    if not 0. < mass < 1.:
        raise ValueError("invalid contour probability")
    try:
        root = np.linalg.cholesky(cov)
    except np.linalg.LinAlgError as error:
        raise ValueError("invalid covariance") from error
    angles = np.linspace(0., 2*math.pi, 513)
    unit = np.column_stack((np.cos(angles), np.sin(angles)))
    return mu + math.sqrt(-2*math.log1p(-mass)) * unit @ root.T


## @brief Orient the vertical axis toward the primary radial or orbit-normal projection.
# @param record Native simultaneous inertial states and plane coordinates.
# @return Rotated secondary mean, rotated covariance and the reference axis.
def projection(record):
    axes = np.asarray(record["axes"])
    state = np.asarray(record["state"])[0]
    up = axes @ (state[:3] / np.linalg.norm(state[:3]))
    axis = "radial"
    if np.linalg.norm(up) < .15:
        axis = "normal"
        up = axes @ np.cross(state[:3], state[3:])
    up /= np.linalg.norm(up)
    rot = np.array([[up[1], -up[0]], up])
    return rot @ record["mean_m"], rot @ record["cov_m2"] @ rot.T, axis


## @brief Compare one point to the caller's illustrative line without implying clearance.
# @param value Probability or None.
# @param cut Example review probability.
# @return Short label for the numerical comparison.
def side(value, cut):
    if value is None:
        return "Unavailable"
    limit = Decimal(str(cut)) if isinstance(value, Decimal) else float(cut)
    return "At or above" if value >= limit else "Below"


## @brief Keep unresolved tails out of measured rates and break lines at gaps.
# @param record Native sampled rates and corresponding underflow flags.
# @return Time in seconds and inward crossing rate per second.
def rates(record):
    points = np.asarray(record["rates"], dtype=float)
    flags = np.asarray(record["underflow"], dtype=bool)
    if (points.shape != (len(flags), 2) or not np.isfinite(points).all() or
            np.any(np.diff(points[:, 0]) <= 0) or np.any(points[:, 1] < 0)):
        raise ValueError("invalid rate history")
    return points[:, 0], np.where(flags, np.nan, points[:, 1])


## @brief Format a probability without rounding positive tails to zero.
# @param x Probability or count, possibly missing.
# @return A plain-text value suitable for PDF and screen.
def sci(x):
    if x is None:
        return "Unavailable"
    if x == 0:
        return "0"
    mantissa, power = f"{x:.3e}".split("e")
    return mantissa.rstrip("0").rstrip(".") + "e" + str(int(power))


## @brief Preserve the comparison when rounding a number for a short plot label.
# @param prob Decimal provider or binary64 native point estimate, possibly absent.
# @param cut Optional point comparison level.
# @return A compact value or an explicit inequality at the supplied level.
def display_pc(prob, cut):
    display = sci(prob)
    if cut and prob is not None and side(prob, cut) != side(Decimal(display), cut):
        return ("< " if side(prob, cut) == "Below" else "≥ ") + str(cut)
    return display


## @brief Select a time scale based on the span in seconds.
# @param seconds Maximum time magnitude.
# @return Conversion factor from seconds and axis label.
def time_unit(seconds):
    return (1000., "ms") if seconds < 1. else ((1./60., "min") if seconds >= 180 else (1., "s"))


## @brief Place text with a top-left origin measured in inches.
# @param fig Matplotlib figure.
# @param x Horizontal coordinate.
# @param y Vertical coordinate.
# @param value Visible label.
# @param size Point size.
# @param color Text color.
# @param bold Whether to emphasize the text.
# @param right Align the label to its right edge.
def label(fig, x, y, value, size=9, color=INK, bold=False, right=False):
    fig.text(x/W, 1-y/H, value, va="center", ha="right" if right else "left",
             color=color, size=size, weight="bold" if bold else "normal", parse_math=False)


## @brief Draw a horizontal separator across the sheet.
# @param fig Matplotlib figure.
# @param y Distance from the top in inches.
# @param color Line color.
# @param width Line thickness in points.
def rule(fig, y, color=GRID, width=.65):
    fig.add_artist(mpl.lines.Line2D([.22/W, 1-.22/W], [1-y/H]*2, color=color,
                                    transform=fig.transFigure, linewidth=width, ls="-"))


## @brief Create a panel with physical margins and major grid lines.
# @param fig Current sheet.
# @param x Left edge in inches.
# @param y Top edge in inches.
# @param w Panel width in inches.
# @param h Panel height in inches.
# @return Configured axes.
def panel(fig, x, y, w, h):
    ax = fig.add_axes([x/W, 1-(y+h)/H, w/W, h/H])
    ax.grid(True, which="major", lw=.42, color=GRID, ls="-")
    ax.set_axisbelow(True)
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.yaxis.set_major_locator(MaxNLocator(4))
    return ax


## @brief Plot a physical disk and two uncertainty contours at equal scale near the miss.
# @param fig Current sheet.
# @param rec Selected native result.
def geometry(fig, rec):
    display = rec.get("display")
    if display is None:
        mu, cov, vertical = projection(rec)
    else:
        mu, vertical = np.asarray(display["mean_m"]), display["vertical"]
        angles = np.linspace(0., 2*math.pi, 513)
        circle = np.column_stack((np.cos(angles), np.sin(angles)))
    radius = rec["radius_m"]
    major, minor = rec["sigma_major_m"], rec["sigma_minor_m"]
    label(fig, .22, 2.24, "A    Encounter plane", 11, INK, True)
    label(fig, .22, 2.46, "Local TCA view   /   50% solid, 95% dashed", 8.6, MUTED)
    w, h = 2.79, 1.69
    ax = panel(fig, .67, 2.66, w, h)
    low, high = np.full(2, -radius), np.full(2, radius)
    for p, fill, line in ((.95, "#e0eef7", "--"), (.50, "#bbd9ee", "-")):
        if display is None:
            xy = contour(mu, cov, p)
        else:
            xy = mu + circle @ np.asarray(display[f"contour{round(p*100)}_m"]).T
        low = np.minimum(low, xy.min(axis=0))
        high = np.maximum(high, xy.max(axis=0))
        ax.fill(*xy.T, facecolor=fill, edgecolor=BLUE, ls=line, lw=.85, zorder=2)
    # Fit the entire disk and both contours in the axes at equal metric scale.
    center = .5 * (low + high)
    width = 1.14 * max(high[0] - low[0], (high[1] - low[1]) * w / h)
    ax.set(xlim=center[0]+np.array([-.5,.5])*width, ylim=center[1]+np.array([-.5,.5])*width*h/w)
    ax.set_aspect("equal", adjustable="box")
    ax.add_patch(Circle((0, 0), radius, facecolor="#ffd8bd", edgecolor=RUST, lw=1.15, zorder=3))
    ax.plot([0, mu[0]], [0, mu[1]], ls=":", color=INK, lw=1.2, zorder=4)
    ax.plot(0, 0, marker="+", color=RUST, ms=7, mew=1.35, zorder=5)
    ax.plot(*mu, marker="D", color=BLUE, ms=4.4, mec="white", mew=.55, zorder=5)
    ax.set_xlabel("In-plane offset (m)")
    ax.set_ylabel(f"Projected {vertical} (m)")
    axes = "Unavailable" if major is None else f"{major:,.1f}  ×  {minor:,.1f} m"
    label(fig, .22, 4.95, "Projected σ    "+axes, 8.7, BLUE, True)
    key = ("Radius below display scale" if radius*w/width < .008 else "Combined disk at origin")
    label(fig, .22, 5.14, key + "    /    Diamond at mean", 8.4, MUTED)


## @brief Compare provider and local estimates under explicitly distinct assumptions.
# @param fig Current sheet.
# @param rows Series names, methods, values, colors and symbols.
# @param cut Optional user policy line.
def comparison(fig, rows, cut):
    label(fig, 3.83, 2.24, "B    Collision probability", 11, INK, True)
    label(fig, 3.83, 2.46, "One message   /   Different model assumptions", 8.6, MUTED)
    x, w = 3.86, 3.02
    ax = panel(fig, x, 2.66, w, 1.69)
    limit = float(cut) if cut else None
    values = [v for _, _, v, _, _ in rows] + [limit]
    logs = [log_pc(v) for v in values if v is not None and v > 0]
    if not logs:
        ax.set_axis_off()
    else:
        lo, hi = min(logs), max(logs)
        pad = max(.26, (hi-lo)*.07)
        low, high = lo-pad, min(.04, hi+pad)
        ax.set(xlim=(low, high), ylim=(0, 3.))
        ticks = MaxNLocator(nbins=5, integer=True).tick_values(low, high)
        ticks = [t for t in ticks if low+.025*(high-low) <= t <= high-.025*(high-low)]
        if len(ticks) < 2:
            ticks = np.linspace(low+.08*(high-low), high-.08*(high-low), 3)
        ax.set_xticks(ticks, [f"$10^{{{t:g}}}$" if t == int(t) else f"{10**t:.1e}" for t in ticks])
        ax.yaxis.set_visible(False)
        ax.spines["left"].set_visible(False)
        if limit:
            ax.axvline(log_pc(limit), color=RUST, ls="--", lw=1.05)
    spacing = 1.69 / len(rows)
    for i,(name, method, prob, color, mark) in enumerate(rows):
        y = 2.66 + (i+.28)*spacing
        display = display_pc(prob, cut)
        for xpos, text, align in [(x, f"{name}   /   {method}", "left"), (x+w, display, "right")]:
            fig.text(xpos/W, 1-y/H, text, color=color, fontsize=8.6, weight="bold", ha=align,
                     va="center", parse_math=False, bbox=dict(facecolor="white", edgecolor="none", pad=.8))
        level = 3*(1-(i+.68)/len(rows))
        ax.axhline(level, color=GRID, lw=1., ls="-", zorder=1)
        if prob is not None and prob > 0.:
            ax.plot(log_pc(prob), level, marker=mark, ms=6, color=color,
                    mec="white", mew=.65, zorder=4)
    ax.set_xlabel("Probability of collision  (log scale)")
    line = "No review line supplied" if cut is None else f"Dashed line    {cut}  example review level"
    label(fig, 3.83, 4.95, line, 8.7, RUST, True)
    label(fig, 3.83, 5.14, "Local estimates use the supplied covariance blocks.", 8.4, MUTED)


## @brief Plot nominal separation from propagated Cartesian states and the reported TCA.
# @param fig Current sheet.
# @param rec Selected native result.
def separation(fig, rec):
    label(fig, .22, 5.55, "C    Nominal separation", 11, INK, True)
    label(fig, .22, 5.77, "Two-body motion   /   Dashed line marks TCA", 8.6, MUTED)
    ax = panel(fig, .67, 5.96, 2.79, 1.27)
    data = np.asarray(rec["track"])
    t = data[:, 0]
    distance = (np.asarray(rec["distance_m"]) if "distance_m" in rec
                else np.linalg.norm(data[:, 1:], axis=1))
    unit, title = time_unit(max(abs(t)))
    km = max(distance) >= 4000
    factor = .001 if km else 1.
    ax.plot(t*unit, distance*factor, color=BLUE, lw=1.5, ls="-")
    ax.axvline(0, color=INK, ls="--", lw=.85)
    ax.plot(0, distance[np.argmin(abs(t))]*factor, color=BLUE, marker="o", ms=4)
    if rec["peak_s"] is not None and abs(rec["peak_s"]) < max(abs(t)):
        ax.axvline(rec["peak_s"]*unit, color=TEAL, ls=":", lw=1.2)
    ax.set(xlim=(t.min()*unit,t.max()*unit), ylim=(0,1.1*max(distance)*factor),
           xlabel=f"Time from reported TCA ({title})", ylabel="Range (km)" if km else "Range (m)")


## @brief Show measured Hall rates near the dominant peak, retaining unresolved gaps.
# @param fig Current sheet.
# @param rec Selected native result and the optional independent 3D diagnostic.
def timing(fig, rec):
    label(fig, 3.83, 5.55, "D    Inward crossing rate", 11, INK, True)
    status = "Separate 3D diagnostic" if rec["forced"] else "Native 3D integration"
    if not rec["rates"]:
        disabled = rec.get("diagnostic", {}).get("status") == "disabled"
        label(fig, 3.83, 6.15, "Rate diagnostic disabled" if disabled else "Rate history unavailable",
              10, MUTED if disabled else RUST, True)
        return
    t, r = rates(rec)
    if not np.any(r > 0.):
        label(fig, 3.83, 6.15, "No positive rate resolved", 10, RUST, True)
        return
    peak = t[np.nanargmax(r)]
    span = t[r > np.nanmax(r)*1e-4]
    pad = max(.1*np.ptp(span), np.min(np.diff(t)))
    lo, hi = span.min()-pad, span.max()+pad
    unit, title = time_unit(max(abs(lo),abs(hi)))
    desc = f"Peak {peak*unit:+.4g} {title}"
    label(fig, 3.83, 5.77, f"{status}   /   {desc}", 8.6, TEAL, True)
    ax = panel(fig, 4.27, 5.96, 2.61, 1.27)
    exponent = 3*math.floor(math.log10(np.nanmax(r))/3.)
    scale = 10.**exponent if exponent >= -321 else 1e-321
    ax.fill_between(t*unit, 0, r/scale, color="#d3ece7", lw=0)
    ax.plot(t*unit, r/scale, color=TEAL, ls="-", lw=1.36)
    ax.axvline(peak*unit, color=TEAL, ls=":", lw=1.2)
    if lo <= 0 <= hi:
        ax.axvline(0., color=INK, ls="--", lw=.85)
    ylabel = r"Rate (s$^{-1}$)" if exponent == 0 else rf"Rate ($10^{{{exponent}}}$ s$^{{-1}}$)"
    ax.set(xlim=(lo*unit,hi*unit), ylim=(0,1.15*np.nanmax(r)/scale),
           xlabel=f"Time from reported TCA ({title})", ylabel=ylabel)


## @brief Read native review status with a conservative fallback for old exports.
# @param selected One native calculation.
# @return Whether native evidence needs review.
def needs_review(selected):
    return not selected.get("selector_revision") or selected["review"]


## @brief Summarize the model warning or comparison in words without authorizing an action.
# @param selected Primary native estimate and review state.
# @param rows All labeled probability values.
# @param cut Optional example policy comparison.
# @param alternative Optional independent profile.
# @return Interpretation of the numerical evidence.
def highlight(selected, rows, cut, alternative=None):
    if selected.get("status") == "unavailable":
        return "Local calculation unavailable · "+selected["reason"]+". Review the provider observation."
    if needs_review(selected):
        if "covariance" in issues(selected):
            return "Model review required. The covariance warning remains unresolved."
        if (selected["method"] in (30, 35) and "offset" in (selected["integral_flags"] or [])
                and selected["peak_s"] and selected["nc"]):
            dt = selected["peak_s"]
            factor, unit = time_unit(abs(dt))
            where = "before" if dt < 0. else "after"
            return f"Timing review required. The 3D entry rate peaks {abs(dt)*factor:.4g} {unit} {where} TCA."
        return "Model review required. Check the method diagnostics in the data file."
    if alternative and needs_review(alternative):
        return "Model review required for the independent comparison."
    if cut is None:
        return "No review level supplied. These estimates describe one message."
    values = {side(r[2], cut) for r in rows if r[2] is not None}
    if len(values) > 1:
        if (len(rows) == 3 and None not in (rows[1][2], rows[2][2])
                and side(rows[1][2], cut) != side(rows[2][2], cut)):
            if side(rows[1][2], cut) == "At or above":
                return "Shared density puts Pc at or above the example level. Independent errors put it below."
            return "Independent errors put Pc at or above the example level. Shared density puts it below."
        return "Estimates fall on opposite sides of the example review level."
    if len(values) == 1 and all(r[2] is not None for r in rows):
        return "All estimates are " + values.pop().lower() + " the example review level."
    return "One or more estimates are unavailable."


## @brief Label each plotted value with its provenance and computation method.
# @param event Provider labels and numerical results from the same message.
# @return Provider, selected and optional sensitivity estimates, in that order.
def estimates(event):
    header = event["header"]
    rows = [("Provider", header.get("COLLISION_PROBABILITY_METHOD", "Unspecified"),
             provider_pc(header), MUTED, "s")]
    for d, color, mark in [(event["selected"], BLUE, "D"), (event["alternative"], TEAL, "o")]:
        if d is not None:
            name = "Shared density" if d["shared"] else "Independent"
            rows.append((name, METHOD.get(d.get("method"), "Unavailable"), d["pc"], color, mark))
    return rows


## @brief Draw an individual CDM review sheet.
# @param event One message and its model results.
# @return A Matplotlib figure ready to export.
# @param index One-based page number shared with the viewer and output filenames.
def draw(event, index=1):
    fig = plt.figure(figsize=(W, H))
    header, objects = event["header"], event["objects"]
    rec, alt, cut = event["selected"], event["alternative"], event["cut"]
    rows = estimates(event)
    label(fig, .22, .21, "CONJKIT     /     CONJUNCTION REVIEW", 9, TEAL, True)
    label(fig, W-.22, .21, "GROUND STUDY     /     " + header["ORIGINATOR"] + f"     /     {index:02d}", 8.6, MUTED, True, True)
    rule(fig, .35, INK, 1.)
    names = [obj.get("OBJECT_NAME") or obj["OBJECT_DESIGNATOR"] for obj in objects]
    label(fig, .22, .60, names[0]+"   /   "+names[1], 16.5, INK, True)
    label(fig, .22, .89, "Reported TCA   "+header["TCA"].rstrip("Z").replace("T", " ")+" UTC", 9.4, INK, True)
    label(fig, W-.22, .89, "Created   "+header["CREATION_DATE"].rstrip("Z").replace("T", " ")+" UTC",
          8.8, MUTED, right=True)
    label(fig, .22, 1.17, highlight(rec, rows, cut, alt), 10.3, RUST, True)
    rule(fig, 1.34)
    if not rec.get("track"):
        provider = header.get("COLLISION_PROBABILITY", "Unavailable")
        method = header.get("COLLISION_PROBABILITY_METHOD", "Unspecified")
        label(fig, .22, 1.72, "Provider Pc    "+provider[:42], 12., BLUE, True)
        label(fig, .22, 2.04, "Provider method    "+method[:50], 10., INK)
        label(fig, .22, 2.52, "Encounter plane and local trajectory unavailable.", 10., MUTED)
        label(fig, .22, 8.65, "CDM SHA-256   "+event["sha256"][:16], 8.3, MUTED)
        return fig
    speed = rec["speed_mps"]
    vel = f"{speed/1000:.3f} km/s" if speed >= 1000 else f"{speed:.2f} m/s"
    stats = [("Linear miss", f"{rec['miss_m']:,.2f} m"), ("Relative speed", vel),
             ("Combined radius" + ("*" if event["override"] else ""), f"{rec['radius_m']:g} m"),
             ("Selected Pc   /   " + METHOD[rec["method"]], display_pc(rec["pc"], cut))]
    for i,(key,value) in enumerate(stats):
        label(fig, .22+1.72*i, 1.54, key, 8.7, MUTED, True)
        label(fig, .22+1.72*i, 1.80, value, 13.7, BLUE if i == 3 else INK, True)
    rule(fig, 2.)
    geometry(fig, rec)
    comparison(fig, rows, cut)
    rule(fig, 5.32)
    separation(fig, rec)
    timing(fig, rec)
    rule(fig, 7.79)
    track = np.asarray(rec["track_rtn_m"]) if "track_rtn_m" in rec else rtn_track(rec)
    dr, dt, dn = track[np.argmin(abs(track[:,0])),1:]
    label(fig, .22, 7.99, f"At TCA     R  {dr:+,.1f} m     T  {dt:+,.1f} m     N  {dn:+,.1f} m", 9.2, INK, True)
    label(fig, W-.22, 7.99, "3D expected entries   " + sci(rec["nc"]), 9.2, TEAL, True, True)
    ids = [obj["OBJECT_DESIGNATOR"] for obj in objects]
    obs = [obj.get("OBS_USED", "—") for obj in objects]
    frame = objects[0]["REF_FRAME"]
    label(fig, .22, 8.22, f"IDs   {' / '.join(ids)}      Observations used   {' / '.join(obs)}      Frame   {frame}", 8.5, MUTED)
    mode = "Shared density" if rec["shared"] else "Independent errors"
    label(fig, W-.22, 8.22, mode+" selected", 8.5, BLUE, True, True)
    note = "* Radius supplied by user.  " if event["override"] else ""
    details = " Dotted time lines mark the peak rate." if rec["rates"] else ""
    label(fig, .22, 8.44, note+"Hall Pc assumes one entry."+details, 8.3, MUTED)
    label(fig, .22, 8.65, "CDM SHA-256   "+event["sha256"][:16], 8.3, MUTED)
    label(fig, W-.22, 8.65, "No maneuver clearance or decision deadline assessed.", 8.3, MUTED, True, True)
    return fig


## @brief Compute the selected profile and the independent sensitivity case when requested.
# @param path A single KVN CDM.
# @param args Operator-supplied model and display options.
# @return Serializable event, including labels, native results and the original message digest.
def event_data(path, args):
    raw = path.read_bytes()
    rec = snapshot(raw, args.driver, args.tai_minus_utc, args.shared, args.radius_m,
                   args.rate_samples, allow_unavailable=True)
    alt = snapshot(raw, args.driver, args.tai_minus_utc, False, args.radius_m,
                   allow_unavailable=True) if args.shared else None
    header, objects = fields(raw)
    return dict(sha256=hashlib.sha256(raw).hexdigest(), source=raw.decode("utf-8"), header=header,
                objects=objects,
                selected=rec, alternative=alt, cut=args.cut, override=args.radius_m is not None,
                tai_minus_utc_s=args.tai_minus_utc)


## @brief Keep all visible labels inside the exported page.
# @param fig Final figure to check.
def preflight(fig):
    for ax in fig.axes:
        for dim in (ax.xaxis, ax.yaxis):
            lo, hi = dim.get_view_interval()
            if isinstance(dim.get_major_locator(), MaxNLocator):
                dim.set_ticks([x for x in dim.get_ticklocs() if lo <= x <= hi])
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for artist in fig.findobj(mpl.text.Text):
        if not artist.get_visible() or not artist.get_text().strip():
            continue
        box = artist.get_window_extent(renderer)
        if box.width and (box.x0 < -1 or box.y0 < -1 or box.x1 > fig.bbox.width+1 or box.y1 > fig.bbox.height+1):
            raise ValueError("label outside page: " + artist.get_text())


## @brief Apply the shared SciencePlots print style before drawing.
def style():
    plt.style.use(["science", "ieee", "no-latex"])
    mpl.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Liberation Serif", "STIXGeneral"],
                         "font.size": 9., "mathtext.fontset": "stix", "axes.edgecolor": INK,
                         "axes.labelcolor": INK, "axes.labelsize": 9., "axes.linewidth": .62,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.labelpad": 2.,
                         "xtick.color": MUTED, "ytick.color": MUTED, "xtick.top": False, "ytick.right": False,
                         "xtick.labelsize": 8.4, "ytick.labelsize": 8.4, "xtick.direction": "out",
                         "ytick.direction": "out", "xtick.minor.visible": False, "ytick.minor.visible": False,
                         "figure.dpi": 140, "savefig.bbox": None, "pdf.fonttype": 42, "text.usetex": False})


## @brief Render independent messages as a multipage PDF, individual PNGs and audit data.
# @return Zero on success. Invalid inputs produce a nonzero exit and diagnostic.
def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--driver", type=Path, required=True, help="Path to the encounter_view executable")
    parser.add_argument("--tai-minus-utc", type=int, required=True, help="Whole seconds at each TCA")
    model = parser.add_mutually_exclusive_group(required=True)
    model.add_argument("--shared", action="store_true", help="Apply shared density and also show independent errors")
    model.add_argument("--independent", dest="shared", action="store_false", help="Use independent errors alone")
    parser.add_argument("--radius-m", type=float, help="Override the combined radius for every input")
    parser.add_argument("--rate-samples", type=int, help="Request a separate 3D rate series with 1–8193 samples")
    parser.add_argument("--cut", help="Optional example review line for point estimates")
    parser.add_argument("--out", type=Path, required=True, help="A new private output directory")
    parser.add_argument("messages", type=Path, nargs="+")
    args = parser.parse_args()
    if args.cut is not None:
        try:
            if not 0. < float(args.cut) <= 1. or Decimal(args.cut) > 1:
                raise ValueError
        except (InvalidOperation, ValueError):
            parser.error("--cut must be a positive binary64 probability at most one")
    style()
    try:
        if args.out.exists():
            raise ValueError("choose a new output directory")
        events = [event_data(path, args) for path in args.messages]
        args.out.parent.mkdir(parents=True, exist_ok=True)
        info = dict(Title="Conjkit conjunction review", Author="Watson", Creator="Conjkit / SciencePlots")
        with tempfile.TemporaryDirectory(dir=args.out.parent) as directory:
            stage = Path(directory) / "report"
            stage.mkdir(mode=0o700)
            with PdfPages(stage / "encounters.pdf", metadata=info) as pdf:
                for i, event in enumerate(events, 1):
                    fig = draw(event, i)
                    preflight(fig)
                    pdf.savefig(fig)
                    fig.savefig(stage/f"encounter-{i:02d}.png", dpi=300, metadata=info)
                    plt.close(fig)
                    (stage/f"encounter-{i:02d}.json").write_text(json.dumps(event, indent=2, allow_nan=False)+"\n")
            (stage/"orbit.html").write_text(orbit_page(events), encoding="utf-8")
            stage.rename(args.out)
    except (ValueError, OSError, KeyError) as error:
        print(error, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
