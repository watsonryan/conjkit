#!/usr/bin/env python3
## @file history_figure.py
# @brief Reprint a signed transverse impulse grid and its individual pair screens offline.
# @author Watson
"""Print a two-column comparison from a verified three-secondary review archive."""
import argparse
import csv
from itertools import combinations
import math
from pathlib import Path
import sys
import tempfile

import history
import maneuver
import view
from matplotlib.lines import Line2D
import numpy as np


## @brief Print colors. Geometry, symbols and text also identify every class.
INK, RUST, MUTED, GRID = "#173550", "#b44914", "#516371", "#cbd4db"
## @brief Nominal publication size in inches.
WIDTH, HEIGHT = 7.16, 5.22


## @brief Check the full Cartesian product before selecting a single trial by its native keys.
# @param plan Saved maneuver experiment.
# @param lead_s Lead before the reference closest approach in seconds.
# @param dv_mps Signed transverse velocity change in meters per second.
# @return The requested native trial with its original schedule.
def focus(plan, lead_s, dv_mps):
    if (not plan or plan["model"] != "independent-frozen-RTN"
            or not 0 < maneuver.number(plan["cut"]) < 1):
        raise ValueError("expected an independent frozen RTN study with a comparison level")
    maneuver.verify_saved(plan)
    if len(plan["required"]) != 3 or len(plan["leads_s"]) > 6 or len(plan["dv_mps"]) > 10:
        raise ValueError("the print layout requires three secondaries, up to six leads and ten impulses")
    for row in plan["candidates"]:
        if row["lead_s"] == lead_s and row["dv_mps"] == dv_mps:
            return row
    raise ValueError("selected lead and signed impulse are absent from the saved grid")


## @brief Distinguish a threshold crossing already present on coast from one created by a trial.
# @param plan Verified Cartesian grid in lead-major order.
# @return Symbol codes indexed by secondary, lead, and signed velocity change.
def categories(plan):
    codes = [[2 if s["introduced"] else int(s["above"]) for s in row["screens"]]
             for row in plan["candidates"]]
    return np.asarray(codes).T.reshape(len(plan["required"]), len(plan["leads_s"]), len(plan["dv_mps"]))


## @brief Summarize individual comparisons, scheduling slack and forecasts independently.
# @param plan Verified study with timing evidence.
# @return Target below, new crossing among those, all below, in window, refresh by review and burn.
def counts(plan):
    below = [r for r in plan["candidates"] if not r["screens"][0]["above"]]
    all_below = [r for r in below if not any(s["above"] for s in r["screens"])]
    available = [r for r in all_below if r["timing"] == "In window"]
    return (len(below), sum(bool(r["new"]) for r in below), len(all_below), len(available),
            sum(r["refresh_by_review"] for r in available), sum(r["refresh_by_burn"] for r in available))


## @brief Convert a native numerical value to a compact mathematical label.
# @param x Positive finite comparison level or probability.
# @return Mathtext using three significant digits or a power of ten.
def scientific(x):
    base, exp = f"{x:.2e}".split("e")
    if base == "1.00":
        return f"$10^{{{int(exp)}}}$"
    return rf"${base}\times10^{{{int(exp)}}}$"


## @brief Retain the side of the inclusive review level when rounding would change it.
# @param x Positive probability.
# @param cut Inclusive review level.
# @param print_math True for a printed cell, false for a plain-text caption.
# @return Compact estimate or an explicit relation to the review level.
def probability(x, cut, print_math=True):
    small = print_math and x < .01
    shown = f"{x:.2e}" if small else f"{x:.6g}"
    if (float(shown) >= cut) != (x >= cut):
        if not print_math:
            return str(x)
        return "< level" if x < cut else "≥ level"
    return scientific(x) if small else shown


## @brief Format signed values with a typographic minus sign.
# @param x Coordinate with display units already applied.
# @return Plain text label.
def signed(x):
    return f"{x:g}".replace("-", "−")


## @brief Plot all threshold outcomes on three registered, equally spaced categorical grids.
# @param fig Publication figure.
# @param plan Verified grid with one screen per secondary.
# @param trial Exact coordinates for the focus outline.
def grids(fig, plan, trial):
    cut = scientific(plan["cut"]) if float(f'{plan["cut"]:.2e}') == plan["cut"] else "level"
    kind = "Synthetic" if plan["synthetic"] else "Individual"
    fig.text(.012, .965, f"(a)  {kind} screens for {plan['primary']}", size=10, weight="bold")
    marks = [("o", MUTED, 3.0, f"Below {cut}"), ("s", INK, 6.2, "At or above on coast and trial"),
             ("^", RUST, 7.6, "New crossing"), ("s", INK, 10., "Selected trial")]
    handles = [Line2D([], [], linestyle="none", marker=m, markersize=size, markeredgewidth=.8,
                      color=col, markerfacecolor="none" if i == 3 else col, label=label)
               for i, (m, col, size, label) in enumerate(marks)]
    fig.legend(handles=handles, fontsize=8.2, ncol=4, bbox_to_anchor=(.997, 1.0), loc="upper right",
               frameon=False, columnspacing=1.05, handletextpad=.35, handlelength=1.1)
    leads, impulses = plan["leads_s"], plan["dv_mps"]
    xs = [("+" if v > 0 else "") + signed(1000 * v) for v in impulses]
    ys = [signed(s / 3600) for s in leads]
    if (len(set(xs)) != len(xs) or len(set(ys)) != len(ys)
            or any(len(x) > 3 for x in xs) or any(len(y) > 4 for y in ys)):
        raise ValueError("axis labels do not fit the two-column trial grid")
    n, m = len(impulses), len(leads)
    for j, grid in enumerate(categories(plan)):
        left = .073 + .314 * j
        ax = fig.add_axes([left, .642, .291, .224])
        ax.set(xlim=(-.5, n-.5), ylim=(m-.5, -.5), xticks=np.arange(n), xticklabels=xs,
               yticks=np.arange(m), yticklabels=ys if j == 0 else [])
        ax.tick_params(length=0, pad=2, labelsize=8.3)
        ax.tick_params(axis="x", labelrotation=56, labelsize=8)
        if impulses[0] < 0 < impulses[-1]:
            ax.axvline(sum(v < 0 for v in impulses)-.5, color=MUTED, lw=.5, linestyle="-")
        for edge in ax.spines.values():
            edge.set_visible(False)
        for y in range(m):
            if y % 2 == 0:
                ax.axhspan(y-.5, y+.5, color="#eef2f5", lw=0, zorder=0)
        for i, (marker, color, size, _) in enumerate(marks[:3]):
            y, x = np.nonzero(grid == i)
            ax.scatter(x, y, marker=marker, color=color, s=size**2, linewidths=0, zorder=2)
        ax.scatter(impulses.index(trial["dv_mps"]), leads.index(trial["lead_s"]),
                   marker="s", s=11.8**2, facecolors="none", edgecolors=INK, linewidths=1.0, zorder=3)
        name = plan["required"][j] + ("  (target)" if j == 0 else "")
        ax.text(0., 1.085, name, transform=ax.transAxes, size=9.5, weight="bold")
        ax.text(1., 1.085, f"{np.count_nonzero(grid)}/{grid.size} at or above",
                transform=ax.transAxes, ha="right", size=8)
        if j == 0:
            ax.set_ylabel("Lead before TCA (h)", labelpad=5)
        if j == 1:
            ax.set_xlabel(r"Transverse $\Delta v$ (mm/s)", labelpad=1.7)


## @brief Directly compare coast and one selected trial on a common log probability scale.
# @param fig Publication figure.
# @param plan Verified study.
# @param trial Selected native trial.
def transfer(fig, plan, trial):
    lead = trial["lead_s"] / 3600
    fig.text(.012, .497, f"(b)  {lead:g} h lead, {signed(trial['dv_mps'])} m/s", size=10, weight="bold")
    handles = [Line2D([], [], color=INK, marker=m, markerfacecolor=c, ls="none", markersize=5,
                      label=s) for m, c, s in [("o", "white", "Coast"), ("D", INK, "Trial")]]
    handles.append(Line2D([], [], color=RUST, dashes=(3, 2), lw=1, label="Illustrative review level"))
    fig.legend(handles=handles, fontsize=8.4, ncol=3, bbox_to_anchor=(.997, .534),
               loc="upper right", frameon=False, columnspacing=1.7, handletextpad=.45, handlelength=1.5)
    coast, selected = plan["coast"]["screens"], trial["screens"]
    lower = math.log10(min([s["pc"] for s in coast + selected] + [plan["cut"]]))
    step = math.ceil(-lower / 30) * 5 if lower < -6 else 1
    xmin = min(-step, math.floor(lower / step) * step)
    ax = fig.add_axes([.113, .244, .385, .166])
    ax.set(xlim=(xmin-.04*abs(xmin), .04*abs(xmin)), ylim=(2.5, -.5),
           yticks=range(3), yticklabels=plan["required"])
    ax.tick_params(axis="y", length=0, labelsize=9, pad=5)
    ax.spines["left"].set_visible(False)
    ax.set_xticks(range(xmin, 1, step), [f"$10^{{{k}}}$" if k else "1" for k in range(xmin, 1, step)])
    ax.tick_params(axis="x", length=2.6, pad=3)
    ax.grid(axis="x", lw=.45, color=GRID, linestyle="-")
    ax.axvline(math.log10(plan["cut"]), color=RUST, dashes=(3, 2), lw=.95)
    ax.text(.5, 1.095, r"Collision probability $P_c$", ha="center", transform=ax.transAxes)
    for x, title in zip((.579, .735, .907), (r"Coast $P_c$", r"Trial $P_c$", "Miss distance (m)")):
        fig.text(x, .426, title, ha="center", size=9)
    for i, (a, b) in enumerate(zip(coast, selected)):
        p, q = math.log10(a["pc"]), math.log10(b["pc"])
        color = RUST if b["introduced"] else INK
        ax.plot([p, q], [i, i], color=color, linestyle="-", lw=1.1)
        ax.plot(p, i, "o", mec=INK, mew=.9, mfc="white", ms=5.5)
        ax.plot(q, i, "D", mec=color, mfc=color, ms=4.7)
        height = .244 + .166 * (2.5 - i) / 3
        for x, obj, ink in ((.579, a, INK), (.735, b, color)):
            pc = obj["pc"]
            value = probability(pc, plan["cut"])
            fig.text(x, height, value, color=ink, ha="center", va="center")
        fig.text(.907, height, rf"${a['miss_m']:.1f}\,\to\,{b['miss_m']:.1f}$",
                 ha="center", va="center", color=color)


## @brief Place source age, review and burn clocks on their true common UTC axis.
# @param fig Publication figure.
# @param fleet Frozen event receipts at the information cutoff.
# @param plan Verified maneuver grid.
# @param trial Selected native trial.
def clocks(fig, fleet, plan, trial):
    labels = [("Cutoff", fleet["as_of"]), ("Review due", trial["review_utc"]),
              ("CDM expiry", trial["expires"]), ("Burn", trial["burn_utc"]),
              ("Reference TCA", plan["epoch_utc"])]
    events = sorted((history.utc_ns(t), name) for name, t in labels)
    start, end = events[0][0], events[-1][0]
    status = ("CDM stale at cutoff" if not trial["current"] else
              "Refresh by review" if trial["refresh_by_review"] else
              "Refresh by burn" if trial["refresh_by_burn"] else "CDM current through burn")
    fig.text(.012, .133, "(c)  Timeline (UTC)", size=10, weight="bold")
    timing = "Review window open" if trial["timing"] == "In window" else trial["timing"]
    fig.text(.987, .133, f"{timing}   /   {status}", size=9, weight="bold", ha="right")
    axis = fig.add_axes([.013, .012, .974, .102])
    axis.set(xlim=(0, 1), ylim=(0, 1))
    axis.axis("off")
    axis.plot([.066, .934], [.94, .94], color=MUTED, lw=.8, linestyle="-")
    anchors = [.066 + .868 * (t-start)/(end-start) for t, _ in events]
    # Average left and right packing to separate labels while preserving clock order.
    center = .066
    centers = []
    for i, anchor in enumerate(anchors):
        center = min(max(center, anchor), .934 - (4-i)*.17)
        centers.append(center)
        center += .17
    left = .934
    for i in range(4, -1, -1):
        limit = max(min(anchors[i], left), .066 + i*.17)
        centers[i] = (centers[i] + limit) / 2
        left = limit - .17
    for i, (t, label) in enumerate(events):
        actual = anchors[i]
        center = centers[i]
        color = RUST if label == "CDM expiry" else INK
        stamp = history.utc_text(t)
        hhmm = stamp[11:16] if stamp.endswith(":00Z") else stamp[11:-1]
        axis.plot([actual, center], [.90, .70], color=color, lw=.6, linestyle="-", clip_on=False)
        axis.plot(actual, .94, marker="D" if label == "CDM expiry" else "o",
                  color=color, ms=4.1, clip_on=False)
        axis.text(center, .46, label, size=8.6, color=color, ha="center", va="center")
        axis.text(center, .13, stamp[5:10] + "   " + hhmm, size=8.6,
                  color=color, ha="center", va="center", weight="bold")


## @brief Produce a self-contained caption for the three panels.
# @param fleet Verified receipt list.
# @param plan Saved study with per-trial schedule evidence.
# @param trial Single selected outcome.
# @return Caption text with numerical outcomes and limits.
def caption(fleet, plan, trial):
    target, new, under, slot, review_due, burn_due = counts(plan)
    low, high = plan["window_s"]
    kind = "synthetic " if plan["synthetic"] else ""
    pairs = ", ".join(f"{s['object']} {probability(s['pc'], plan['cut'], False)}" for s in trial["screens"])
    forecasts = (f"Within that group, {review_due} need an updated CDM by "
                 f"review and {burn_due} by burn." if trial["current"] else
                 "The source was stale at the cutoff.")
    return (f"Pairwise collision probabilities for {kind}event {plan['event_id']} "
            f"({plan['primary']}, CDM {plan['message_id']}). (a) Of {len(plan['candidates'])} "
            f"trials, {target} put {plan['target']} below the {plan['cut']} review level. "
            f"Of these, {new} raise another pair from below the level to or above it. "
            f"All three estimates are below the level in {under} trials, of which {slot} "
            f"fit the schedule. {forecasts} Columns show signed transverse Δv in mm/s. "
            "Rows give hours before the reported time of closest approach (TCA). "
            f"(b) The outlined trial uses {trial['dv_mps']:g} m/s at a lead of "
            f"{trial['lead_s']/3600:g} h. Its individual estimates are {pairs}. "
            "Miss distances compare coast with the selected trial. "
            f"(c) The cutoff is {fleet['as_of']}. The CDM expires "
            f"at {trial['expires']}. "
            f"Dates on the time axis use month-day order. "
            f"The two-body single-pass calculation spans offsets [{low:g}, {high:g}] s from "
            f"{plan['epoch_utc']}. It assumes independent errors and frozen position covariance "
            "in each local radial, transverse and normal frame. "
            "It excludes execution dispersion and later passes. The estimates apply to individual "
            "pairs and cannot authorize a maneuver.\n")


## @brief Export every coast and trial value with its own secondary, lead, epoch and scope.
# @param path CSV destination.
# @param fleet Verified fleet summary.
# @param plan Native experiment with all maneuvers.
def inventory(path, fleet, plan):
    time_names = ["review_utc", "burn_utc", "expires", "timing", "current",
                  "refresh_by_review", "refresh_by_burn"]
    screen_names = ["pc", "above", "introduced", "miss_m", "tca_s", "radius_m", "speed_mps"]
    with path.open("w", encoding="utf-8", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(["event", "message", "as_of", "epoch_utc", "primary", "secondary", "lead_s",
                      "dv_mps", "cut", *screen_names, *time_names])
        for row in [plan["coast"], *plan["candidates"]]:
            for screen in row["screens"]:
                out.writerow([plan["event_id"], plan["message_id"], fleet["as_of"],
                              plan["epoch_utc"], plan["primary"], screen["object"], row["lead_s"],
                              row["dv_mps"], plan["cut"], *(screen[k] for k in screen_names),
                              *(row.get(k) for k in time_names)])


## @brief Reject colliding text before rendering variable IDs or high-precision UTC fields.
# @param fig Full-size publication figure.
def check_layout(fig):
    view.preflight(fig)
    renderer = fig.canvas.get_renderer()
    bounds = [label.get_window_extent(renderer) for label in fig.findobj(view.mpl.text.Text)
              if label.get_visible() and label.get_text().strip()]
    if any(a.overlaps(b) for a, b in combinations(bounds, 2)):
        raise ValueError("overlapping labels in the two-column trial grid")


## @brief Add the focused sheet to a private report stage after validating the trial roster.
# @param data Verified result of review.saved or freshly assembled native study.
# @param stage New staging directory owned by the publisher of this report.
# @param lead_s Selected lead in seconds.
# @param dv_mps Selected signed transverse impulse in meters per second.
def export(data, stage, lead_s, dv_mps):
    if any((stage / ("history." + ext)).exists() for ext in ("pdf", "png", "csv", "txt")):
        raise ValueError("existing history figure in report stage")
    fleet, plan = data["fleet"], data["plan"]
    trial = focus(plan, lead_s, dv_mps)
    with view.mpl.rc_context():
        view.style()
        view.mpl.rcParams.update({"font.serif": ["STIXGeneral"], "mathtext.fontset": "stix",
                                  "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK,
                                  "ytick.color": INK, "pdf.fonttype": 42, "ps.fonttype": 42})
        fig = view.plt.figure(figsize=(WIDTH, HEIGHT), facecolor="white")
        try:
            grids(fig, plan, trial)
            transfer(fig, plan, trial)
            clocks(fig, fleet, plan, trial)
            check_layout(fig)
            meta = dict(Title="Individual collision probabilities across transverse impulses",
                        Author="Watson", Creator="Conjkit / SciencePlots")
            fig.savefig(stage / "history.pdf", metadata=meta)
            fig.savefig(stage / "history.png", dpi=600, metadata=meta)
        finally:
            view.plt.close(fig)
        inventory(stage / "history.csv", fleet, plan)
        (stage / "history.txt").write_text(caption(fleet, plan, trial), encoding="utf-8")


## @brief Verify saved inputs and publish the full set together in a new folder.
# @param source Path to review.json.
# @param digest SHA-256 recorded at initial publication.
# @param lead_s Selected lead before closest approach.
# @param dv_mps Signed transverse impulse.
# @param dest New private output directory.
def render(source, digest, lead_s, dv_mps, dest):
    if dest.exists():
        raise ValueError("choose a new output directory")
    import review
    data, _ = review.saved(source, digest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as folder:
        stage = Path(folder) / "report"
        stage.mkdir(mode=0o700)
        export(data, stage, lead_s, dv_mps)
        stage.rename(dest)


## @brief Reprint a single event from an authenticated archive without any native execution.
# @param argv Optional command-line argument vector.
# @return Zero on publication or one on validation or output failure.
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--saved-review", type=Path, required=True)
    parser.add_argument("--sha256", required=True, help="Trusted SHA-256 of review.json")
    parser.add_argument("--lead-s", type=float, required=True, help="Selected lead in seconds")
    parser.add_argument("--dv-mps", type=float, required=True, help="Signed transverse impulse in m/s")
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    args = parser.parse_args(argv)
    try:
        render(args.saved_review, args.sha256, args.lead_s, args.dv_mps, args.out)
    except (OSError, ValueError, KeyError, OverflowError, TypeError, IndexError) as exc:
        print(exc, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
