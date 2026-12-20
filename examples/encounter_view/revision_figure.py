#!/usr/bin/env python3
## @file revision_figure.py
# @brief Trace the selected event across received CDMs on three aligned publication axes.
# @author Watson
"""Print one event's CDM history from a verified fleet snapshot."""
import argparse
import csv
from itertools import combinations
import math
from pathlib import Path
import sys
import tempfile

from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import history
import view

## @brief Print colors. Symbols and line styles retain their meaning in grayscale.
INK, RUST, MUTED, GRID = "#173550", "#b44914", "#516371", "#cbd4db"


## @brief Select a visible event and verify its receipt chronology and highest revision.
# @param fleet Verified history through a fixed cutoff.
# @param event_id Exact event identifier from the fleet.
# @return One event with a chronological series of received messages.
def selected(fleet, event_id):
    events = [e for e in fleet["events"] if e["id"] == event_id]
    if len(events) != 1:
        raise ValueError("expected a unique visible event ID")
    if not 0 < fleet["cut"] <= 1:
        raise ValueError("invalid review level")
    event = events[0]
    rows = event["revisions"]
    times = [(history.utc_ns(r["received"]), r["revision"]) for r in rows]
    cutoff = history.utc_ns(fleet["as_of"])
    if (not rows or times != sorted(times) or times[-1][0] > cutoff or
            any(r["received_h"] != (t-cutoff)/history.HOUR for r, (t, _) in zip(rows, times))):
        raise ValueError("inconsistent receipt order or cutoff")
    if max(rows, key=lambda r: r["revision"]) != event["latest"]:
        raise ValueError("inconsistent highest revision")
    return event


## @brief Preserve all time series while bounding the printed receipt table to twelve rows.
# @param rows All receipt-ordered revisions.
# @param cut Inclusive research threshold.
# @return First known exceedance and rows shown in the table.
def table_rows(rows, cut):
    first = next((r for r in rows if r["pc"] is not None and r["pc"] >= cut), None)
    if len(rows) <= 12:
        return first, rows
    current = max(rows, key=lambda r: r["revision"])
    return first, [r for r in rows if r in (rows[0], first, current, rows[-1])]


## @brief Share the physical cutoff axis and leave unobserved logarithmic values absent.
# @param fig Publication canvas.
# @param rows Receipts in original order.
# @param cut Inclusive research threshold.
# @return The three aligned plot axes.
def traces(fig, rows, cut):
    x = [r["received_h"] for r in rows]
    low = min(-1., x[0]*1.05)
    axes = []
    for i in range(3):
        bottom = 1-(113+102*i)/(72*fig.get_figheight())
        ax = fig.add_axes([.099, bottom, .868, 73/(72*fig.get_figheight())],
                          sharex=axes[0] if axes else None)
        axes.append(ax)
        ax.grid(axis="y", color=GRID, lw=.42, ls="-")
        ax.set_axisbelow(True)
        ax.tick_params(length=2.6, pad=3, labelsize=9, labelbottom=i==2)
        if i:
            ax.set_ylim(bottom=0)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=4, steps=[1, 2, 2.5, 5, 10]))
        if len(rows) <= 12:
            for t in sorted(set(x)):
                ax.axvline(t, ls=":", lw=.64, color="#97acba", zorder=0)
        ax.axvline(0, color=MUTED, lw=.7, ls="-", zorder=0)
    prob, miss, sigma = axes
    sigma.set_xlim(low, max(.025, -.021*low))
    sigma.xaxis.set_major_locator(MaxNLocator(nbins=6, steps=[1, 1.2, 1.5, 2, 2.5, 5, 10]))
    sigma.set_xlabel("Receipt time relative to cutoff (h)", fontsize=9.5)
    y = [math.log10(r["pc"]) if r["pc"] else math.nan for r in rows]
    level = math.log10(cut)
    values = [v for v in y if math.isfinite(v)] + [level]
    span = max(1, max(values)-min(values))
    step = max(1, math.ceil(span/4))
    ticks = list(range(math.ceil((min(values)-.10*span)/step)*step,
                       math.floor((max(values)+.10*span)/step)*step+1, step))
    prob.set_yticks(ticks, [f"$10^{{{k}}}$" for k in ticks])
    prob.set_ylim(min(values)-.12*span, max(values)+.12*span)
    prob.axhline(level, ls=(0, (4, 2)), lw=.92, color=RUST)
    prob.plot(x, y, color=INK, lw=1.05, ls="-")
    for t, v, r in zip(x, y, rows):
        high = r["pc"] is not None and r["pc"] >= cut
        prob.plot(t, v, marker="^" if high else "o", ms=5.5 if high else 4.8,
                  mec=RUST if high else INK, mew=1., mfc=RUST if high else "white")
    for ax, key, style, marker, ink in ((miss, "miss_m", "-", "o", INK),
                                        (sigma, "sigma_major_m", "-", "s", INK),
                                        (sigma, "sigma_minor_m", "--", "o", RUST)):
        data = [r[key] if r[key] is not None else math.nan for r in rows]
        ax.plot(x, data, color=ink, lw=1.05, ls=style, marker=marker,
                ms=5.2 if marker=="s" else 4., mew=1., mfc="white" if marker=="o" else ink)
        top = max([v for v in data if math.isfinite(v)] + [ax.get_ylim()[1]/1.12])
        ax.set_ylim(0, top*1.12)
    radii = {row["radius_m"] for row in rows}
    if len(radii) == 1 and None not in radii:
        radius = radii.pop()
        miss.set_ylim(0, max(miss.get_ylim()[1], 1.12*radius))
        miss.axhline(radius, color=MUTED, ls=(0, (5, 2, 1, 2)), lw=.85,
                     label=f"Combined hard-body radius   {radius:g} m")
        fig.legend(handles=miss.lines[-1:], bbox_to_anchor=(.99, 1-132/(72*fig.get_figheight())),
                   frameon=False, loc="center right", handlelength=2.5, handletextpad=.5)
    return axes


## @brief Preserve the reported threshold decision even when rounding would cross it.
# @param pc Local collision estimate or an absent value.
# @param cut Inclusive research level.
# @return Uniform scientific notation or an explicit relation to the review level.
def probability(pc, cut):
    if pc is None:
        return "—"
    if pc == 0:
        return "0"
    shown = f"{pc:.4e}"
    if (float(shown) >= cut) != (pc >= cut):
        return "< level" if pc < cut else "≥ level"
    significand, power = shown.split("e")
    return rf"${significand}\times 10^{{{int(power)}}}$"


## @brief Add exact receipt times and matching estimates for each selected table row.
# @param fig Physical print canvas.
# @param event Joined event.
# @param fleet Verified archive.
# @param table Visible table rows.
# @param first First observed at or above the cut, or None.
def annotate(fig, event, fleet, table, first):
    w, h = fig.get_size_inches()*72
    cut = fleet["cut"]

    ## @brief Position plain identifiers without interpreting markup.
    # @param x Horizontal position in points.
    # @param y Vertical position in points.
    # @param s Display text.
    # @param align Horizontal alignment.
    # @param ink Text color.
    # @param bold Whether to emphasize the label.
    # @param size Size in points.
    # @param formula Permit mathematical typesetting for generated probability labels only.
    def label(x, y, s, align="left", ink=INK, bold=False, size=9, formula=False):
        fig.text(x/w, 1-y/h, s, color=ink, ha=align, va="center", fontsize=size,
                 weight="bold" if bold else "normal", parse_math=formula)

    ## @brief Draw a horizontal publication rule.
    # @param y Vertical position from page top.
    def rule(y):
        fig.add_artist(Line2D([7/w, 508/w], [1-y/h]*2, lw=.58, color=GRID))

    kind = "Synthetic " if fleet["synthetic"] else ""
    label(7, 9, f"{kind}CDM history     {event['primary']} / {event['secondary']}", bold=True, size=10.5)
    label(508, 9, "Receipt cutoff    "+fleet["as_of"][:-1].replace("T"," ")+" UTC", "right", bold=True)
    rule(19)
    for i, name in enumerate(["(a)  Local collision probability", "(b)  Linear miss distance (m)",
                              "(c)  Projected standard deviation (m)"]):
        label(7, 30+102*i, name, bold=True, size=10)
    level = probability(cut, cut) if float(f"{cut:.4e}") == cut else str(cut)
    fig.legend(handles=[Line2D([], [], ls=(0, (4, 2)), lw=.92, color=RUST,
                               label=f"Review level   {level}"),
                        Line2D([], [], marker="^", ms=5.5, color=RUST, ls="none",
                               label="At or above")], bbox_to_anchor=(.99, 1-30/h),
               frameon=False, ncol=2, loc="center right", handlelength=1.65, handletextpad=.5)
    fig.legend(handles=fig.axes[2].lines[-2:], labels=["Major axis", "Minor axis"],
               bbox_to_anchor=(.99, 1-234/h), frameon=False, ncol=2,
               loc="center right", handlelength=2., handletextpad=.5)
    rule(351)
    title = "(d)  "+("All receipts" if len(table)==len(event["revisions"]) else "Selected receipts")
    label(7, 363, title, bold=True, size=10)
    if first:
        label(508, 363, f"First observed at or above the level    Revision {first['revision']}",
              "right", RUST, True)
    xs = [7, 65, 264, 338, 419, 508]
    for i, s in enumerate(["Revision", "Received (UTC)", "Local Pc", "Miss (m)", "Major σ (m)", "Minor σ (m)"]):
        label(xs[i], 380, s, "left" if i<2 else "right", bold=True)
    rule(388)
    for j, r in enumerate(table):
        pc = r["pc"]
        vals = [str(r["revision"]), r["received"][:-1].replace("T", " "),
                probability(pc, cut)]
        vals.extend("—" if r[k] is None else f"{r[k]:.6g}" for k in ("miss_m", "sigma_major_m", "sigma_minor_m"))
        for i, s in enumerate(vals):
            ink = RUST if i==2 and pc is not None and pc>=cut else INK
            label(xs[i], 397+14*j, s, "left" if i<2 else "right", ink, r==event["latest"], formula=i==2)
    rule(391+14*len(table))


## @brief Reject colliding labels, including variable identifiers and high-precision UTC fields.
# @param fig Full-size publication figure.
def check_layout(fig):
    view.preflight(fig)
    renderer = fig.canvas.get_renderer()
    bounds = [label.get_window_extent(renderer) for label in fig.findobj(view.mpl.text.Text)
              if label.get_visible() and label.get_text().strip()]
    if any(a.overlaps(b) for a, b in combinations(bounds, 2)):
        raise ValueError("overlapping labels in the receipt history")


## @brief Publish a receipt history from the supplied local estimates, with no solver or network.
# @param fleet Verified receipt archive.
# @param event_id Exact event identifier from the fleet.
# @param stage Fresh private report directory.
def export(fleet, event_id, stage):
    event = selected(fleet, event_id)
    rows = event["revisions"]
    first, table = table_rows(rows, fleet["cut"])
    if any((stage/("revisions."+ext)).exists() for ext in ("pdf", "png", "txt", "csv")):
        raise ValueError("existing receipt figure in report stage")
    with view.mpl.rc_context():
        view.style()
        view.mpl.rcParams.update({"font.serif": ["STIXGeneral"], "text.color": INK,
                                  "axes.labelcolor": INK, "xtick.color": INK,
                                  "ytick.color": INK, "pdf.fonttype": 42})
        fig = view.plt.figure(figsize=(7.16, (397+14*len(table))/72))
        try:
            traces(fig, rows, fleet["cut"])
            annotate(fig, event, fleet, table, first)
            check_layout(fig)
            meta = dict(Title="Conjunction revisions by receipt time", Author="Watson",
                        Creator="Conjkit / SciencePlots")
            fig.savefig(stage/"revisions.pdf", metadata=meta)
            fig.savefig(stage/"revisions.png", dpi=600, metadata=meta)
        finally:
            view.plt.close(fig)
    kind = "synthetic " if fleet["synthetic"] else ""
    caption = (f"Receipt history of {kind}event {event['id']} through {fleet['as_of']}. "
               f"The highest revision, {event['latest']['message_id']}, appears in bold. "
               "Each marker represents a received conjunction data message (CDM). "
               "Connecting lines show arrival order only. "
               f"(a) Local collision probability on a logarithmic scale with a review level of {fleet['cut']}. "
               "Zero and unavailable probabilities have no logarithmic marker. "
               "(b) Miss distance in meters. (c) Principal standard deviations in the encounter plane, in meters. "
               "(d) Receipt times and estimates in arrival order. Dashes indicate unavailable values. "
               "Both miss distance and covariance can change between revisions.")
    (stage/"revisions.txt").write_text(caption+"\n", encoding="utf-8")
    fields = ("revision", "message_id", "created", "received", "tca", "status", "reason",
              "method", "pc", "provider_method", "provider_pc", "miss_m", "radius_m",
              "sigma_major_m", "sigma_minor_m", "sha256")
    with (stage/"revisions.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["event", "as_of", "cut", *fields])
        for row in rows:
            writer.writerow([event_id, fleet["as_of"], fleet["cut"], *(row[k] for k in fields)])


## @brief Verify the saved review and publish the focused figure and data together.
# @param source Path to review.json.
# @param digest Trusted SHA-256 of the review.
# @param event_id Exact event identifier in the saved snapshot.
# @param dest New private output directory.
def render(source, digest, event_id, dest):
    import review
    if dest.exists():
        raise ValueError("choose a new output directory")
    data, _ = review.saved(source, digest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as folder:
        stage = Path(folder) / "report"
        stage.mkdir(mode=0o700)
        export(data["fleet"], event_id, stage)
        stage.rename(dest)


## @brief Reprint one event without running the native calculator.
# @param argv Optional command-line argument vector.
# @return Zero on publication or one on validation or output failure.
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--saved-review", type=Path, required=True)
    parser.add_argument("--sha256", required=True, help="Trusted SHA-256 of review.json")
    parser.add_argument("--event", required=True, help="Visible event ID")
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    args = parser.parse_args(argv)
    try:
        render(args.saved_review, args.sha256, args.event, args.out)
    except (OSError, ValueError, KeyError, OverflowError, TypeError, IndexError) as exc:
        print(exc, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
