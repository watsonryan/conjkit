## @file sheets.py
# @brief Print review deadlines and CDM histories with SciencePlots.
# @author Watson
from decimal import Decimal
import math

import numpy as np
from matplotlib.patches import Rectangle

import view
from view import INK, BLUE, TEAL, RUST, MUTED, GRID, W, H, label, rule, panel, sci, display_pc


## @brief Draw a figure-space rectangle using the top-left printing origin.
# @param fig Current page.
# @param x Left edge in inches.
# @param y Top edge in inches.
# @param w Width in inches.
# @param h Height in inches.
# @param color Fill color.
def box(fig, x, y, w, h, color):
    fig.add_artist(Rectangle((x/W, 1-(y+h)/H), w/W, h/H, transform=fig.transFigure,
                             facecolor=color, edgecolor="none", zorder=0))


## @brief Truncate only display names. Full names remain in the linked HTML and audit record.
# @param text Original name.
# @param length Maximum displayed characters.
# @return Short display label with a visible ellipsis where appropriate.
def short(text, length=18):
    return text if len(text) <= length else text[:length-1]+"…"


## @brief Pair an absolute cutoff and study type with every printed page.
# @param fleet Replay data.
# @param title Sheet title.
# @param subtitle Supplementary context.
# @param number One-based page index.
# @return New print figure.
def sheet(fleet, title, subtitle, number):
    fig = view.plt.figure(figsize=(W, H))
    mode = "SYNTHETIC" if fleet["synthetic"] else "GROUND STUDY"
    if not fleet.get("complete", True):
        mode += "    /    INCOMPLETE"
    label(fig, .22, .21, "CONJKIT     /     "+mode, 9, TEAL, True)
    stamp = fleet["as_of"].replace("T", " ")
    label(fig, W-.22, .21, f"AS OF    {stamp}     /     {number:02d}", 8.7, MUTED, True, True)
    rule(fig, .35, INK, 1.)
    label(fig, .22, .62, short(title, 48), 16, INK, True)
    label(fig, .22, .94, short(subtitle, 96), 9.5, MUTED)
    rule(fig, 1.13)
    rule(fig, 8.34)
    label(fig, .22, 8.56, "Ground analysis only.", 8.6, MUTED)
    label(fig, W-.22, 8.56, "Review level    "+sci(fleet["cut"]), 8.6, TEAL, True, True)
    return fig


## @brief Print a row of values using left or right alignment from the sign of each position.
# @param fig Current figure.
# @param y Row center.
# @param positions Signed column anchors in inches.
# @param cells Labels in matching order.
# @param size Type size in points.
# @param color Text color.
# @param bold Emphasize this row.
def line(fig, y, positions, cells, size=9., color=INK, bold=False):
    for pos, text in zip(positions, cells):
        label(fig, abs(pos), y, str(text), size, color, bold, pos < 0)


## @brief Express the age limit on the same time axis as the review deadline and TCA.
# @param fleet Review policy with maximum message age in seconds.
# @param event Latest CDM age in nanoseconds at the receipt cutoff.
# @return Signed hours from the cutoff to the age limit.
def expiry_h(fleet, event):
    return (fleet["max_age_s"] * 1_000_000_000 - int(event["age_ns"])) / 3.6e12


## @brief Show every encounter in policy order with a common time axis for all milestones.
# @param fleet Replay data.
# @param start First rank on the page, zero based.
# @param number Page index.
# @return Fleet sheet with up to seven encounters.
def overview(fleet, start, number):
    events = fleet["events"][start:start+7]
    count = len(fleet["events"])
    summary = (f"Ranks {start+1}–{start+len(events)} of {count}     /     "
               "Latest visible revision for each event     /     Hours from cutoff")
    fig = sheet(fleet, "Fleet review queue", summary, number)
    cols = [.24, .63, 2.18, -4.03, -4.96, -5.97, -6.89]
    line(fig, 1.39, cols, ["#", "Event", "Priority", "Local Pc", "Miss (m)", "Review (h)", "TCA (h)"],
         8.8, MUTED, True)
    for i, event in enumerate(events):
        r = event["latest"]
        y = 1.77+.37*i
        if i % 2 == 0:
            box(fig, .22, y-.17, 6.72, .34, "#edf4f7")
        line(fig, y, cols, [start+i+1, short(event["id"], 13), "", display_pc(r["pc"], fleet["cut"]),
                            "—" if r["miss_m"] is None else f"{r['miss_m']:,.1f}", f"{event['review_h']:+.2f}", f"{event['tca_h']:+.2f}"])
        priority = event["priority"]
        label(fig, cols[2], y, priority, 9., RUST if priority != "Review" else BLUE, True)
    mid = 2.03+.37*(len(events)-1)
    rule(fig, mid)
    label(fig, .22, mid+.26, "Review timeline", 11, INK, True)
    label(fig, .22, mid+.51, "A CDM that expires before the review deadline may need an update.", 9., MUTED)
    ax = panel(fig, .72, mid+1.04, 6.09, 6.37-mid)
    ax.grid(False, axis="y")
    ax.axvline(0, color=MUTED, ls=":", lw=1.)
    y = np.arange(len(events))
    review, tca = (np.array([e[key] for e in events]) for key in ("review_h", "tca_h"))
    expiry = [expiry_h(fleet, e) for e in events]
    ax.hlines(y, review, tca, lw=1.5, color=GRID)
    for x, marker, color, text in ((expiry, "|", TEAL, "CDM expires"), (review, "D", RUST, "Review by"),
                                   (tca, "o", BLUE, "Closest approach")):
        ax.plot(x, y, marker=marker, ls="none", color=color, ms=10 if marker == "|" else 5,
                label=text, markeredgewidth=1.2)
    ax.legend(ncol=3, loc="lower left", bbox_to_anchor=(0, 1.02), borderaxespad=0, fontsize=9)
    ax.set_yticks(y, [str(start+i+1) for i in y])
    ax.set(ylim=(len(events)-.5, -.5), ylabel="Rank", xlabel="Hours from cutoff")
    ax.margins(x=.06)
    label(fig, .22, 8.09, "Priority reflects the supplied rules. A low point estimate alone cannot clear a conjunction.",
          8.7, MUTED)
    return fig


## @brief Draw selected and provider probabilities without converting rare provider tails to zero.
# @param ax Probability panel.
# @param revisions Receipt-ordered samples.
# @param cut Local point threshold.
def probabilities(ax, revisions, cut):
    for field, name, color, marker in (("pc", "Local", BLUE, "o"), ("provider_pc", "Provider", TEAL, "s")):
        xy = []
        for r in revisions:
            p = r[field]
            if field == "provider_pc" and p is not None:
                p = Decimal(p)
            xy.append((r["received_h"], view.log_pc(p) if p else np.nan))
        if any(math.isfinite(v) for _, v in xy):
            ax.plot(*zip(*xy), marker=marker, lw=1.15, ms=4., color=color,
                    label=name, ls="-" if field == "pc" else "--")
    ax.axhline(math.log10(cut), lw=1., color=RUST, ls=":", label="Level")
    ax.set_ylabel(r"$\log_{10}$ Pc")
    ax.legend(loc="lower left", ncol=3, bbox_to_anchor=(0, 1.01), borderaxespad=0,
              columnspacing=.95, handlelength=1.7, fontsize=8.4)


## @brief Pair covariance axes and risk with the times the messages first became available.
# @param fleet Replay data.
# @param event A single associated event with one or more revisions.
# @param number Page index.
# @return Event page and the two-panel crop for the offline dashboard.
def evolution(fleet, event, number):
    latest, rev = event["latest"], event["revisions"]
    mode = "Shared density" if fleet["shared"] else "Independent errors"
    title = short(event['id'], 14)+"    /    "+short(event['primary'], 13)+"   ×   "+short(event['secondary'], 13)
    subtitle = (f"{event['priority']}   /   Revision {latest['revision']}   /   "
                f"{len(rev)} received   /   {mode}   /   {latest['method']}")
    fig = sheet(fleet, title, subtitle, number)
    miss = "—" if latest["miss_m"] is None else f"{latest['miss_m']:,.1f} m"
    area = "—" if latest["area95_m2"] is None else f"{latest['area95_m2']:.4g} m²"
    stats = [("Local Pc", display_pc(latest["pc"], fleet["cut"])), ("Linear miss", miss),
             ("95% area", area), ("Review in", f"{event['review_h']:+.2f} h")]
    for i, (key, val) in enumerate(stats):
        label(fig, .22+1.72*i, 1.37, key, 8.8, MUTED, True)
        label(fig, .22+1.72*i, 1.63, val, 13, RUST if i == 3 else BLUE, True)
    rule(fig, 1.83)
    x = [r["received_h"] for r in rev]
    for i, name in enumerate(["Collision probability", "Projected uncertainty"]):
        label(fig, .22+3.48*i, 2.06, name, 11., INK, True)
        ax = panel(fig, .78+3.48*i, 2.58, 2.56, 1.55)
        if i == 0:
            probabilities(ax, rev, fleet["cut"])
        else:
            for key, color, marker, text in (("sigma_major_m", TEAL, "o", "Major"),
                                              ("sigma_minor_m", BLUE, "s", "Minor")):
                ax.plot(x, [r[key] if r[key] is not None else np.nan for r in rev], color=color, marker=marker, lw=1.15,
                        ms=4., label=text, ls="-" if marker == "o" else "--")
            ax.legend(loc="lower left", ncol=2, bbox_to_anchor=(0, 1.01), borderaxespad=0, fontsize=8.4)
            ax.set_ylabel("Principal σ (m)")
            ax.set_ylim(bottom=0)
        span = max(x)-min(x)
        pad = .055*span if span else .5
        ax.set(xlabel="Receipt time from cutoff (h)", xlim=(min(x)-pad, max(x)+pad))
        ax.ticklabel_format(useOffset=False)
    rule(fig, 4.69)
    anchors = [.22, 2.36, -6.90]
    line(fig, 4.94, anchors, ["Review timeline", "UTC", "Hours from cutoff"], 9., MUTED, True)
    for i, (name, stamp, hours, color) in enumerate([
            ("CDM created", latest["created"], -int(event["age_ns"]) / 3.6e12, INK),
            ("CDM received", latest["received"], latest["received_h"], INK),
            ("CDM expires", event["expires"], expiry_h(fleet, event), TEAL),
            ("Review by", event["review_by"], event["review_h"], RUST),
            ("Closest approach", latest["tca"], event["tca_h"], BLUE)]):
        line(fig, 5.2+.25*i, anchors, [name, stamp, f"{hours:+.3f}"], 9., color, i == 3)
    rule(fig, 6.43)
    label(fig, .22, 6.69, "Review basis", 10.8, INK, True)
    label(fig, .22, 6.98, short("   /   ".join(event["reasons"]) or "Review latest CDM", 92), 9., RUST, True)
    label(fig, .22, 7.26, f'Originator    {short(latest["originator"], 20)}      /      Combined radius    {latest["radius_m"]:.5g} m', 8.7)
    label(fig, .22, 7.52, "CDM    "+short(latest["message_id"], 25)+"      /      SHA-256    "+latest["sha256"][:16], 8.7)
    state = "Stale" if event["stale"] else "Current"
    if event["refresh_by_review"]:
        state += "   /   Refresh by review"
    label(fig, .22, 7.82, f"{state}   /   Age {int(event['age_ns'])/3.6e12:.4g} h   /   Age limit {fleet['max_age_s']/3600:.4g} h",
          8.5, RUST if event["stale"] else MUTED, True)
    provider = (latest["provider_pc"] or "—")+"   /   "+(latest["provider_method"] or "—")
    label(fig, .22, 8.08, "Provider Pc    "+short(provider, 45)+"     /     No log point for missing or zero Pc.",
          8.5, MUTED)
    return fig, (.04, H-4.66, W-.08, 2.80)


## @brief Paginate the fleet queue and each event history in review order.
# @param data Fleet review data.
# @return Iterator of file stem, figure and optional web crop for every page.
def pages(data):
    fleet = data["fleet"]
    number = 0
    for start in range(0, len(fleet["events"]), 7):
        number += 1
        yield f"{number:02d}-fleet", overview(fleet, start, number), None
    for event in fleet["events"]:
        number += 1
        yield (f"{number:02d}-history", *evolution(fleet, event, number))
