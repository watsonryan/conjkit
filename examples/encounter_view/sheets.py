## @file sheets.py
# @brief Print fleet timelines, CDM updates and candidate catalog comparisons with SciencePlots.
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
    label(fig, .22, 8.56, "Ground analysis only. No maneuver clearance.", 8.6, MUTED)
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
    label(fig, .22, mid+.26, "Decision timeline", 11, INK, True)
    label(fig, .22, mid+.51, "The shaded span reserves the six planning steps before the latest burn.", 9., MUTED)
    ax = panel(fig, .72, mid+1.04, 6.09, 6.37-mid)
    ax.grid(False, axis="y")
    ax.axvline(0, color=MUTED, ls=":", lw=1.)
    y = np.arange(len(events))
    review, burn, tca = (np.array([e[key] for e in events]) for key in ("review_h", "burn_h", "tca_h"))
    ax.hlines(y, burn, tca, lw=1., ls="--", color=BLUE)
    ax.hlines(y, review, burn, lw=9., color="#b5d4e3")
    for x, marker, color, text in ((review, "D", RUST, "Review by"), (burn, "|", INK, "Latest burn"),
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
    label(fig, .22, 4.93, "Decision timeline", 11., INK, True)
    label(fig, W-.22, 4.93, f"TCA    {latest['tca']}", 9., BLUE, True, True)
    label(fig, .22, 5.21, "Review by    "+event["review_by"], 8.8, RUST, True)
    label(fig, W-.22, 5.21, "Latest burn    "+event["latest_burn"], 8.8, INK, True, True)
    steps = event["timeline"]
    total = sum(fleet["margins_s"].values())
    colors = [BLUE, TEAL, "#704d83", "#97621b", "#397991", "#7e3430"]
    for i, step in enumerate(steps):
        color = colors[i]
        start, end = step["start_h"], step["end_h"]
        if total and end > start:
            ratio = 6.72*3600/total
            box(fig, .22+(start-event["review_h"])*ratio, 5.45, (end-start)*ratio, .21, color)
        x0, y0 = .22+2.27*(i % 3), 5.92+.26*(i//3)
        box(fig, x0, y0-.05, .10, .10, color)
        label(fig, x0+.17, y0, f"{step['stage']}    {(end-start)*60:.4g} min", 8.7)
    rule(fig, 6.43)
    label(fig, .22, 6.69, "Review basis", 10.8, INK, True)
    label(fig, .22, 6.98, short("   /   ".join(event["reasons"]) or "Review latest CDM", 92), 9., RUST, True)
    label(fig, .22, 7.26, f"Latest receipt    {latest['received']}      /      Created    {latest['created']}", 8.7)
    label(fig, .22, 7.52, "CDM    "+short(latest["message_id"], 25)+"      /      SHA-256    "+latest["sha256"][:16], 8.7)
    state = "Stale" if event["stale"] else "Current"
    if event["refresh_by_review"]:
        state += "   /   Refresh by review"
    elif event["refresh_by_burn"]:
        state += "   /   Refresh by burn"
    label(fig, .22, 7.82, f"{state}   /   Age {int(event['age_ns'])/3.6e12:.4g} h   /   Expires {event['expires']}",
          8.5, RUST if event["stale"] else MUTED, True)
    provider = (latest["provider_pc"] or "—")+"   /   "+(latest["provider_method"] or "—")
    label(fig, .22, 8.08, "Provider Pc    "+short(provider, 45)+"     /     No log point for missing or zero Pc.",
          8.5, MUTED)
    return fig, (.04, H-4.66, W-.08, 2.80)


## @brief Keep nearby grid coordinates visually distinct even across multiple pages.
# @param values Complete ordered leads in seconds or signed transverse impulses in m/s.
# @param leads Whether to display leads in hours.
# @return Unique short labels, falling back to one-based axis indices on a very dense grid.
def axis_labels(values, leads):
    for digits in range(4, 8):
        labels = {v: f"{v/3600:.{digits}g} h" if leads else f"{v:+.{digits}g}" for v in values}
        if len(set(labels.values())) == len(values) and max(map(len, labels.values())) <= 10:
            return labels
    return {v: f"#{i}" for i, v in enumerate(values, 1)}


## @brief Show every signed impulse and lead, flagging new risks even in expired windows.
# @param fleet Supplied mission policy and cutoff.
# @param plan Joined coast and candidate screens.
# @param leads Lead times in this page's columns.
# @param impulses Transverse impulses in this page's rows.
# @param number Page index.
# @return Maneuver grid and a representative catalog comparison.
def trades(fleet, plan, leads, impulses, number):
    lookup = {(c["lead_s"], c["dv_mps"]): c for c in plan["candidates"]}
    coast = plan["coast"]
    title = "Maneuver trade space    /    "+short(plan["event_id"])
    subtitle = (f"Trials    {len(plan['candidates'])}     /     Objects per trial    {len(coast['screens'])}"
                f"     /     {short(plan['target'])} coast Pc    {display_pc(coast['target_pc'], fleet['cut'])}")
    fig = sheet(fleet, title, subtitle, number)
    label(fig, .22, 1.37, "Residual target Pc by lead time (h)", 11., INK, True)
    label(fig, W-.22, 1.37, "Signed transverse impulse", 9., MUTED, right=True)
    label(fig, .22, 1.65, "+   New crossing       •   At or above level without new crossing       *   Outside time budget", 8.8)
    lead_labels = axis_labels(plan.get("leads_s", leads), True)
    dv_labels = axis_labels(plan.get("dv_mps", impulses), False)
    width = 5.81/len(leads)
    label(fig, .22, 1.99, "Δv (m/s)", 9, MUTED, True)
    rows = []
    for j, lead in enumerate(leads):
        x = 1.08+j*width
        outside = lookup[lead, impulses[0]]["timing"] != "In window"
        label(fig, x+.09, 1.99, lead_labels[lead] + (" *" if outside else ""),
              9, RUST if outside else BLUE, True)
        for i, impulse in enumerate(impulses):
            trial = lookup[lead, impulse]
            rows.append(trial)
            y = 2.30+i*.334
            if j == 0:
                label(fig, .96, y, dv_labels[impulse], 8.9, INK, True, True)
            high = trial["worst_pc"] >= fleet["cut"]
            mark = "+" if trial["new"] else "•" if high else ""
            fill = "#ffd8bd" if trial["new"] else "#f6ead4" if high else "#e1f0f3"
            box(fig, x, y-.154, width-.022, .307, fill)
            label(fig, x+.035, y, mark, 8.6, RUST, True)
            label(fig, x+width-.075, y, display_pc(trial["target_pc"], fleet["cut"]),
                  8.4, INK, right=True)
    # Show one time-eligible crossing where available. Retain every case in HTML and JSON.
    example = next((c for c in rows if c["new"] and c["timing"] == "In window"),
                   next((c for c in rows if c["new"]), rows[0]))
    rule(fig, 5.61)
    label(fig, .22, 5.84, "Catalog example", 11., INK, True)
    label(fig, W-.22, 5.84, f"{lead_labels[example['lead_s']]} lead     /     {dv_labels[example['dv_mps']]} m/s"
          "     /     "+example["timing"], 9., BLUE, True, True)
    cols = [.24, -2.12, -3.24, -4.39, -5.43, -6.88]
    line(fig, 6.16, cols, ["Object", "Coast Pc", "Trial Pc", "Miss (m)", "TCA (s)", "Trial status"],
         8.9, MUTED, True)
    comparisons = list(zip(coast["screens"], example["screens"]))
    comparisons[1:] = sorted(comparisons[1:], key=lambda ab: (ab[1]["introduced"], ab[1]["pc"]), reverse=True)
    for i, (before, after) in enumerate(comparisons[:3]):
        status = "New crossing" if after["introduced"] else "At or above" if after["above"] else "Below"
        line(fig, 6.45+i*.27, cols, [short(after["object"], 12), display_pc(before["pc"], fleet["cut"]),
             display_pc(after["pc"], fleet["cut"]), f"{after['miss_m']:,.2f}", f"{after['tca_s']:+.4g}", status],
             8.9, RUST if after["above"] else INK, after["introduced"])
    lo, hi = plan["window_s"]
    label(fig, .22, 7.36, f"Only the supplied objects, {lo:+g} to {hi:+g} s from {plan['epoch_utc']}.", 8.8, MUTED)
    event = next(e for e in fleet["events"] if e["id"] == plan["event_id"])
    state = "Stale" if event.get("stale") else "Current"
    if example.get("refresh_by_review"):
        state += "   /   Refresh by review"
    elif example.get("refresh_by_burn"):
        state += "   /   Refresh by burn"
    reason = state+"   /   "+"   /   ".join(event.get("reasons", []))
    label(fig, .22, 7.65, "CDM review    "+short(reason, 83), 8.7, RUST, True)
    label(fig, .22, 8.16, "Target and up to two other objects shown. The dashboard includes every supplied pair.", 8.5, MUTED)
    label(fig, .22, 7.94, "Two-body impulses, frozen independent RTN position errors and 2D disk Pc. No burn dispersion.", 8.7, MUTED)
    return fig


## @brief Paginate all fleet events and the full candidate grid with stable numeric names.
# @param data Fleet and optional single-event maneuver plan.
# @return Iterator of file stem, figure and optional web crop for every page.
def pages(data):
    fleet, plan = data["fleet"], data["plan"]
    number = 0
    for start in range(0, len(fleet["events"]), 7):
        number += 1
        yield f"{number:02d}-fleet", overview(fleet, start, number), None
    for event in fleet["events"]:
        number += 1
        yield (f"{number:02d}-history", *evolution(fleet, event, number))
    if plan:
        for j in range(0, len(plan["leads_s"]), 6):
            for i in range(0, len(plan["dv_mps"]), 10):
                number += 1
                fig = trades(fleet, plan, plan["leads_s"][j:j+6], plan["dv_mps"][i:i+10], number)
                yield f"{number:02d}-trades", fig, None
