## @file campaign_figure.py
# @brief Paired nominal visits, integrated entry counts and separate local estimates.
# @author Watson
"""Scientific figures for supplied trajectories, using only the verified native ledgers."""
from collections import defaultdict
from datetime import date, timedelta
from decimal import Decimal
import math

import view
from matplotlib import ticker
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

## @brief Double-column page width and ink colors shared with the other research figures.
WIDTH = 7.16
## @brief Baseline, alternative, missing evidence, grid and secondary labels.
NAVY, ORANGE, GAP, RULE, GRAY = "#173550", "#b44914", "#86253b", "#bbc9d1", "#486276"
## @brief Units are integer nanoseconds per displayed unit.
SCALES = (("ns", 1), ("µs", 1000), ("ms", 1000000), ("s", 1000000000))


## @brief Choose one shared time axis for every page, preserving integer arithmetic at origin.
# @param geometry All frozen pair duties.
# @return Origin in TAI ns, label unit and integer scale.
def scale_for(geometry):
    start = min(int(g["begin_ns"]) for g in geometry)
    span = max(int(g["end_ns"]) for g in geometry) - start
    unit, scale = max((pair for pair in SCALES if span >= pair[1]), key=lambda p: p[1])
    return start, unit, scale


## @brief Render a decimal elapsed offset without losing subsecond brackets at a large epoch.
# @param ns TAI nanoseconds in the saved row.
# @param axis Shared axis from scale_for.
# @return Exact offset in the chosen unit.
def elapsed(ns, axis):
    start, _, scale = axis
    return format(Decimal(int(ns)-start)/scale, 'f')


## @brief Use only the recorded UTC offset intervals. Keep TAI for uncovered dates or leap gaps.
# @param ns Stored TAI timestamp.
# @param model Resolved time table from the native run.
# @return Display clock labeled with its scale.
def clock(ns, model):
    epoch = date(1970, 1, 1)
    changes = model["offsets"]
    for i, item in enumerate(changes):
        end = changes[i+1]["date"] if i+1 < len(changes) else model["offsets_end"]
        seconds, nanos = divmod(int(ns) - int(item["offset"])*10**9, 10**9)
        days, second = divmod(seconds, 86400)
        if (date.fromisoformat(item["date"])-epoch).days <= days < (date.fromisoformat(end)-epoch).days:
            suffix = (f".{nanos:09d}").rstrip("0") if nanos else ""
            return (f"{epoch+timedelta(days=days)} {second//3600:02}:{second//60%60:02}:"
                    f"{second%60:02}{suffix} UTC")
    return f"{ns} TAI ns"


## @brief Display only parent comparisons established by the native association rules.
# @param g Saved geometry with introduction and removal counts.
# @return Compact description, including holds on unresolved parentage.
def change(g):
    if g["status"] != "computed":
        return "Unresolved"
    if not g["parent"]:
        return "Baseline"
    if not g["associated"]:
        return "Unassociated"
    add, drop = g["introduced"], g["removed"]
    if add and drop:
        return f"+{add} / −{drop}"
    return f"{add} introduced" if add else f"{drop} removed" if drop else "Matched" if g["visits"] else "No visits"


## @brief Show six significant digits, retaining small nonzero values in scientific notation.
# @param value Stored estimate or absent result.
# @return Numerical label or explicit absence.
def estimate(value):
    return "Unavailable" if value is None else f"{value:.6g}".replace("e-","e−")


## @brief Order by physical pair within the original scenario order.
# @param run Verified evidence.
# @return Geometry rows and per-duty results, without positional joins.
def paired(run):
    groups, rows = defaultdict(list), defaultdict(list)
    for g in run["coverage"]["geometry"]:
        groups[g["primary"], g["secondary"]].append(g)
    for r in run["rows"]:
        rows[r["pair_digest"]].append(r)
    return list(groups.values()), rows


## @brief Draw text and rules in typographic points using a fixed-width page.
class Sheet:
    ## @brief Create axes with a physical page scale.
    # @param height Height in points.
    def __init__(self, height):
        ## @brief Canvas height in points.
        self.height = height
        ## @brief Print page with a fixed physical scale.
        self.fig = view.plt.figure(figsize=(WIDTH, height/72))
        ## @brief Canvas width in points.
        self.width = WIDTH*72

    ## @brief Place a label within a bounded column. Keep full identifiers in the HTML.
    # @param x Horizontal position from left in points.
    # @param y Vertical position from top in points.
    # @param value Label text.
    # @param width Optional maximum width in points.
    # @param color Text ink.
    # @param weight Typeface weight.
    # @param align Horizontal alignment.
    # @param size Type size in points.
    def text(self, x, y, value, width=None, color=NAVY, weight="normal", align="left", size=9.3):
        t = self.fig.text(x/self.width, 1-y/self.height, str(value), va="center", ha=align,
                          color=color, fontsize=size, weight=weight, parse_math=False)
        if width:
            # Measure text including wide capitals and Unicode glyphs at the publication size.
            s = str(value)
            limit = width*self.fig.dpi/72
            if t.get_window_extent().width > limit:
                lo, hi = 0, len(s)
                while lo+1 < hi:
                    mid = (lo+hi)//2
                    t.set_text(s[:mid]+"…")
                    if t.get_window_extent().width <= limit:
                        lo = mid
                    else:
                        hi = mid
                t.set_text(s[:lo]+"…")

    ## @brief Draw a thin horizontal separator across a table.
    # @param y Vertical coordinate from page top.
    # @param color Rule ink.
    def rule(self, y, color=RULE):
        self.fig.add_artist(Line2D([.014, .986], [1-y/self.height]*2,
                                   transform=self.fig.transFigure, color=color, lw=.55))

    ## @brief Add a plot aligned to physical table columns.
    # @param x Left coordinate.
    # @param y Top coordinate.
    # @param width Width in points.
    # @param height Height in points.
    # @return Plot axes.
    def axes(self, x, y, width, height):
        return self.fig.add_axes([x/self.width, 1-(y+height)/self.height,
                                  width/self.width, height/self.height])


## @brief Isolate unsupported events without invalidating either neighboring segment.
# @param row Verified window result.
# @return Recorded transition times with an unsupported one-sided limit.
def failed_transitions(row):
    return [j["epoch_ns"] for j in row.get("transitions", []) if j["status_code"] not in (0, 1)]


## @brief Print one timeline with independent support markings and exact native totals.
# @param page Layout.
# @param duties Ordered pairs and their supplied alternatives.
# @param entries Window results by duty, all for this one requested method.
# @param axis Integer time reference.
# @param span Common horizon end in plotted units.
# @param model Native settings.
# @param ordinal Request identifier.
# @return First free vertical position.
def timeline(page, duties, entries, axis, span, model, ordinal):
    unit = axis[1]
    page.text(8, 12, "(a)  Screening windows and closest approach", weight="bold", size=10.5)
    page.text(507, 12, f"Screen {model['screen_m']:g} m     •     Combined radius {model['radius_m']:g} m",
              238, align="right", color=GRAY)
    page.rule(23, NAVY)
    for x, s in [(8,"Pair"),(64,"Trajectory"),(358,"Change")]:
        page.text(x, 33, s, weight="bold")
    page.text(507, 33, "Expected entries", weight="bold", align="right")
    page.text(236, 33, f"Time from start ({unit})", align="center", weight="bold")
    page.rule(42)
    ax = page.axes(130, 43, 212, 21*len(duties))
    ax.set_xlim(0,span)
    ax.set_ylim(len(duties)-.5, -.5)
    ax.set_yticks([])
    ax.spines['left'].set_visible(False)
    ax.xaxis.set_major_locator(ticker.MaxNLocator(nbins=5, steps=[1,2,5,10]))
    ax.xaxis.set_major_formatter(lambda x,_: f"{x:g}")
    ax.tick_params(labelsize=9, pad=3, length=2.5, colors=GRAY)
    ax.grid(axis='x', color='#d9e1e6', linewidth=.5, zorder=0)
    ax.set_axisbelow(True)
    previous = None
    roles = {s["id"]: s["role"] for s in model["scenarios"]}
    show_parents = any(role in ("reconstruction", "dispersion") for role in roles.values())
    descriptions = {"nominal": "Nominal", "candidate": "Planned",
                    "dispersion": "Stress case", "reconstruction": "Reconstructed"}
    for n,g in enumerate(duties):
        pair = f"{g['primary']} / {g['secondary']}"
        y = 53.5 + 21*n
        if pair != previous and n:
            page.rule(y-10.5)
        previous = pair
        row = entries[g["pair_digest"]]
        value = row["value"]
        role = roles[g["scenario"]]
        ink = ("#006c69" if role == "reconstruction" else "#68528a" if role == "dispersion"
               else ORANGE if g["parent"] else NAVY)
        page.text(8,y,pair,51,weight="bold")
        page.text(64,y-4.5 if show_parents else y,g["scenario"],61,color=ink)
        if show_parents:
            page.text(64,y+5,descriptions[role],61,color=GRAY,size=8)
        relative = show_parents and g["parent"]
        page.text(358,y-4.5 if relative else y,change(g),64, color=GAP if g["status"]!="computed" else NAVY)
        if relative:
            page.text(358,y+5,"vs. "+g["parent"],64,color=GRAY,size=8)
        page.text(507,y,estimate(value),82, color=GAP if value is None else NAVY, align="right",
                  weight="bold" if value is None else "normal")
        x0,x1 = [float(elapsed(g[k],axis)) for k in ("begin_ns","end_ns")]
        ax.plot([x0,x1],[n,n], color="#a9bbc5",lw=.85,ls="-",zorder=.7)
        for visit in g["visits"]:
            a,b = [float(elapsed(visit[k],axis)) for k in ("begin_ns","end_ns")]
            ax.add_patch(Rectangle((a,n-.18),b-a,.36,facecolor=ink if visit["confirmed"] else "white",
                                   edgecolor=ink,lw=.8,zorder=2,ls="-" if visit["confirmed"] else "--"))
            if a==b:
                ax.plot(a,n,"|",ms=7, color=ink)
            if visit["minimum_lo_ns"] is not None:
                lo,hi = [float(elapsed(visit[k],axis)) for k in ("minimum_lo_ns","minimum_hi_ns")]
                ax.plot([lo,hi],[n,n],lw=2.4,ls="-",color="white",marker="|",ms=12,
                        markeredgewidth=2.5,zorder=4,clip_on=False)
                ax.plot([lo,hi],[n,n],lw=1.4,ls="-",color="#14191f",marker="|",ms=12,
                        markeredgewidth=1.1,zorder=5,clip_on=False)
        gaps = [(float(elapsed(s["begin_ns"],axis)),float(elapsed(s["end_ns"],axis)))
                for s in row.get("segments",[]) if s["count"] is None]
        for ns in failed_transitions(row):
            ax.plot(float(elapsed(ns,axis)),n+.25,marker="X",ms=6.5,color=GAP,
                    mec="white",mew=.6,zorder=7,clip_on=False)
        if value is None and not row.get("segments"):
            gaps = [(x0,x1)]
        for a,b in gaps:
            ax.add_patch(Rectangle((a,n+.23),b-a,.2,facecolor="white",edgecolor=GAP,
                                   hatch="////",lw=.7,zorder=6))
    pos = 43+21*len(duties)+25
    page.text(8,pos, "Start   "+clock(axis[0], model), 223,color=GRAY, size=9)
    suffix = "" if ordinal is None else f"  Request {ordinal}"
    page.text(507,pos, "Bars show visits. Ticks bracket closest approach."+suffix,
              272,align="right",color=GRAY,size=9)
    return pos+13


## @brief Show counts on individual native intervals without converting them to rates or probabilities.
# @param page Print sheet.
# @param pos Top coordinate.
# @param groups Complete ordered pairs with aligned intervals.
# @param entries One native count request per duty.
# @param axis Shared time scale.
# @return First free vertical position.
def contributions(page, pos, groups, entries, axis):
    page.rule(pos)
    page.text(8,pos+14,"(b)  Expected inward entries per interval", weight="bold",size=10.5)
    colors = [NAVY,ORANGE]
    for j,g in enumerate(groups[0]):
        x = 294+106*j
        page.fig.add_artist(Rectangle((x/page.width,1-(pos+18)/page.height),12/page.width,8/page.height,
                                      transform=page.fig.transFigure,facecolor=colors[j] if not j else "white",
                                      edgecolor=colors[j],hatch="///" if j else None,lw=.85))
        page.text(x+17,pos+14,g["scenario"],86, color=colors[j])
    high = max((s["count"] or 0 for r in entries.values() for s in r["segments"]),default=0) or 1
    power = int(math.floor(math.log10(high))) if high < .01 or high >= 100 else 0
    norm = 10.**power if power>=-323 else 1.
    if norm == 1.:
        power = 0
    height = 88
    for i,group in enumerate(groups):
        x = 43+249*i
        a = page.axes(x, pos+38, 206 if len(groups)==2 else 455, height)
        rows = [entries[g["pair_digest"]]["segments"] for g in group]
        n = len(rows[0])
        a.set_xlim(-.5,n-.5)
        a.set_ylim(0,1.12*high/norm)
        a.grid(axis="y",color="#d5dfe5",lw=.48)
        a.set_axisbelow(True)
        a.yaxis.set_major_locator(ticker.MaxNLocator(nbins=4,steps=[1,2,2.5,5,10]))
        a.yaxis.set_major_formatter(lambda y,_:f"{y:g}")
        a.tick_params(axis="x",length=0,pad=4, labelsize=9)
        a.tick_params(axis="y",length=2, pad=3, labelsize=9)
        a.set_xticks(range(n),[elapsed(s["begin_ns"],axis)+"–"+elapsed(s["end_ns"],axis)
                               for s in rows[0]])
        a.set_ylabel("Entries"+(f" (×10^{power})" if power else ""),color=NAVY)
        a.set_xlabel(f"Interval from start ({axis[1]})", color=NAVY)
        g = group[0]
        page.text(x,pos+29,g["primary"]+" / "+g["secondary"],196,weight="bold")
        for j,row in enumerate(rows):
            for k,segment in enumerate(row):
                v = segment["count"]
                center = k + (j-.5)*.34 if len(rows)==2 else k
                if v is None:
                    a.plot(center,.08,transform=a.get_xaxis_transform(),color=GAP,marker="x",
                           ms=7,markeredgewidth=1.45)
                else:
                    a.bar(center,v/norm,width=.31,color="white" if j else NAVY,edgecolor=colors[j],
                          hatch="////" if j else None,lw=.85)
    return pos+height+73


## @brief Print native estimates individually, including distinct unavailable rows and local time bounds.
# @param page Layout.
# @param pos Top coordinate.
# @param rows Native rows on this page.
# @param lookup Geometry keyed by immutable pair digest.
# @param axis Time axis.
# @param panel Optional subfigure letter.
def local_table(page, pos, rows, lookup, axis, panel):
    page.rule(pos)
    disk = all(r["quantity"]=="plane_pc" and r["method"]=="conjkit.pc.disk" for r in rows)
    page.text(8,pos+13,panel+("Local encounter-plane probability" if disk else "Additional method results"),
              size=10.5,weight="bold")
    note = "Do not sum probabilities across visits." if disk else "Values refer to the listed scopes."
    page.text(507,pos+13,note,align="right",color=GRAY,size=9)
    headings=["Pair","Trajectory","Scope",f"Minimum bracket ({axis[1]})","Method","Local Pc" if disk else "Value"]
    xs = [8,64,139,191,320,507]
    for j,h in enumerate(headings):
        page.text(xs[j],pos+31,h,weight="bold",align="right" if j==5 else "left")
    page.rule(pos+39)
    for i,r in enumerate(rows):
        g = lookup[r["pair_digest"]]
        v = r["visit"]
        bracket = "—"
        if v is not None:
            event = g["visits"][v]
            bracket = "Unresolved" if event["minimum_lo_ns"] is None else "–".join(
                elapsed(event[k],axis) for k in ("minimum_lo_ns","minimum_hi_ns"))
        name = "Disk quadrature" if disk else r["method"].removeprefix("conjkit.")
        labels = [g["primary"]+" / "+g["secondary"],g["scenario"],
                  f"Visit {v+1}" if v is not None else "Window",bracket,
                  f"#{r['ordinal']}  {name}", estimate(r["value"])]
        for j,(label,lim) in enumerate(zip(labels,(51,69,48,125,108,77))):
            page.text(xs[j],pos+49+16*i,label,lim,align="right" if j==5 else "left",
                      color=GAP if j==5 and r["value"] is None else NAVY)


## @brief Allow paired bars only for a small grid of identically bounded source intervals.
# @param groups Pair groups.
# @param entries One count request indexed by duty.
# @param axis Clock and unit scale.
# @return True when interval labels and scenarios can be aligned without interpolation.
def aligned(groups, entries, axis):
    if not 1 <= len(groups) <= 2 or len(groups[0]) > 2:
        return False
    if len({tuple(g["scenario"] for g in group) for group in groups}) != 1:
        return False
    intervals = {tuple((s["begin_ns"],s["end_ns"]) for s in r.get("segments",[]))
                 for r in entries.values()}
    if len(intervals) != 1:
        return False
    bins = next(iter(intervals))
    return (0 < len(bins) <= 5 and
            all(len(elapsed(a,axis))+len(elapsed(b,axis)) <= 7 for a,b in bins))


## @brief Compose one comparative plate for short studies and paginate larger inventories.
# @param run Verified supplied ephemerides.
# @return Iterator over label and figure.
def figures(run):
    groups, _ = paired(run)
    model = run["manifest"]["resolved"]
    axis = scale_for(run["coverage"]["geometry"])
    duties = [g for group in groups for g in group]
    lookup = {g["pair_digest"]:g for g in duties}
    span = max(float(elapsed(g["end_ns"],axis)) for g in duties)
    counts, local = defaultdict(dict), []
    for row in run["rows"]:
        if row["quantity"] == "expected_inward_entries":
            counts[row["ordinal"]][row["pair_digest"]] = row
        else:
            local.append(row)
    if not counts:
        raise ValueError("campaign has no entry-count inventory")
    same_page = len(counts)==1 and len(duties)<=6 and len(local)<=8
    for ordinal, entries in sorted(counts.items()):
        bars = aligned(groups, entries, axis)
        for first in range(0,len(duties),10):
            chunk = duties[first:first+10]
            extra = local if same_page else []
            missing = [entries[g["pair_digest"]] for g in chunk
                       if entries[g["pair_digest"]]["value"] is None]
            gap = any(row["missing"] or not row.get("segments") for row in missing)
            jump = any(failed_transitions(row) for row in missing)
            uncertain = any(not v["confirmed"] for g in chunk for v in g["visits"])
            height = (81+21*len(chunk)+161*bars+(46+16*len(extra) if extra else 0)
                      + 17*gap + 16*jump + 16*uncertain + 12)
            page = Sheet(height)
            pos = timeline(page,chunk,entries,axis,span,model,ordinal if len(counts)>1 else None)
            if bars:
                pos = contributions(page,pos,groups,entries,axis)
            if extra:
                local_table(page,pos,extra,lookup,axis,"(c)  " if bars else "(b)  ")
                pos += 46 + 16*len(extra)
            if gap:
                codes = {r["status"] for r in missing}
                reason = ("Missing velocity covariance" if codes == {"missing_velocity_covariance"}
                          else "Missing covariance" if codes == {"missing_covariance"}
                          else "Incomplete support")
                page.text(8,pos+5,reason+"   /   Hatched strips under the visits mark missing support."+
                          ("   ×  No count." if bars else ""),color=GAP,weight="bold")
                pos += 17
            if jump:
                page.text(8,pos+5,"X   Unresolved transition. Valid intervals remain visible.",
                          color=GAP,weight="bold")
                pos += 16
            if uncertain:
                page.text(8,pos+5,"Dashed outlines indicate unconfirmed visits.",color=GRAY)
            yield "Visit windows, expected inward entries and local results", page.fig
    if not same_page:
        for first in range(0,len(local),22):
            chunk = local[first:first+22]
            page = Sheet(71+16*len(chunk))
            local_table(page,8,chunk,lookup,axis,"")
            page.text(8,page.height-10,"Start   "+clock(axis[0],model), color=GRAY)
            yield "Local results and additional method requests",page.fig
