## @file plane_figure.py
# @brief Draw the supplied collision geometry and compare recorded binary64 plane estimates.
# @author Watson
"""Publication panels for an authenticated Conjkit encounter-plane study."""
import math
import struct

import numpy as np
import view


## @brief Colors retain separate disk and contour identities in grayscale.
INK, RUST = "#173550", "#b44914"
## @brief Disk estimators with the same geometric support.
DISK = {"conjkit.pc.disk": "Disk quadrature", "conjkit.pc.elrod": "Elrod",
        "conjkit.pc.principal_circle": "Principal circle", "conjkit.pc.foster.circle": "Foster circle"}
## @brief The other shapes and reported quantities never enter the binary64 comparison.
METHOD = {**DISK,
          "conjkit.pc.principal_square": "Principal square",
          "conjkit.pc.principal_equal_area_square": "Principal equal-area square",
          "conjkit.pc.foster.square": "Foster square",
          "conjkit.pc.foster.equal_area_square": "Foster equal-area square",
          "conjkit.sampling.disk": "Disk sample fraction",
          "conjkit.scaling.global_bound": "Disk scale bound"}


## @brief Rank a nonnegative binary64 value by its bit pattern, treating signed zero as zero.
# @param value Recorded dimensionless value.
# @return Integer representation index.
def rank(value):
    return int.from_bytes(struct.pack(">d", abs(value)), "big")


## @brief Show signed binary64 increments for comparable disk estimates only.
# @param row Recorded observation, possibly unavailable.
# @param model Supplied plane and resolved options.
# @return True for a computed disk probability with no requested variance floor.
def comparable(row, model):
    options = model["requests"][row["ordinal"]].get("options", {})
    return (row["method"] in DISK and row["quantity"] == "plane_pc"
            and row["status"] == "computed" and options.get("minimum_variance_m2", 0) == 0)


## @brief Map a unit circle into the supplied one-sigma covariance contour.
# @details This is a geometric transform. No distribution is integrated or remediated.
# @param model Supplied Cartesian mean, covariance and combined radius in SI units.
# @return Mean, radius, centered contour and decimal axis exponent.
def geometry(model):
    mean = np.asarray(model["mean_m"], dtype=float)
    cov = np.asarray(model["covariance_m2"], dtype=float)
    radius = float(model["radius_m"])
    if (not (math.isfinite(radius) and radius > 0) or mean.shape != (2,) or cov.shape != (2, 2)
            or not np.all(np.isfinite(mean)) or not np.all(np.isfinite(cov))
            or not np.array_equal(cov, cov.T)):
        raise ValueError("invalid encounter-plane geometry")
    try:
        transform = np.linalg.cholesky(cov)
    except np.linalg.LinAlgError as error:
        raise ValueError("expected positive definite plane covariance") from error
    angle = np.linspace(0, 2 * np.pi, 361)
    offsets = transform @ np.array([np.cos(angle), np.sin(angle)])
    extent = max(radius, np.abs(mean).max(), np.sqrt(cov.diagonal()).max())
    power = math.floor(math.log10(extent))
    exponent = power if power < -2 or power > 2 else 0
    scale = 10.**exponent
    return mean / scale, radius / scale, offsets / scale, exponent


## @brief Draw a physical disk at zero separation and concentric Mahalanobis contours about the mean.
# @param ax Equal-aspect encounter-plane axes.
# @param shape Geometry in the displayed length unit.
def plot_plane(ax, shape):
    mean, radius, offsets, exponent = shape
    unit = rf"$10^{{{exponent}}}$ m" if exponent else "m"
    ax.set_xlabel(f"Plane x ({unit})", parse_math=True)
    ax.set_ylabel(f"Plane y ({unit})", parse_math=True)
    ax.set_aspect("equal", adjustable="box")
    ax.add_patch(view.Circle((0, 0), radius, facecolor="#f8decb", edgecolor=RUST, lw=1.65))
    ax.axhline(0, color="#bdc7d1", lw=.45, zorder=0)
    ax.axvline(0, color="#bdc7d1", lw=.45, zorder=0)
    for level in (1, 2, 3):
        x, y = mean[:, None] + level * offsets
        ax.plot(x, y, lw=.9, ls=(0, (4, 2.2)), color=INK, gid=f"sigma-{level}")
    ax.plot(*mean, marker="+", ms=8, mew=1.2, color=INK, zorder=4)
    lo = np.minimum(-radius, mean + 3 * offsets.min(axis=1))
    hi = np.maximum(radius, mean + 3 * offsets.max(axis=1))
    bounds = (lo + hi)[:, None] / 2 + np.array([-.55, .55]) * max(hi - lo)
    ax.set_xlim(*bounds[0])
    ax.set_ylim(*bounds[1])
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(view.MaxNLocator(7, steps=[1, 2, 5, 10]))
        axis.set_major_formatter(lambda v, _: f"{v:g}".replace("-", "−"))


## @brief Use line and marker samples to key the original geometric inputs.
# @param ax Table and key axes with lengths in inches.
# @param model Supplied geometry in SI units.
# @param y Vertical position of the first key.
def key(ax, model, y):
    x, y_mean = model["mean_m"]
    (xx, xy), (_, yy) = model["covariance_m2"]
    ax.plot(.12, y, marker="+", ms=8, mew=1.2, color=INK)
    ax.text(.33, y, f"Mean position   ({x:.5g}, {y_mean:.5g}) m", va="center")
    ax.plot([.02, .22], [y-.225]*2, color=RUST, lw=1.65, ls="-")
    ax.text(.33, y-.225, f"Combined hard-body radius   {model['radius_m']:.5g} m", va="center")
    ax.plot([.02, .22], [y-.45]*2, lw=.9, ls=(0, (4, 2.2)), color=INK)
    ax.text(.33, y-.45, "Covariance contours at 1, 2 and 3σ", va="center")
    ax.text(.33, y-.65, rf"$(S_{{xx}}, S_{{xy}}, S_{{yy}})$   ({xx:.5g}, {xy:.5g}, {yy:.5g}) m²",
            va="center", parse_math=True, fontsize=8.6)


## @brief Format precision differences without evaluating a point probability.
# @param row Original request result.
# @param first First comparable disk estimate, if present.
# @param model Resolved options.
# @return Signed step count, a large-discrepancy flag or an em dash.
def difference(row, first, model):
    if first is None or not comparable(row, model):
        return "—"
    if row is first:
        return "Base"
    steps = rank(row["value"]) - rank(first["value"])
    if abs(steps) > 9999:
        return ">9999" if steps > 0 else "<−9999"
    return f"{steps:+d}".replace("-", "−") if steps else "0"


## @brief Print each saved result with a distinct value class and an explicit scope for differences.
# @param ax Table axes in inches.
# @param model Supplied inputs.
# @param rows One page of ordered observations.
# @param first First common disk calculation in the full request roster.
# @param y Top of comparison table in inches.
def comparison(ax, model, rows, first, y):
    disk = all(row["method"] in DISK for row in rows)
    headers = [(0., "Request", "left"), (3.15, "Disk probability" if disk else "Reported value", "right"),
               (3.91, "Δ (steps)", "right")]
    ax.hlines(y+.146, 0, 3.91, lw=.8, color=INK)
    for x, title, side in headers:
        ax.text(x, y, title, va="center", ha=side, weight="bold")
    y -= .116
    ax.hlines(y, 0, 3.91, lw=.45, color=INK)
    for row in rows:
        name = METHOD.get(row["method"], row["method"])
        if row["method"] not in METHOD and len(name) > 18:
            name = name[:17]+"…"
        note = "" if row["required"] else "*"
        y -= .137
        ax.text(0, y, f"{row['ordinal']}    {name}{note}", va="center", size=8.6)
        value = row["value"]
        literal = repr(float(value)) if value is not None else row["status"].replace("_", " ")
        ax.text(3.15, y, literal, ha="right", va="center", size=8.6, color=RUST if value is None else INK)
        delta = difference(row, first, model)
        ax.text(3.91, y, delta, ha="right", va="center", weight="bold",
                color=RUST if delta not in ("Base", "0", "—") else INK)
        if row.get("limits"):
            y -= .182
            lower, upper = row["limits"]
            ax.text(.16, y, f"Reported limits   [{lower:.8g}, {upper:.8g}]", va="center", size=8.1)
        y -= .137
    ax.hlines(y, 0, 3.91, lw=.8, color=INK)
    if first is not None:
        ax.text(0, y-.183, f"Δ counts binary64 steps from request {first['ordinal']} for comparable disks.",
                va="center", size=8.3)
    if any(not row["required"] for row in rows):
        ax.text(0, y-.365, "* Optional request", va="center", size=8.3)


## @brief Produce figure pages from a verified encounter-plane study in native ordinal order.
# @param run Result of saved_study.load.
# @return Iterator of title and Figure pairs.
def figures(run):
    model = run["manifest"]["resolved"]
    shape = geometry(model)
    ordered = sorted(run["rows"], key=lambda row: row["ordinal"])
    first = next((row for row in ordered if comparable(row, model)), None)
    for start in range(0, len(ordered), 7):
        rows = ordered[start:start+7]
        extra = .182 * sum(bool(r.get("limits")) for r in rows)
        height = 2.86 + .274 * max(0, len(rows)-3) + extra
        with view.mpl.rc_context({"font.serif": ["STIXGeneral"], "font.family": "STIXGeneral",
                                  "font.size": 9., "text.color": INK, "text.parse_math": False,
                                  "mathtext.fontset": "stix", "pdf.fonttype": 42}):
            fig = view.plt.figure(figsize=(7.16, height))
            ax = fig.add_axes([.64/7.16, .40/height, 2.10/7.16, 1-.76/height])
            plot_plane(ax, shape)
            panel = fig.add_axes([3.11/7.16, 0, 3.91/7.16, 1.])
            panel.set_axis_off()
            panel.set(xlim=(0., 3.91), ylim=(0., height))
            fig.text(.08/7.16, 1-.175/height, "(a) Encounter-plane geometry", weight="bold", size=10)
            subtitle = "Recorded estimates" if run["coverage"]["complete"] else "Incomplete results"
            panel.text(0, height-.175, "(b) "+subtitle, weight="bold", size=10)
            key(panel, model, height-.39)
            comparison(panel, model, rows, first, height-1.35)
        yield "Encounter-plane geometry and recorded estimates", fig
