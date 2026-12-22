## @file operator_comparison.py
# @brief Draw the complete workbook and correlated engine residuals at double-column width.
# @author Watson
"""Plot 212 workbook comparisons and three separate signed 3D count differences."""
import argparse
import csv
from dataclasses import dataclass
from math import ceil, floor, isfinite, log10
from pathlib import Path

## @brief Complete 141560e workbook observations.
ROWS = range(2, 55)
## @brief Reference stages in the frozen worksheet, independent of native adoption.
REFERENCE_STAGE = {i: 'plane' if i <= 25 else 'reduced' if i <= 51 else 'integrated' for i in ROWS}
## @brief Calculation names in figure order.
METHODS = ('plane', 'reduced', 'integrated', 'selected')
## @brief Separate correlated count comparisons.
CORRELATED = range(52, 55)
## @brief Fixed inclusive research cuts.
CUTS = (1.e-8, 1.e-7, 1.e-6, 1.e-4)
## @brief CSV fields in canonical order.
FIELDS = ('row', 'run', 'actual', 'reference', 'relative', 'tolerance', 'passed',
          'threshold_changes')


## @brief One numerical result and its independently checked comparison.
@dataclass(frozen=True)
class Observation:
    ## @brief Conjkit result.
    actual: float
    ## @brief External result.
    reference: float
    ## @brief Absolute workbook discrepancy or signed engine discrepancy.
    relative: float
    ## @brief Applicable numerical requirement.
    tolerance: float
    ## @brief Numerical agreement.
    passed: bool
    ## @brief Changed research decisions.
    changes: int
    ## @brief Absolute error normalized by tolerance, preserving exact zero.
    ratio: float


## @brief Verify scientific fields and flags before plotting.
# @param fields One CSV row.
# @return Checked case and observation.
def cell(fields):
    name, number = fields[1], int(fields[0])
    correlated = name == 'correlated'
    actual, reference, relative, limit = map(float, fields[2:6])
    # In the archived reference, rows 2 through 25 select the plane.
    plane = name == 'plane' or (name == 'selected' and REFERENCE_STAGE.get(number) == 'plane')
    if not (all(map(isfinite, (actual, reference, relative))) and actual >= 0 and reference > 0
            and (correlated or max(actual, reference) <= 1)
            and limit == (1.e-12 if plane else 1.e-3)):
        raise ValueError(f'invalid {name} inputs on row {number}')
    delta = (actual - reference) / reference
    passed = (abs(delta) <= limit if correlated else abs(actual - reference) <= limit * reference)
    changes = sum((actual >= cut) != (reference >= cut) for cut in CUTS)
    if (relative != (delta if correlated else abs(delta)) or not isfinite(relative / limit)
            or fields[6] != str(int(passed)) or fields[7] != ('' if correlated else str(changes))):
        raise ValueError(f'inconsistent {name} comparison on row {number}')
    observation = Observation(actual, reference, relative, limit, passed, changes, abs(relative) / limit)
    return (name, number), observation


## @brief Require complete row coverage regardless of file order.
# @param source Comparison CSV text stream.
# @return Observations keyed by method and workbook row.
def read(source):
    rows = csv.reader(source, strict=True)
    if tuple(next(rows, ())) != FIELDS:
        raise ValueError('unexpected comparison fields')
    result = {}
    for fields in rows:
        if len(fields) != len(FIELDS):
            raise ValueError('wrong comparison width')
        key, observation = cell(fields)
        if key in result:
            raise ValueError(f'duplicate comparison {key}')
        result[key] = observation
    keys = {(name, i) for name in METHODS for i in ROWS}
    keys.update(('correlated', i) for i in CORRELATED)
    if set(result) != keys:
        raise ValueError('missing or unexpected comparison rows')
    for i, stage in REFERENCE_STAGE.items():
        if result['selected', i].reference != result[stage, i].reference:
            raise ValueError(f'changed selected reference on row {i}')
    return result


## @brief Separate numerical accuracy, threshold changes and external count evidence.
# @param data Checked observations.
# @return Manuscript caption copy.
def caption(data):
    pieces = [
        '(a) Absolute relative error divided by the relative tolerance τ for 53 archived '
        'workbook cases. Unity is the acceptance limit. Each strip has its own vertical scale. '
        'Rows identify cases and do not represent time. Forced calculations include diagnostic '
        'evaluations outside their adoption criteria. Each case contributes one numerical '
        'comparison and four inclusive threshold tests at 1e−8, 1e−7, 1e−6 and 1e−4 per method.'
    ]
    for name, label in zip(METHODS, ('Plane', 'Reduced', 'Integrated', 'Automatic')):
        changed = [i for i in ROWS if data[name, i].changes]
        for i in changed:
            row = data[name, i]
            cuts = [f'1e−{-int(log10(cut))}' for cut in CUTS
                    if (row.actual >= cut) != (row.reference >= cut)]
            pieces.append(f'{label} decisions differ on row {i} at ' + ', '.join(cuts) + '.')
    selected = [data['selected', i] for i in ROWS]
    for limit, label in ((1.e-12, '1e−12'), (1.e-3, '1e−3')):
        group = [x for x in selected if x.tolerance == limit]
        pieces.append(f'At {label}, {sum(x.passed for x in group)} of {len(group)} automatic '
                      'values meet tolerance.')
    total = len(ROWS) * len(CUTS)
    pieces.append(f'Automatic threshold agreement is {total - sum(x.changes for x in selected)} '
                  f'of {total}. Threshold agreement alone does not establish numerical equivalence.')
    pieces.append('(b) Separate correlated 3D expected entry counts from Conjkit and CARA '
                  'under GNU Octave. Signed difference is 100 × (Conjkit − CARA) / CARA. '
                  'The shaded span represents the ±0.1% numerical tolerance. These model '
                  'comparisons carry no maneuver authorization.')
    return ' '.join(pieces) + '\n'


## @brief Physical page dimensions in points.
WIDTH, HEIGHT = 7.16 * 72, 424
## @brief Use distinct markers in addition to color.
INK, FAIL, RULE, MUTED = '#173550', '#b44914', '#c8d2d9', '#455b69'


## @brief Position an axis using the final dimensions in points.
# @param fig Matplotlib figure.
# @param left Horizontal offset.
# @param top Vertical offset from the top of the figure.
# @param width Axis width.
# @param height Axis height.
# @return Frameless axis.
def region(fig, left, top, width, height):
    ax = fig.add_axes([left / WIDTH, 1 - (top + height) / HEIGHT, width / WIDTH, height / HEIGHT])
    ax.spines[:].set_visible(False)
    ax.tick_params(which='both', length=0, pad=3)
    return ax


## @brief Position a text label at print size.
# @param fig Matplotlib figure.
# @param x Horizontal position in points.
# @param y Position from the top in points.
# @param value Label text.
# @param align Horizontal justification.
# @param size Font size in points.
# @param bold Heading flag.
# @param color Ink color.
def label(fig, x, y, value, align='left', size=9, bold=False, color=INK):
    fig.text(x / WIDTH, 1 - y / HEIGHT, value, va='center', ha=align, color=color,
             fontsize=size, weight='bold' if bold else 'normal')


## @brief Distinguish numerical failure by shape and color.
# @param ax Data axes.
# @param coordinates Triples of position, value and numerical acceptance.
def points(ax, coordinates):
    for passed, symbol, color, fill, area in [(True, 'o', INK, 'white', 13),
                                             (False, '^', FAIL, FAIL, 16)]:
        group = [(x, y) for x, y, good in coordinates if good == passed]
        if group:
            x, y = zip(*group)
            ax.scatter(x, y, marker=symbol, s=area, edgecolors=color, facecolors=fill,
                       linewidths=.8, zorder=4)


## @brief Scale tolerance multiples with a linear toe only when a case matches exactly.
# @param ax Method axes.
# @param values Tolerance multiples.
# @param low Lower exponent.
# @param high Upper exponent.
# @param step Exponent spacing.
def logarithmic(ax, values, low, high, step):
    positive = [log10(v) for v in values if v > 0]
    if positive:
        low, high = min(low, min(positive) - .4), max(high, max(positive) + .4)
    step = max(step, ceil((high - low) / 5))
    exponents = range(ceil(low / step) * step, floor(high / step) * step + 1, step)
    ticks = [10. ** i for i in exponents]
    labels = [rf'$10^{{{i}}}$' if i else '1' for i in exponents]
    if min(values) == 0:
        ax.set_yscale('symlog', linthresh=10. ** low, linscale=step)
        ax.set_ylim(-.35 * 10. ** low, 10. ** high)
        ticks.insert(0, 0)
        labels.insert(0, '0')
    else:
        ax.set_yscale('log')
        ax.set_ylim(10. ** low, 10. ** high)
    ax.set_yticks(ticks, labels)
    ax.minorticks_off()


## @brief Draw method profiles and separate counts of cases and threshold changes.
# @param fig Matplotlib figure.
# @param data Checked observations.
def workbook(fig, data):
    from matplotlib.lines import Line2D
    for offset in (26, 330, 364):
        fig.add_artist(Line2D([8 / WIDTH, 507 / WIDTH], [1 - offset / HEIGHT] * 2,
                              transform=fig.transFigure, color=RULE, lw=.55))
    left, width = 84, 340
    label(fig, 8, 10, '(a)   Archived workbook', size=10, bold=True)
    label(fig, 140, 10, 'Absolute relative error / τ')
    label(fig, 446, 8, 'Cases', 'center', 8.5, True)
    label(fig, 489, 8, 'Decision', 'center', 8.5, True)
    label(fig, 446, 18, 'passed', 'center', 8.5, True)
    label(fig, 489, 18, 'flips', 'center', 8.5, True)
    key = region(fig, 270, 4, 148, 12)
    key.set_axis_off()
    key.set(xlim=(0, 148), ylim=(0, 12))
    points(key, [(5, 6, True), (76, 6, False)])
    label(fig, 282, 10, 'Within limit', size=8.5)
    label(fig, 353, 10, 'Outside limit', size=8.5)
    specs = [
        ('Plane', 31, 51, (-1.5, 4.8, 2)),
        ('Reduced', 94, 62, (-5.9, 8.9, 4)),
        ('Integrated', 170, 45, None),
        ('Automatic', 243, 56, (-4.1, 3.3, 3))]
    for name, (method, top, height, scale) in zip(METHODS, specs):
        values = [data[name, i] for i in ROWS]
        center = top + height / 2
        ax = region(fig, left, top, width, height)
        ax.set_xlim(1.25, 54.75)
        ratios = [x.ratio for x in values]
        if scale:
            logarithmic(ax, ratios, *scale)
        else:
            ax.set_ylim(-.07, max(1, max(ratios)) * 1.1)
            ax.set_yticks([0, .5, 1], ['0', '0.5', '1'])
        ax.set_xticks([2, *range(6, 55, 4)])
        ax.tick_params(labelbottom=name == 'selected')
        ax.grid(axis='x', color=RULE, linewidth=.32, linestyle=':')
        for tick in ax.get_yticks():
            ax.axhline(tick, lw=.65 if tick == 1 else .35, color=MUTED if tick == 1 else RULE,
                       ls=(0, (4, 2.5)) if tick == 1 else '-', zorder=1)
        if name == 'selected':
            ax.axvline(25.5, color=MUTED, ls=(0, (2, 2)), lw=.65)
            for a, b, exponent in ((2, 25, -12), (26, 54, -3)):
                count = sum(data[name, i].passed for i in range(a, b + 1))
                label(fig, left + width * ((a + b)*.5 - 1.25)/53.5, top - 8,
                      rf'$\tau=10^{{{exponent}}}$     {count} of {b-a+1} passed', 'center')
        if name == 'reduced' and max(ratios) > 1.e5:
            row = ROWS[ratios.index(max(ratios))]
            peak = max(ratios)
            exponent = floor(log10(peak))
            direction = -1 if row > 28 else 1
            text = f'Row {row}   $' + rf'{peak / 10**exponent:.2f}\times10^{{{exponent}}}$'
            ax.annotate(text, xy=(row, peak), xytext=(direction*22, -8), textcoords='offset points',
                        ha='right' if direction < 0 else 'left', va='center', color=FAIL,
                        arrowprops=dict(arrowstyle='-', lw=.65, color=FAIL, shrinkA=2, shrinkB=4))
        points(ax, [(i, data[name, i].ratio, data[name, i].passed) for i in ROWS])
        label(fig, 8, center - 5, method, size=9.5, bold=True)
        tol = (r'$\tau=10^{-12}$' if name == 'plane' else
               'By stage' if name == 'selected' else r'$\tau=10^{-3}$')
        label(fig, 8, center + 7, tol, size=8.5, color=MUTED)
        label(fig, 446, center, f'{sum(x.passed for x in values)} / 53', 'center', 9.5, True)
        changed = sum(x.changes for x in values)
        label(fig, 489, center, f'{changed} / 212', 'center', 9.5, True, FAIL if changed else INK)
    label(fig, left + width/2, 322, 'Workbook row', 'center')


## @brief Print an expected count in scientific notation.
# @param value Native or external count.
# @return Math text with four decimal places in the mantissa.
def scientific(value):
    if value == 0:
        return '0'
    mantissa, exponent = f'{value:.4e}'.split('e')
    return '$' + mantissa + rf'\times10^{{{int(exponent)}}}$'


## @brief Separate signed engine differences and their tolerance zone from workbook results.
# @param fig Matplotlib figure.
# @param data Checked observations.
def correlated(fig, data):
    label(fig, 8, 339, '(b)   Correlated 3D expected entry counts', size=10, bold=True)
    label(fig, 507, 339, 'GNU Octave replay     ±0.1% tolerance', 'right', color=MUTED)
    label(fig, 8, 357, 'Row', size=8.5, bold=True)
    label(fig, 67, 357, 'Conjkit', 'center', 8.5, True)
    label(fig, 151, 357, 'CARA', 'center', 8.5, True)
    label(fig, 333, 357, 'Signed difference from CARA (%)', 'center', 8.5, True)
    label(fig, 507, 357, 'Residual', 'right', 8.5, True)
    top, height = 365, 41
    ax = region(fig, 205, top, 254, height)
    fractions = [100 * data['correlated', i].relative for i in CORRELATED]
    low, high = min(-.13, min(fractions)*1.2), max(.38, max(fractions)*1.2)
    ax.set(xlim=(low, high), ylim=(2.5, -.5), yticks=[])
    if (high - low) < .65:
        ax.set_xticks([-.1, 0., .1, .2, .3])
    ax.axvspan(-.1, .1, color='#e1e8ed', lw=0)
    ax.axvline(0, color=MUTED, lw=.58)
    for edge in (-.1, .1):
        ax.axvline(edge, color=MUTED, lw=.65, ls=(0, (4, 2.5)))
    for pos, number in enumerate(CORRELATED):
        record = data['correlated', number]
        y = top + (pos + .5) * height / 3
        label(fig, 8, y, str(number))
        label(fig, 67, y, scientific(record.actual), 'center')
        label(fig, 151, y, scientific(record.reference), 'center')
        color = INK if record.passed else FAIL
        label(fig, 507, y, f'{fractions[pos]:+.4f}%'.replace('-', '−'), 'right', 9, True, color)
        ax.plot([0, fractions[pos]], [pos, pos], lw=1.25, ls='-', color=color)
    points(ax, [(x, i, data['correlated', i+52].passed) for i, x in enumerate(fractions)])


## @brief Export the vector PDF, a 600 dpi raster companion and separate manuscript caption.
# @param data Complete validated observations.
# @param destination Output directory.
def draw(data, destination):
    import matplotlib.pyplot as plt
    import scienceplots  # noqa: F401  Imported to register the publication styles.
    destination.mkdir(parents=True, exist_ok=True)
    settings = {'font.family': 'STIXGeneral', 'font.size': 9, 'mathtext.fontset': 'stix',
                'pdf.fonttype': 42, 'text.color': INK, 'xtick.color': MUTED, 'ytick.color': MUTED,
                'xtick.labelsize': 8, 'ytick.labelsize': 8, 'savefig.bbox': None}
    with plt.style.context(['science', 'ieee', 'no-latex', settings]):
        fig = plt.figure(figsize=(WIDTH/72, HEIGHT/72))
        try:
            workbook(fig, data)
            correlated(fig, data)
            fig.savefig(destination / 'comparison.pdf', metadata={'Author': 'Watson'})
            fig.savefig(destination / 'comparison.png', dpi=600)
        finally:
            plt.close(fig)
    (destination / 'comparison-caption.txt').write_text(caption(data), encoding='utf-8')


## @brief Read and validate the fixed CSV before plotting any measurements.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True, type=Path, help='comparison.csv')
    parser.add_argument('--out', required=True, type=Path, help='publication output directory')
    args = parser.parse_args()
    try:
        with args.input.open(encoding='utf-8', newline='') as source:
            data = read(source)
    except (ValueError, OSError, csv.Error) as error:
        parser.error(str(error))
    draw(data, args.out)


if __name__ == '__main__':
    main()
