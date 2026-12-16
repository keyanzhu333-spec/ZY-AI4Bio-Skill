from .theme import *
from matplotlib.patches import Circle
from matplotlib.ticker import MaxNLocator, FuncFormatter


def _text(value):
    return ' '.join(str(value).split()) if value is not None else ''


def _number(value):
    try:
        result = float(value)
    except (TypeError, ValueError, OverflowError):
        return None
    return result if math.isfinite(result) else None


def _fmt(value):
    return f'{float(value):.12g}'


def _pct(value, total):
    if total <= 0:
        return '—'
    p = 100.0 * value / total
    if 0 < p < 0.1:
        return '<0.1%'
    if 99.9 < p < 100:
        return '>99.9%'
    return f'{p:.1f}%'


def _probability(value):
    if 0 < value < 0.0001:
        return f'{value:.2e}'
    if 0.99995 <= value < 1:
        return f'{value:.8g}'
    return f'{value:.4f}'


def _fit_text(ax, x, y, message, size, width, bold=False, **kwargs):
    message = _text(message)
    if not message:
        return None
    return ax.text(
        x, y, message,
        fontsize=labelsize(message, size, max(0.05, width), bold),
        fontweight='bold' if bold else 'normal',
        **kwargs
    )


def _fig_text(fig, x, y, message, size, width, bold=False, **kwargs):
    message = _text(message)
    if not message:
        return None
    return fig.text(
        x, y, message,
        fontsize=labelsize(message, size, max(0.05, width), bold),
        fontweight='bold' if bold else 'normal',
        **kwargs
    )


def _disk_intersection(r1, r2, distance):
    if distance >= r1 + r2:
        return 0.0
    if distance <= abs(r1 - r2):
        return math.pi * min(r1, r2) ** 2

    x1 = (distance ** 2 + r1 ** 2 - r2 ** 2) / (2 * distance)
    x2 = distance - x1

    def segment(radius, x):
        ratio = max(-1.0, min(1.0, x / radius))
        angle = math.acos(ratio)
        if angle < 1e-3:
            return radius ** 2 * (
                2 * angle ** 3 / 3
                - 2 * angle ** 5 / 15
                + 4 * angle ** 7 / 315
            )
        return radius ** 2 * (
            angle - math.sin(angle) * math.cos(angle)
        )

    return segment(r1, x1) + segment(r2, x2)


def _disk_distance(r1, r2, target_area):
    if target_area <= 0:
        return r1 + r2 + 0.26
    if target_area >= math.pi * min(r1, r2) ** 2:
        return abs(r1 - r2) * 0.66

    low, high = abs(r1 - r2), r1 + r2
    for _ in range(90):
        distance = (low + high) / 2
        area = _disk_intersection(r1, r2, distance)
        if area > target_area:
            low = distance
        else:
            high = distance
    return (low + high) / 2


def venn(ctx):
    code = '02'
    stem = 'Fig02_Venn'
    title = f'Shared targets of {_text(ctx.drug)} and {_text(ctx.disease)}'
    counts = getattr(ctx, 'counts', None) or {}

    values = [_number(counts.get(k)) for k in ('drug', 'disease', 'common')]
    if any(v is None or v < 0 or not v.is_integer() for v in values):
        return ctx.empty(
            code, stem, title,
            'Valid drug, disease and shared gene counts are unavailable.'
        )

    drug, disease, common = map(int, values)
    if common > min(drug, disease):
        return ctx.empty(
            code, stem, title,
            'The shared gene count exceeds one of the input set sizes.'
        )

    union = disease + drug - common
    if union == 0:
        return ctx.empty(
            code, stem, title,
            'Both input gene sets are empty after filtering.'
        )

    stp_gt = _number(ctx.cfg.get('stp_gt'))
    disease_gt = _number(ctx.cfg.get('disease_gt'))
    filters = []
    if disease_gt is not None:
        filters.append(f'GeneCards relevance score > {_fmt(disease_gt)}')
    if stp_gt is not None:
        filters.append(
            f'SwissTargetPrediction probability > {_fmt(stp_gt)}'
        )
    subtitle = '    ·    '.join(filters) or 'Unique genes in the two input sets'

    fig = frame(code, title, subtitle, w=12, h=8)
    ax = fig.add_axes([0.025, 0.085, 0.95, 0.755])
    ax.set(xlim=(-5.7, 5.7), ylim=(-2.82, 3.22), aspect='equal')
    ax.axis('off')

    left, right, overlap = '#586DB5', '#F2CA58', '#20566C'
    left_ink, right_ink = '#425599', '#896313'
    disease_only = disease - common
    drug_only = drug - common

    r1 = 2.40 * math.sqrt(disease / max(disease, drug))
    r2 = 2.40 * math.sqrt(drug / max(disease, drug))
    target_area = math.pi * 2.40 ** 2 * common / max(disease, drug)

    if disease and drug:
        distance = _disk_distance(r1, r2, target_area)
        lx, rx = 0.0, distance
        center = (min(lx - r1, rx - r2) + max(lx + r1, rx + r2)) / 2
        lx -= center
        rx -= center
    else:
        distance = 0.0
        lx = rx = 0.0

    cy = -0.23
    overlap_left = max(lx - r1, rx - r2)
    overlap_right = min(lx + r1, rx + r2)
    overlap_width = max(0.0, overlap_right - overlap_left)
    mid = (overlap_left + overlap_right) / 2

    left_interval = (lx - r1, min(lx + r1, rx - r2))
    right_interval = (max(rx - r2, lx + r1), rx + r2)

    if not drug:
        left_interval = (lx - r1, lx + r1)
    if not disease:
        right_interval = (rx - r2, rx + r2)

    disease_label = f'{_text(ctx.disease)} only'
    drug_label = f'{_text(ctx.short) or _text(ctx.drug)} only'

    def fits_region(interval, radius, count, label):
        width = interval[1] - interval[0]
        if count == 0:
            return False
        if radius < 0.93 or width < 1.25:
            return False
        return (
            labelsize(label, 12, width - 0.22, True) >= 9
            and labelsize(f'{count:,}', 32, width - 0.22, True) >= 18
        )

    internal = (
        disease > 0
        and drug > 0
        and common > 0
        and common < min(disease, drug)
        and fits_region(left_interval, r1, disease_only, disease_label)
        and fits_region(right_interval, r2, drug_only, drug_label)
        and overlap_width >= 0.34
        and labelsize(f'{common:,}', 17, overlap_width - 0.08, True) >= 11
    )

    if not internal:
        scale = 0.78
        cy = 0.23
        lx *= scale
        rx *= scale
        r1 *= scale
        r2 *= scale
        mid *= scale

    c1 = None
    if disease:
        c1 = Circle(
            (lx, cy), r1, facecolor=left, edgecolor='none', zorder=1
        )
        ax.add_patch(c1)

    if drug:
        ax.add_patch(Circle(
            (rx, cy), r2, facecolor=right, edgecolor='none', zorder=2
        ))

    if common and c1 is not None:
        lens = Circle(
            (rx, cy), r2, facecolor=overlap, edgecolor='none', zorder=3
        )
        ax.add_patch(lens)
        lens.set_clip_path(c1)

    for x, radius in ((lx, r1), (rx, r2)):
        if radius > 0:
            ax.add_patch(Circle(
                (x, cy), radius, fill=False, edgecolor='white',
                lw=min(2.2, radius * 24), zorder=4
            ))

    for x, label, total, color, swatch in [
        (-2.77, _text(ctx.disease), disease, left_ink, left),
        (2.77, _text(ctx.drug), drug, right_ink, right)
    ]:
        extent=min(4.55, .10*13/labelsize(label,13,.10,True))
        ax.add_patch(Circle(
            (x - extent/2 - .18, 2.93), 0.085,
            facecolor=swatch, edgecolor='none', zorder=5
        ))
        _fit_text(
            ax, x, 2.93, label, 13, 4.55, True,
            ha='center', va='center', color=color, zorder=6
        )
        ax.text(
            x, 2.59, f'n = {total:,}', ha='center', va='center',
            fontsize=12, color=MUTED, zorder=6
        )

    if internal:
        for interval, n, label, color in [
            (left_interval, disease_only, disease_label, 'white'),
            (right_interval, drug_only, drug_label, INK)
        ]:
            x = sum(interval) / 2
            width = interval[1] - interval[0] - 0.22
            _fit_text(
                ax, x, cy + 0.55, label, 12, width, True,
                ha='center', va='center', color=color, zorder=6
            )
            _fit_text(
                ax, x, cy, f'{n:,}', 32, width, True,
                ha='center', va='center', color=color, zorder=6
            )
            _fit_text(
                ax, x, cy - 0.52, _pct(n, union), 13, width,
                ha='center', va='center', color=color, zorder=6
            )

        _fit_text(
            ax, mid, cy, f'{common:,}', 17, overlap_width - 0.08, True,
            color='white', ha='center', va='center', zorder=7
        )

        direction = 1 if mid >= 0 else -1
        annotation = f'Shared genes  ·  {_pct(common, union)}'
        ax.annotate(
            annotation,
            xy=(mid, cy - 0.28),
            xytext=(mid + direction * 0.48, -2.60),
            ha='left' if direction > 0 else 'right',
            va='center',
            fontsize=labelsize(annotation, 12.5, 5.04-abs(mid), True),
            color=overlap, fontweight='bold', zorder=8,
            bbox=dict(facecolor='white', edgecolor='none', pad=2.0),
            arrowprops=dict(
                arrowstyle='-', color=overlap,
                connectionstyle='angle,angleA=180,angleB=90',
                lw=1.3
            )
        )
        footnote = (
            f'Areas are proportional to gene counts. Percentages use '
            f'the union of {union:,} genes as the denominator.'
        )
    else:
        for x, label, count, color in [
            (-3.65, disease_label, disease_only, left_ink),
            (0.0, 'Shared genes', common, overlap),
            (3.65, drug_label, drug_only, right_ink)
        ]:
            _fit_text(
                ax, x, -1.91, label, 12, 3.35, True,
                ha='center', va='center', color=color, zorder=7
            )
            _fit_text(
                ax, x, -2.29, f'{count:,}', 23, 3.32, True,
                ha='center', va='center', color=color, zorder=7
            )
            ax.text(
                x, -2.66, _pct(count, union), fontsize=11.5,
                ha='center', va='center', color=MUTED, zorder=7
            )

        if not disease or not drug:
            note = 'The empty set has zero area.'
        elif common == 0:
            note = 'The sets are disjoint.'
        elif common == disease == drug:
            note = 'The two sets coincide.'
        elif common == min(disease, drug):
            note = 'The smaller set is entirely contained in the larger set.'
        else:
            note = 'External labels identify narrow or small regions.'

        footnote = (
            f'Areas are proportional to gene counts. {note} '
            f'Percentages use the union of {union:,} genes.'
        )

    finish(fig, stem, footnote)


def _degree_ticks(maximum):
    if maximum <= 10:
        return np.arange(0, maximum + 1, dtype=int)
    locator = MaxNLocator(nbins=7, integer=True, steps=[1, 2, 2.5, 5, 10])
    ticks = locator.tick_values(0, maximum)
    return ticks[(ticks >= 0) & (ticks <= maximum)]


def _centrality_ticks(maximum):
    if maximum <= 0:
        return np.linspace(0, 1, 6), 1.0

    raw_step = maximum / 4
    exponent = 10 ** math.floor(math.log10(raw_step))
    step = next(
        m * exponent for m in (1, 1.5, 2, 2.5, 4, 5, 8, 10)
        if m * exponent >= raw_step
    )
    count = max(1, int(math.ceil(maximum / step - 1e-12)))
    upper = count * step
    ticks = np.arange(count + 1, dtype=float) * step
    return ticks, upper


def _centrality_label(value):
    if 0 < abs(value) < 0.0001:
        return f'{value:.2e}'
    return f'{value:.4f}'


def hubs(ctx):
    code = '04'
    stem = 'Fig04_Hubs'
    title = 'Network centrality'
    source = getattr(ctx, 'nodes', None) or []

    if not source:
        return ctx.empty(
            code, stem, title,
            'No protein association network topology records are available.'
        )

    records = {}
    invalid = 0
    for row in source:
        symbol = _text(row.get('symbol'))
        degree = _number(row.get('degree'))
        betweenness = _number(row.get('betweenness'))
        if (
            not symbol
            or degree is None
            or degree < 0
            or not degree.is_integer()
            or betweenness is None
            or betweenness < 0
            or betweenness > 1 + 1e-12
        ):
            invalid += 1
            continue

        value = (int(degree), min(1.0, betweenness))
        if symbol in records and records[symbol] != value:
            return ctx.empty(
                code, stem, title,
                'Conflicting topology values were found for the same gene.'
            )
        records[symbol] = value

    if not records:
        return ctx.empty(
            code, stem, title,
            'No valid degree and normalized betweenness values are available.'
        )

    ranked = sorted(
        ((symbol, degree, bet) for symbol, (degree, bet) in records.items()),
        key=lambda item: (-item[1], -item[2], item[0])
    )
    total = len(ranked)
    limit = min(25, total)
    rows = ranked[:limit]
    names = [row[0] for row in rows]
    degrees = np.asarray([row[1] for row in rows], dtype=int)
    bet = np.asarray([row[2] for row in rows], dtype=float)
    y = np.arange(limit)

    subtitle = (
        f'{_text(ctx.drug)}  ·  {_text(ctx.disease)}    |    '
        f'Showing ranks 1–{limit} of {total:,} genes    ·    '
        'Degree first, normalized betweenness second'
    )

    w = 13.5
    h = max(5.0, min(14.2, 3.05 + 0.425 * limit))
    fig = frame(code, title, subtitle, w=w, h=h)

    left_margin = 1.82
    gap = 0.88
    right_margin = 0.68
    panel_width = (w - left_margin - gap - right_margin) / 2
    bottom = 1.16
    top = 1.82
    available = h - top - bottom
    plot_height = min(available, max(0.80, limit * 0.55))
    plot_bottom = bottom + (available - plot_height) / 2

    a = fig.add_axes([
        left_margin / w, plot_bottom / h,
        panel_width / w, plot_height / h
    ])
    b = fig.add_axes([
        (left_margin + panel_width + gap) / w, plot_bottom / h,
        panel_width / w, plot_height / h
    ])

    dmax = max(1, int(degrees.max()))
    b_ticks, bmax = _centrality_ticks(float(bet.max()))

    for ax, heading in [(a, 'Degree'), (b, 'Normalized betweenness')]:
        ax.set_title(
            heading, loc='left', fontsize=13,
            fontweight='bold', color=INK, pad=15
        )
        ax.set_ylim(limit - 0.45, -0.55)
        ax.set_yticks(y)
        ax.set_axisbelow(True)
        ax.grid(axis='x', color=GRID, linewidth=0.8)
        ax.tick_params(
            axis='both', length=0, labelsize=11,
            colors=MUTED, pad=8
        )
        for spine in ax.spines.values():
            spine.set_visible(False)
        for i in range(1, limit, 2):
            ax.axhspan(
                i - 0.5, i + 0.5,
                color='#F5F8FA', zorder=-2, lw=0
            )

    a.set_yticklabels(names, fontsize=11.5, fontweight='bold', color=INK)
    for label, name in zip(a.get_yticklabels(), names):
        label.set_fontsize(labelsize(name, 11.5, left_margin - 0.40, True))
    b.tick_params(labelleft=False)

    degree_width = max(
        0.54,
        max(len(str(int(d))) for d in degrees) * 0.105 + 0.22
    )
    degree_fraction = min(0.38, degree_width / panel_width)
    a.set_xlim(0, dmax / (1 - degree_fraction))
    a.set_xticks(_degree_ticks(dmax))
    a.xaxis.set_major_formatter(
        FuncFormatter(lambda x, pos: f'{int(round(x)):,}')
    )
    a.barh(
        y, degrees, height=0.55,
        color=[degree_color(int(d), maximum=dmax) for d in degrees],
        edgecolor='none', zorder=3
    )

    b.set_xlim(-0.022 * bmax, 1.24 * bmax)
    b.set_xticks(b_ticks)
    if bmax < 0.001:
        b.xaxis.set_major_formatter(
            FuncFormatter(lambda x, pos: '0' if x == 0 else f'{x:.1e}')
        )
    else:
        step = b_ticks[1] - b_ticks[0] if len(b_ticks) > 1 else bmax
        decimals = min(6, max(2, int(math.ceil(-math.log10(step))) + 1))
        b.xaxis.set_major_formatter(
            FuncFormatter(lambda x, pos: f'{x:.{decimals}f}')
        )

    b.hlines(y, 0, bet, color='#9ABDBF', linewidth=2.3, zorder=2)
    b.scatter(
        bet, y, s=82, color=TEAL,
        edgecolors='white', linewidths=1.1, zorder=4
    )

    for i, (d, v) in enumerate(zip(degrees, bet)):
        a.annotate(
            f'{int(d):,}', (d, i), xytext=(7, 0),
            textcoords='offset points', ha='left', va='center',
            fontsize=11.5, color=INK, fontweight='bold',
            annotation_clip=False
        )
        value_label = _centrality_label(v)
        b.annotate(
            value_label, (v, i), xytext=(9, 0),
            textcoords='offset points', ha='left', va='center',
            fontsize=labelsize(value_label, 11, 0.81),
            color=INK, annotation_clip=False
        )

    footnote = (
        'Degree counts direct neighbors in the undirected network. '
        'Betweenness is normalized. '
    )
    if total > limit:
        footnote += f'Top {limit} of {total:,} valid genes shown.'
    else:
        footnote += f'All {total:,} valid genes shown.'
    if invalid:
        footnote += f' {invalid:,} invalid records excluded.'
    if int(degrees.max()) == 0:
        footnote += ' All displayed genes are isolated.'

    finish(fig, stem, footnote)


def _prediction_pairs(ctx):
    genes = {_text(g) for g in (getattr(ctx, 'genes', None) or [])}
    genes.discard('')
    pairs = {}
    invalid = 0
    outside = 0

    for row in (getattr(ctx, 'traces', None) or []):
        compound = _text(row.get('compound'))
        symbol = _text(row.get('symbol'))
        probability = _number(row.get('probability'))
        complex_value = _number(row.get('complex'))

        if (
            not compound or not symbol
            or probability is None or not 0 <= probability <= 1
            or complex_value not in (0.0, 1.0)
        ):
            invalid += 1
            continue

        if genes and symbol not in genes:
            outside += 1
            continue

        key = (compound, symbol)
        if key not in pairs:
            pairs[key] = {
                'compound': compound,
                'symbol': symbol,
                'probability': probability,
                'complex': bool(complex_value),
                'max_complex': bool(complex_value),
                'max_direct': not bool(complex_value),
            }
            continue

        previous = pairs[key]
        previous['complex'] = previous['complex'] or bool(complex_value)
        if probability > previous['probability']:
            previous['probability'] = probability
            previous['max_complex'] = bool(complex_value)
            previous['max_direct'] = not bool(complex_value)
        elif probability == previous['probability']:
            previous['max_complex'] |= bool(complex_value)
            previous['max_direct'] |= not bool(complex_value)

    rows = sorted(
        pairs.values(),
        key=lambda row: (
            -row['probability'], row['symbol'], row['compound']
        )
    )
    return rows, invalid, outside


def _prediction_color(row, threshold):
    if row['complex']:
        return PURPLE
    if row['probability'] > threshold:
        return '#AD4F2B'
    return BLUE


def _prediction_footnote(rows, invalid, outside):
    parts = ['Maximum probability per compound–gene pair.']
    if any(row['complex'] for row in rows):
        parts.append('* Includes a complex prediction.')
    parts.append('Scores do not measure binding affinity.')
    if invalid:
        parts.append(f'{invalid:,} invalid rows excluded.')
    if outside:
        parts.append(f'{outside:,} non-shared rows excluded.')
    return ' '.join(parts)


def _star_points(n):
    if n == 1:
        return [(3.70, 0.0)]

    right_count = (n + 1) // 2
    left_count = n // 2
    points = []

    for side, count in ((1, right_count), (-1, left_count)):
        if count == 1:
            ys = [0.0]
        else:
            extent = min(2.92, 0.69 * (count - 1))
            ys = np.linspace(extent, -extent, count)
        if side < 0:
            ys = list(reversed(ys))

        for y in ys:
            x = 4.15 * math.sqrt(max(0.0, 1 - (y / 3.18) ** 2))
            points.append((side * x, float(y)))

    return points


def _compound_star(ctx, rows, threshold, invalid, outside):
    n = len(rows)
    above = sum(row['probability'] > threshold for row in rows)
    title = f'{_text(ctx.drug)} target predictions'
    subtitle = (
        f'{_text(ctx.disease)}    ·    '
        f'All {n:,} shared targets shown    ·    '
        f'{above:,} with SwissTargetPrediction probability > {_fmt(threshold)}'
    )
    fig = frame('07', title, subtitle, w=13, h=9)
    ax = fig.add_axes([0.025, 0.085, 0.95, 0.775])
    ax.set(
        xlim=(-6.175, 6.175), ylim=(-3.4875, 3.4875),
        aspect='equal'
    )
    ax.axis('off')

    points = _star_points(n)
    if n == 1:
        center_x = -1.30
    else:
        center_x = 0.0

    for x, y in points:
        ax.plot(
            [center_x, x], [0, y], color='#B4CBD6', lw=1.55,
            solid_capstyle='round', zorder=1
        )

    ax.add_patch(Circle(
        (center_x, 0), 0.94,
        facecolor='#E4F1F0', edgecolor='none', zorder=2
    ))
    ax.add_patch(Circle(
        (center_x, 0), 0.83,
        facecolor=TEAL, edgecolor='white', lw=1.5, zorder=3
    ))

    center_label = _text(ctx.short) or rows[0]['compound']
    _fit_text(
        ax, center_x, 0.12, center_label, 20, 1.43, True,
        ha='center', va='center', color='white', zorder=4
    )
    _fit_text(
        ax, center_x, -0.22,
        f'{n} target' if n == 1 else f'{n} targets',
        11, 1.33, ha='center', va='center', color='white', zorder=4
    )

    for row, (x, y) in zip(rows, points):
        symbol = row['symbol']
        prob = row['probability']
        color = _prediction_color(row, threshold)
        side = 1 if x > 0 else -1
        align = 'left' if side == 1 else 'right'

        ax.add_patch(Circle(
            (x, y), 0.215 if prob > threshold else 0.155,
            facecolor=color, edgecolor='white', lw=1.4, zorder=5
        ))

        tx = x + side * 0.30
        width = max(0.25, 6.02 - abs(tx))
        _fit_text(
            ax, tx, y + 0.125,
            symbol + ('*' if row['complex'] else ''),
            12.5, width, True, ha=align, va='center',
            color=color, zorder=6
        )
        _fit_text(
            ax, tx, y - 0.135,
            _probability(prob), 11.5, width,
            ha=align, va='center', color=MUTED, zorder=6
        )

    finish(
        fig, 'Fig07_CompoundTargets',
        _prediction_footnote(rows, invalid, outside)
    )


def _compound_bars(ctx, rows, threshold, invalid, outside):
    total = len(rows)
    compounds = {row['compound'] for row in rows}
    genes = {row['symbol'] for row in rows}
    limit = min(total, 25)
    selected = rows[:limit]
    shown_compounds = {row['compound'] for row in selected}
    shown_genes = {row['symbol'] for row in selected}

    title = 'Compound–target predictions'
    subtitle = (
        f'{_text(ctx.disease)}    ·    '
        f'Highest-probability pairs: {limit:,} of {total:,}    ·    '
        f'Compounds: {len(shown_compounds):,} of {len(compounds):,}    ·    '
        f'Genes: {len(shown_genes):,} of {len(genes):,}'
    )

    w = 14
    h = max(5.5, 3.34 + 0.425 * limit)
    fig = frame('07', title, subtitle, w=w, h=h)

    left = 0.61
    compound_width = 2.46
    gene_width = 1.92
    plot_left = left + compound_width + gene_width + 0.24
    plot_right = w - 0.68
    plot_width = plot_right - plot_left
    top = 2.02
    bottom = 1.22
    available = h - top - bottom
    plot_height = min(available, max(0.85, limit * 0.56))
    plot_bottom = bottom + (available - plot_height) / 2

    ax = fig.add_axes([
        plot_left / w, plot_bottom / h,
        plot_width / w, plot_height / h
    ])

    y = np.arange(limit)
    values = np.array([row['probability'] for row in selected], dtype=float)
    observed_max = float(values.max())
    if observed_max > 0:
        ticks, upper = _centrality_ticks(observed_max)
        upper = min(1.0, upper)
        ticks = ticks[ticks <= upper + 1e-12]
    else:
        upper = 1.0
        ticks = np.linspace(0, 1, 6)

    if observed_max > 0 and threshold <= observed_max:
        upper = max(upper, threshold)

    ax.set_ylim(limit - 0.45, -0.55)
    ax.set_xlim(0, upper * 1.145)
    ax.set_xticks(ticks)
    ax.set_yticks([])
    ax.grid(axis='x', color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(axis='x', length=0, labelsize=11, colors=MUTED, pad=8)
    for spine in ax.spines.values():
        spine.set_visible(False)

    if upper < 0.001:
        ax.xaxis.set_major_formatter(
            FuncFormatter(lambda x, pos: '0' if x == 0 else f'{x:.1e}')
        )
    else:
        ax.xaxis.set_major_formatter(
            FuncFormatter(lambda x, pos: f'{x:.6g}')
        )

    header_y = (plot_bottom + plot_height + 0.27) / h
    _fig_text(
        fig, left / w, header_y, 'Compound ID', 13,
        compound_width - 0.12, True,
        ha='left', va='center', color=INK
    )
    _fig_text(
        fig, (left + compound_width) / w, header_y, 'Shared gene', 13,
        gene_width - 0.12, True,
        ha='left', va='center', color=INK
    )
    _fig_text(
        fig, plot_left / w, header_y,
        'SwissTargetPrediction probability', 13, plot_width - 0.1, True,
        ha='left', va='center', color=INK
    )

    guide = (
        f'Highlight threshold > {_fmt(threshold)}    ·    '
        f'{sum(row["probability"] > threshold for row in selected):,} '
        f'of {limit:,} displayed pairs above threshold'
    )
    _fig_text(
        fig, left / w, (h - 1.31) / h, guide, 11.2, w - 1.25,
        ha='left', va='center', color=MUTED
    )

    for i in range(1, limit, 2):
        ax.axhspan(
            i - 0.5, i + 0.5,
            color='#F5F8FA', zorder=-2, lw=0
        )
        top_y = (limit - 0.45 - (i - 0.5)) / (limit + 0.10)
        low_y = (limit - 0.45 - (i + 0.5)) / (limit + 0.10)
        fig.add_artist(Rectangle(
            (left / w, (plot_bottom + low_y * plot_height) / h),
            (plot_left - left) / w,
            (top_y - low_y) * plot_height / h,
            transform=fig.transFigure,
            facecolor='#F5F8FA', edgecolor='none', zorder=-1
        ))

    colors = [_prediction_color(row, threshold) for row in selected]
    ax.barh(
        y, values, height=0.50, color=colors,
        edgecolor='none', zorder=3
    )
    ax.scatter(
        values, y, s=48, color=colors,
        edgecolors='white', linewidths=0.9, zorder=4,
        clip_on=False
    )

    if 0 < threshold <= upper:
        ax.axvline(
            threshold, color=CORAL, lw=1.25, linestyle=(0, (4, 3)),
            zorder=2
        )

    for i, row in enumerate(selected):
        relative_y = (limit - 0.45 - i) / (limit + 0.10)
        fy = (plot_bottom + relative_y * plot_height) / h
        gene = row['symbol'] + ('*' if row['complex'] else '')

        _fig_text(
            fig, left / w, fy, row['compound'], 11.5,
            compound_width - 0.19, True,
            ha='left', va='center', color=INK
        )
        _fig_text(
            fig, (left + compound_width) / w, fy, gene, 11.5,
            gene_width - 0.11, True,
            ha='left', va='center', color=colors[i]
        )
        value_label = _probability(row['probability'])
        ax.annotate(
            value_label, (row['probability'], i),
            xytext=(8, 0), textcoords='offset points',
            ha='left', va='center',
            fontsize=labelsize(value_label, 11, 0.85),
            color=INK, annotation_clip=False, zorder=5
        )

    footnote = _prediction_footnote(selected, invalid, outside)
    if limit < total:
        footnote += f' {total - limit:,} lower-ranked pairs omitted.'

    finish(fig, 'Fig07_CompoundTargets', footnote)


def compound_targets(ctx):
    code = '07'
    stem = 'Fig07_CompoundTargets'
    title = f'{_text(ctx.drug)} target predictions'
    traces = getattr(ctx, 'traces', None) or []

    if not traces:
        return ctx.empty(
            code, stem, title,
            'No shared compound–gene prediction records are available.'
        )

    threshold = _number(ctx.cfg.get('highlight_gt'))
    if threshold is None:
        return ctx.empty(
            code, stem, title,
            'The probability highlight threshold is unavailable or invalid.'
        )

    genes = getattr(ctx, 'genes', None)
    if genes is not None and not any(_text(g) for g in genes):
        return ctx.empty(
            code, stem, title,
            'The shared gene set is empty.'
        )

    rows, invalid, outside = _prediction_pairs(ctx)
    if not rows:
        return ctx.empty(
            code, stem, title,
            'No valid compound–gene probabilities remain for the shared genes.'
        )

    compounds = {row['compound'] for row in rows}
    if len(compounds) == 1 and len(rows) <= 20:
        return _compound_star(ctx, rows, threshold, invalid, outside)

    return _compound_bars(ctx, rows, threshold, invalid, outside)
