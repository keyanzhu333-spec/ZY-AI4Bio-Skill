from .theme import *
import math
import re
from collections import defaultdict
from decimal import Decimal, InvalidOperation
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.ticker import MaxNLocator


def _number(value):
    try:
        number = Decimal(str(value).strip())
    except (InvalidOperation, TypeError, ValueError):
        return None
    return number if number.is_finite() else None


def _count(row):
    value = _number(row.get('count'))
    if value is None or value < 1 or value != value.to_integral_value():
        return None
    return int(value)


def _category(row):
    value = re.sub(r'[\s_-]+', '', str(row.get('category', '')).lower())
    return {
        'process': 'BP',
        'biologicalprocess': 'BP',
        'bp': 'BP',
        'gobp': 'BP',
        'function': 'MF',
        'molecularfunction': 'MF',
        'mf': 'MF',
        'gomf': 'MF',
        'component': 'CC',
        'cellularcomponent': 'CC',
        'cc': 'CC',
        'gocc': 'CC',
        'kegg': 'KEGG',
        'keggpathway': 'KEGG',
        'keggpathways': 'KEGG',
    }.get(value, '')


def _ranked(rows):
    return sorted(
        rows,
        key=lambda r: (
            _number(r['FDR']),
            -_count(r),
            str(r.get('ID') or ''),
            str(r.get('description') or ''),
        ),
    )


def _description(row):
    return str(row.get('description') or row.get('ID') or '').strip()


def _threshold(ctx):
    return str(Decimal(str(ctx.fdr)).normalize()).lower().replace('e+', 'e')


def _fdr_label(value):
    value = _number(value)
    if value == 0:
        return '0'
    if value < Decimal('0.001'):
        mantissa, exponent = f'{value:.2e}'.split('e')
        return f'{mantissa}e{int(exponent):+03d}'
    return f'{value:.4f}'


def _members(row):
    raw = row.get('genes')
    if isinstance(raw, (list, tuple, set)):
        values = raw
    elif raw is None:
        values = []
    else:
        values = re.split(r'[,;|，；\n]+', str(raw))
    return list(dict.fromkeys(
        str(g).strip() for g in values
        if g is not None and str(g).strip()
    ))


def _input_genes(ctx):
    return list(dict.fromkeys(
        str(g).strip() for g in ctx.genes
        if g is not None and str(g).strip()
    ))


def _fit(text, size, width, bold=False):
    if not text or not str(text).strip():
        return size
    return min(size, labelsize(str(text), size, max(0.01, width), bold))


def _wrap_label(label, width, size):
    label = str(label).strip()
    if not label:
        return ''
    lines = []
    for paragraph in label.splitlines():
        paragraph = ' '.join(paragraph.split())
        if not paragraph:
            continue
        tokens = re.findall(
            r'[\u3400-\u4dbf\u4e00-\u9fff\uf900-\ufaff'
            r'\u3040-\u30ff\uac00-\ud7af]|'
            r'[^\s\u3400-\u4dbf\u4e00-\u9fff\uf900-\ufaff'
            r'\u3040-\u30ff\uac00-\ud7af]+|\s+',
            paragraph,
        )
        line = ''
        pending_space = False
        for token in tokens:
            if token.isspace():
                pending_space = True
                continue
            separator = ' ' if pending_space and line else ''
            candidate = line + separator + token
            pending_space = False
            if _fit(candidate, size, width) >= size - 0.01:
                line = candidate
                continue
            if line:
                lines.append(line.rstrip())
                line = ''
            if _fit(token, size, width) >= size - 0.01:
                line = token
                continue
            rest = token
            while rest:
                low, high = 1, len(rest)
                while low < high:
                    middle = (low + high + 1) // 2
                    if _fit(rest[:middle], size, width) >= size - 0.01:
                        low = middle
                    else:
                        high = middle - 1
                part, rest = rest[:low], rest[low:]
                if rest:
                    lines.append(part)
                else:
                    line = part
        if line:
            lines.append(line.rstrip())
    return '\n'.join(lines)


def _multiline_size(label, size, width):
    return min(
        (_fit(line, size, width) for line in label.splitlines() if line),
        default=size,
    )


def _title(ctx, base):
    return base


def _plural(n, singular, plural=None):
    return singular if n == 1 else (plural or singular + 's')


def _empty_enrichment(ctx, code, stem, title, category):
    if not ctx.has_enrichment:
        reason = 'Enrichment results are unavailable. No significance conclusion can be drawn.'
    elif not _input_genes(ctx):
        reason = 'No submitted genes are available for enrichment analysis.'
    else:
        reason = f'No {category} met the FDR < {_threshold(ctx)} threshold.'
    return ctx.empty(code, stem, title, reason)


def _eligible(ctx, categories):
    valid, invalid = [], 0
    cutoff = _number(ctx.fdr)
    for row in ctx.terms or []:
        if _category(row) not in categories:
            continue
        fdr = _number(row.get('FDR'))
        if fdr is None or fdr < 0 or fdr > 1:
            invalid += 1
            continue
        if cutoff is not None and fdr >= cutoff:
            continue
        if _count(row) is None or not _description(row):
            invalid += 1
            continue
        valid.append(row)
    return valid, invalid


def _count_ticks(maximum):
    maximum = max(1, int(maximum))
    if maximum <= 6:
        return list(range(maximum + 1))
    raw = maximum / 6
    magnitude = 10 ** math.floor(math.log10(raw))
    step = next(
        value * magnitude for value in (1, 2, 2.5, 5, 10)
        if value * magnitude >= raw
    )
    step = max(1, int(math.ceil(step)))
    end = int(math.ceil(maximum / step)) * step
    return list(range(0, end + 1, step))


def _count_tick_labels(ticks):
    if max(ticks) < 100000:
        return [str(t) for t in ticks]
    for precision in range(3, 10):
        labels = [f'{t:.{precision}g}' for t in ticks]
        if len(set(labels)) == len(labels):
            return labels
    return [str(t) for t in ticks]


def _go_weight(label):
    return 1 + 0.90 * label.count('\n')


def draw_go(ctx):
    code, stem = '05', 'Fig05_GO'
    base = 'Gene Ontology enrichment'
    if not ctx.has_enrichment or not _input_genes(ctx):
        return _empty_enrichment(ctx, code, stem, base, 'GO terms')

    rows, invalid = _eligible(ctx, {'BP', 'MF', 'CC'})
    if not rows:
        if invalid:
            return ctx.empty(
                code, stem, base,
                'GO records are present, but their FDR, gene counts or term labels are incomplete.',
            )
        return _empty_enrichment(ctx, code, stem, base, 'GO terms')

    groups = [
        ('BP', 'Biological process', PURPLE, PURPLE),
        ('MF', 'Molecular function', CORAL, '#A54D2E'),
        ('CC', 'Cellular component', TEAL, '#216F69'),
    ]
    top_n = max(1, int(ctx.top))
    submitted = len(_input_genes(ctx))
    grouped = {abbr: [] for abbr, *_ in groups}
    for row in rows:
        grouped[_category(row)].append(row)

    maximum = max(_count(r) for r in rows)
    count_width = max(0.88, 0.23 + len(str(maximum)) * 0.105)
    fdr_width = max(
        1.23,
        0.22 + max(len(_fdr_label(r['FDR'])) for r in rows) * 0.095,
    )
    w = 15 + max(0, count_width - 0.88) + max(0, fdr_width - 1.23)
    margin = 0.04 * w
    left = margin + 6.25
    fdr_x = w - margin
    count_x = fdr_x - fdr_width
    right = count_x - count_width
    label_width = left - margin - 0.28
    header, gap = 0.39, 0.18
    sections, missing = [], []
    for abbr, name, color, heading_color in groups:
        terms = _ranked(grouped[abbr])
        if not terms:
            missing.append(abbr)
            continue
        sections.append({
            'abbr': abbr,
            'name': name,
            'color': color,
            'heading_color': heading_color,
            'total': len(terms),
            'rows': terms[:top_n],
            'items': [],
        })

    upper_margin, bottom = 1.24, 1.36
    max_height = 34.0
    fixed_height = (
        upper_margin + bottom + header * len(sections)
        + gap * max(0, len(sections) - 1)
    )
    available_weight = (max_height - fixed_height) / 0.325
    used_weight = 0.0
    display_limited = False

    for rank in range(max(len(s['rows']) for s in sections)):
        additions = []
        for section in sections:
            if rank >= len(section['rows']):
                continue
            row = section['rows'][rank]
            label = _wrap_label(_description(row), label_width, 11.8)
            weight = _go_weight(label)
            additions.append((section, row, label, weight))
        added_weight = sum(item[3] for item in additions)
        if rank and used_weight + added_weight > available_weight:
            display_limited = True
            break
        for section, row, label, weight in additions:
            section['items'].append((row, label, weight))
        used_weight += added_weight

    total_shown = sum(len(s['items']) for s in sections)
    total_significant = sum(s['total'] for s in sections)
    nominal_height = fixed_height + 0.365 * used_weight
    h = max(5.0, nominal_height)
    if 16 <= total_shown <= 22 and nominal_height <= 11:
        h = 11
    if used_weight <= available_weight:
        h = min(h, max_height)
    top = h - upper_margin
    height = top - bottom
    unit = (
        height - len(sections) * header
        - max(0, len(sections) - 1) * gap
    ) / used_weight

    if display_limited:
        scope = '    ·    '.join(
            f"{s['abbr']} {len(s['items'])}/{s['total']}" for s in sections
        )
    else:
        scope = (
            f'Top {top_n} per category by FDR'
            if any(s['total'] > top_n for s in sections)
            else f'All {total_shown} significant {_plural(total_shown, "term")}'
        )
    subtitle = (
        f'{scope}    ·    {submitted} submitted {_plural(submitted, "gene")}'
        f'    ·    FDR < {_threshold(ctx)}'
    )
    fig = frame(code, _title(ctx, base), subtitle, w=w, h=h)

    shown_max = max(
        _count(row) for section in sections for row, _, _ in section['items']
    )
    ticks = _count_ticks(shown_max)
    ax = fig.add_axes([left / w, bottom / h, (right - left) / w, height / h])
    ax.set_xlim(0, ticks[-1])
    ax.set_ylim(height, 0)
    tick_labels = _count_tick_labels(ticks)
    tick_size = min(
        _fit(label, 11, (right - left) / max(1, len(ticks) - 1) * 0.88)
        for label in tick_labels
    )
    ax.set_xticks(ticks, tick_labels)
    ax.set_yticks([])
    ax.tick_params(axis='x', colors=MUTED, labelsize=tick_size, length=3, pad=5)
    ax.set_xlabel('Gene count', fontsize=13, color=INK, labelpad=7)
    for side in ('top', 'right', 'left'):
        ax.spines[side].set_visible(False)
    ax.spines['bottom'].set_color(GRID)

    def label_at(x, y, text, **kw):
        fig.text(x / w, (top - y) / h, text, va='center', **kw)

    y = 0.0
    for index, section in enumerate(sections):
        if index:
            y += gap
        total = section['total']
        shown = len(section['items'])
        detail = (
            f'{shown} of {total} significant terms'
            if shown < total
            else f'{total} significant {_plural(total, "term")}'
        )
        heading = f"{section['abbr']}   {section['name']}  ({detail})"
        label_at(
            margin, y + header / 2, heading,
            fontsize=_fit(heading, 13, right - margin - 0.15, True),
            fontweight='bold', color=section['heading_color'], ha='left',
        )
        for x, text in ((count_x, 'Count'), (fdr_x, 'FDR')):
            label_at(
                x, y + header / 2, text, fontsize=11.5,
                fontweight='bold', color=INK, ha='right',
            )
        y += header
        end = y + sum(unit * weight for _, _, weight in section['items'])
        for tick in ticks:
            ax.plot([tick, tick], [y, end], lw=0.85, color=GRID, zorder=0)
        for row, label, weight in section['items']:
            row_h = unit * weight
            center = y + row_h / 2
            count = _count(row)
            fdr_text = _fdr_label(row['FDR'])
            ax.barh(
                center, count, height=min(0.224, unit * 0.65),
                color=section['color'], edgecolor='none', zorder=2,
            )
            label_at(
                left - 0.16, center, label,
                fontsize=_multiline_size(label, 11.8, label_width),
                color=INK, ha='right', linespacing=1.10,
                multialignment='right',
            )
            label_at(
                count_x, center, str(count),
                fontsize=_fit(str(count), 11.5, count_width - 0.13),
                color=INK, ha='right',
            )
            label_at(
                fdr_x, center, fdr_text,
                fontsize=_fit(fdr_text, 11.3, fdr_width - 0.12),
                color=MUTED, ha='right',
            )
            y += row_h

    notes = ['FDR, false discovery rate.']
    if missing:
        notes.append(
            f'No significant {", ".join(missing)} terms in the supplied results.'
        )
    if display_limited:
        notes.append(
            f'Showing {total_shown} of {total_significant} terms by FDR '
            f'(requested top {top_n} per category).'
        )
    if invalid:
        notes.append(f'{invalid} incomplete GO {_plural(invalid, "record")} excluded.')
    if any(_number(r['FDR']) == 0 for s in sections for r, _, _ in s['items']):
        notes.append('Zero FDR values are shown as reported.')
    finish(fig, stem, ' '.join(notes))


def _rich_factor(row):
    value = _number(row.get('rich_factor'))
    if value is None or value < 0 or value > 1:
        return None
    result = float(value)
    if not math.isfinite(result) or (value > 0 and result == 0):
        return None
    return result


def _score(value):
    value = _number(value)
    if value == 0:
        return None
    exponent = value.adjusted()
    mantissa = float(value.scaleb(-exponent))
    return -math.log10(mantissa) - exponent


def _score_labels(values):
    for decimals in range(2, 10):
        labels = [f'{v:.{decimals}f}' for v in values]
        if len(set(labels)) == len(values):
            return labels
    return [f'{v:.12g}' for v in values]


def _rich_ticks(maximum):
    if maximum <= 0:
        return np.array([0.0])
    locator = MaxNLocator(nbins=5, steps=[1, 2, 2.5, 5, 10], min_n_ticks=3)
    ticks = locator.tick_values(0.0, maximum)
    ticks = np.asarray([v for v in ticks if v >= 0], dtype=float)
    if len(ticks) < 2 or ticks[-1] < maximum:
        ticks = np.linspace(0, maximum, 5)
    if ticks[-1] > 1 and maximum <= 1:
        ticks = np.linspace(0, 1, 6)
    return ticks


def _rich_labels(ticks):
    if len(ticks) == 1:
        return ['0']
    step = float(ticks[1] - ticks[0])
    if step < 0.0001:
        return ['0' if v == 0 else f'{v:.2g}' for v in ticks]
    decimals = 0
    while decimals < 9 and not math.isclose(
        step, round(step, decimals), rel_tol=1e-9, abs_tol=1e-14,
    ):
        decimals += 1
    return ['0' if v == 0 else f'{v:.{decimals}f}' for v in ticks]


def _legend_counts(counts):
    unique = sorted(set(int(c) for c in counts))
    if len(unique) <= 4:
        return unique
    indices = np.linspace(0, len(unique) - 1, 4)
    return [unique[int(round(i))] for i in indices]


def _gene_palette(genes):
    palette = [
        '#52908F', '#6C9EC7', '#937CB7', '#D58279',
        '#DFAD6B', '#79B080', '#C0789F', '#6082B6',
        '#A9A96C', '#D291AD', '#73B0B0', '#C29071',
    ]
    colors = {}
    for i, gene in enumerate(genes):
        if i < len(palette):
            colors[gene] = palette[i]
        else:
            hue = (0.53 + (i - len(palette)) * 0.61803398875) % 1.0
            saturation = 0.38 + 0.07 * ((i % 3) / 2)
            brightness = 0.70 + 0.12 * (i % 2)
            colors[gene] = mpl.colors.to_hex(
                mpl.colors.hsv_to_rgb((hue, saturation, brightness))
            )
    return colors


def _draw_ribbons(flow, genes, links, members, x0, x1, node, height):
    colors = _gene_palette(genes)
    n = len(members)
    gene_order = {gene: i for i, gene in enumerate(genes)}
    total = sum(len(group) for group in members)
    max_members = max(len(group) for group in members)
    gap_min = 0.235 * n / height
    thickness = min(
        0.87 / max_members,
        (n - gap_min * max(0, len(genes) - 1)) / total,
        0.32 * n / height,
    )
    if thickness <= 0:
        return False

    if len(genes) == 1:
        space = 0.0
        y = (n - 1) / 2 - total * thickness / 2
    else:
        space = (n - total * thickness) / (len(genes) - 1)
        y = -0.5

    starts = {}
    offsets = {}
    for gene in genes:
        starts[gene] = y
        offsets[gene] = {idx: j for j, idx in enumerate(links[gene])}
        node_height = len(links[gene]) * thickness
        flow.add_patch(Rectangle(
            (x0 - node, y), node, node_height,
            fc=colors[gene], ec='none', zorder=3,
        ))
        flow.text(
            x0 - node - 0.10, y + node_height / 2, gene,
            ha='right', va='center', color=INK,
            fontsize=_fit(gene, 11.5, x0 - node - 0.20, True),
            fontweight='bold', clip_on=False,
        )
        y += node_height + space

    codes = [
        MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
        MplPath.LINETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
        MplPath.CLOSEPOLY,
    ]
    dx = (x1 - x0) * 0.48
    for i, group in enumerate(members):
        ordered = sorted(group, key=gene_order.__getitem__)
        start = i - len(ordered) * thickness / 2
        for j, gene in enumerate(ordered):
            a = starts[gene] + offsets[gene][i] * thickness
            b = start + j * thickness
            t = thickness
            vertices = [
                (x0, a), (x0 + dx, a), (x1 - dx, b), (x1, b),
                (x1, b + t), (x1 - dx, b + t), (x0 + dx, a + t),
                (x0, a + t), (x0, a),
            ]
            flow.add_patch(PathPatch(
                MplPath(vertices, codes), fc=colors[gene],
                ec='none', alpha=0.51, zorder=1, rasterized=False,
            ))
            flow.add_patch(Rectangle(
                (x1, b), node, t, fc=colors[gene], ec='none', zorder=3,
            ))
    return True


def _draw_score_key(fig, w, h, x, top, available, scores, cmap, norm):
    positive_scores = [s for s in scores if s is not None]
    has_zero = len(positive_scores) != len(scores)
    title = r'$-\log_{10}(\mathrm{FDR})$'
    fig.text(x / w, top / h, title, fontsize=12, color=INK, va='center')
    key_top = top - 0.26
    zero_space = 0.37 if has_zero else 0
    key_height = min(2.32, max(0.55, available - 0.36 - zero_space))
    key_x = x + 0.12
    zero_color = '#CE4558'

    if positive_scores:
        low, high = min(positive_scores), max(positive_scores)
        if high > low:
            cax = fig.add_axes([
                key_x / w, (key_top - key_height) / h,
                0.19 / w, key_height / h,
            ])
            scalar = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
            scalar.set_array(np.asarray(positive_scores))
            cb = fig.colorbar(scalar, cax=cax)
            cb.outline.set_visible(False)
            cb.ax.tick_params(labelsize=11, colors=MUTED, length=3, pad=5)
            tick_count = max(2, min(5, int(key_height / 0.38) + 1))
            ticks = np.linspace(low, high, tick_count)
            labels = _score_labels(ticks)
            cb.set_ticks(ticks, labels=labels)
            label_width = max(0.65, w * 0.96 - key_x - 0.35)
            font_size = min(_fit(label, 11, label_width) for label in labels)
            cb.ax.tick_params(labelsize=font_size)
            if cb.solids is not None:
                cb.solids.set_rasterized(False)
                cb.solids.set_edgecolor('face')
            cax.set_rasterization_zorder(None)
        else:
            center = key_top - 0.15
            fig.add_artist(Rectangle(
                (key_x / w, (center - 0.095) / h),
                0.19 / w, 0.19 / h, transform=fig.transFigure,
                fc=cmap(0.5), ec='none', rasterized=False,
            ))
            label = _score_labels([low])[0]
            fig.text(
                (key_x + 0.29) / w, center / h, label,
                fontsize=_fit(label, 11, w * 0.96 - key_x - 0.29),
                color=MUTED, va='center',
            )
            key_height = 0.34
    else:
        key_height = 0.0

    if has_zero:
        center = key_top - key_height - 0.20
        fig.add_artist(Rectangle(
            (key_x / w, (center - 0.095) / h),
            0.19 / w, 0.19 / h, transform=fig.transFigure,
            fc=zero_color, ec='none', rasterized=False,
        ))
        label = 'FDR = 0'
        fig.text(
            (key_x + 0.29) / w, center / h, label,
            fontsize=_fit(label, 11, w * 0.96 - key_x - 0.29),
            color=MUTED, va='center',
        )


def _draw_count_key(fig, w, h, x, bottom, top, counts, scale):
    values = _legend_counts(counts)
    fig.text(
        x / w, top / h, 'Gene count',
        fontsize=12, color=INK, fontweight='bold', va='center',
    )
    width = w * 0.96 - x
    available = top - bottom - 0.21
    row_height = min(0.63, available / len(values))
    legend_height = row_height * len(values)
    legend = fig.add_axes([
        x / w, (top - 0.21 - legend_height) / h,
        width / w, legend_height / h,
    ])
    legend.set_xlim(0, width)
    legend.set_ylim(len(values) - 0.5, -0.5)
    legend.axis('off')
    largest_radius = math.sqrt(max(values) * scale) / 144
    point_x = max(0.32, largest_radius + 0.04)
    text_x = point_x + largest_radius + 0.10
    for j, count in enumerate(values):
        legend.scatter(
            point_x, j, s=count * scale, facecolor='#495870',
            edgecolor='white', lw=0.8, clip_on=False, rasterized=False,
        )
        legend.text(
            text_x, j, str(count),
            fontsize=_fit(str(count), 11.5, width - text_x),
            color=INK, va='center', ha='left', clip_on=False,
        )


def draw_kegg(ctx):
    code, stem = '06', 'Fig06_KEGG'
    base = 'KEGG pathway enrichment'
    submitted_genes = _input_genes(ctx)
    if not ctx.has_enrichment or not submitted_genes:
        return _empty_enrichment(ctx, code, stem, base, 'KEGG pathways')

    candidates, invalid = _eligible(ctx, {'KEGG'})
    rows = []
    for row in candidates:
        if _rich_factor(row) is None:
            invalid += 1
        else:
            rows.append(row)
    if not rows:
        if invalid:
            return ctx.empty(
                code, stem, base,
                'KEGG records are present, but valid pathway labels, gene counts, FDR or rich factors are missing.',
            )
        return _empty_enrichment(ctx, code, stem, base, 'KEGG pathways')

    rows = _ranked(rows)
    total_pathways = len(rows)
    top_n = max(1, int(ctx.top))
    rows = rows[:top_n]
    upper_margin, bottom = 1.60, 1.43
    max_height = 34.0
    max_plot_height = max_height - upper_margin - bottom
    min_plot_height = 6.47

    members = [_members(row) for row in rows]
    submitted_set = set(submitted_genes)
    complete_members = all(
        len(group) == _count(row) and set(group).issubset(submitted_set)
        for row, group in zip(rows, members)
    )
    gene_set = set().union(*(set(group) for group in members))
    link_count = sum(map(len, members))
    show_flow = (
        complete_members
        and bool(gene_set)
        and len(gene_set) <= 42
        and link_count <= 240
        and len(rows) <= 30
    )

    w = 16.0
    margin = w * 0.04
    node = 0.105
    x0 = 1.54
    if show_flow:
        longest_gene_width = max(
            11.5 / max(_fit(g, 11.5, 1.0, True), 0.01)
            for g in gene_set
        )
        x0 = max(x0, min(2.65, longest_gene_width + node + 0.22))
    x1 = 5.12 + (x0 - 1.54) * 0.58
    bubble_left = 9.54 if show_flow else 7.32
    bubble_right = 13.48
    label_x = x1 + node + 0.15 if show_flow else margin
    label_width = bubble_left - label_x - 0.30
    legend_x = bubble_right + 0.57

    labels = []
    row_height = 0.0
    for row in rows:
        label = _wrap_label(_description(row), label_width, 12.2)
        required = max(0.50, 0.245 * (label.count('\n') + 1) + 0.12)
        next_height = max(row_height, required)
        if labels and next_height * (len(labels) + 1) > max_plot_height:
            break
        labels.append(label)
        row_height = next_height

    display_limited = len(labels) < len(rows)
    rows = rows[:len(labels)]
    members = members[:len(labels)]
    n = len(rows)
    gene_set = set().union(*(set(group) for group in members))
    complete_members = all(
        len(group) == _count(row) and set(group).issubset(submitted_set)
        for row, group in zip(rows, members)
    )
    show_flow = show_flow and complete_members and bool(gene_set)
    links = defaultdict(list)
    for i, group in enumerate(members):
        for gene in group:
            links[gene].append(i)
    genes = sorted(
        gene_set,
        key=lambda gene: (
            float(np.mean(links[gene])),
            float(np.median(links[gene])),
            gene,
        ),
    )

    plot_height = max(
        min_plot_height, n * row_height,
        len(genes) * 0.285 if show_flow else 0,
    )
    if n > 10:
        plot_height = max(plot_height, min(max_plot_height, n * 0.585))
    h = bottom + plot_height + upper_margin
    top = bottom + plot_height

    if n < total_pathways:
        scope = f'Top {n} of {total_pathways} pathways by FDR'
    else:
        scope = f'All {n} significant {_plural(n, "pathway")} by FDR'
    if complete_members:
        representation = (
            f'{len(genes)} of {len(submitted_genes)} '
            f'{_plural(len(submitted_genes), "gene")} represented'
        )
    else:
        representation = (
            f'{len(submitted_genes)} submitted '
            f'{_plural(len(submitted_genes), "gene")}'
        )
    subtitle = f'{scope}    ·    {representation}    ·    FDR < {_threshold(ctx)}'
    fig = frame(code, _title(ctx, base), subtitle, w=w, h=h)

    flow_width = bubble_left - 0.30
    flow = fig.add_axes([0, bottom / h, flow_width / w, plot_height / h])
    flow.set_xlim(0, flow_width)
    flow.set_ylim(n - 0.5, -0.5)
    flow.axis('off')
    if show_flow:
        show_flow = _draw_ribbons(
            flow, genes, links, members, x0, x1, node, plot_height,
        )

    for i, label in enumerate(labels):
        flow.text(
            label_x, i, label,
            fontsize=_multiline_size(label, 12.2, label_width),
            color=INK, va='center', ha='left',
            linespacing=1.12, clip_on=False,
        )

    headings = [(label_x, 'KEGG pathway'), (bubble_left, 'Enrichment')]
    if show_flow:
        headings.insert(0, (max(0.35, x0 - 0.97), 'Gene'))
    for x, text in headings:
        fig.text(
            x / w, (top + 0.205) / h, text,
            fontsize=12.5, color=INK, fontweight='bold', va='baseline',
        )

    bubble_width = bubble_right - bubble_left
    ax = fig.add_axes([
        bubble_left / w, bottom / h, bubble_width / w, plot_height / h,
    ])
    counts = [_count(row) for row in rows]
    rich = np.asarray([_rich_factor(row) for row in rows], dtype=float)
    scores = [_score(row['FDR']) for row in rows]
    positive_scores = [s for s in scores if s is not None]
    cmap = LinearSegmentedColormap.from_list(
        'enrichment', ['#416DA6', '#9563AB', '#CE4558'],
    )
    if positive_scores:
        low, high = min(positive_scores), max(positive_scores)
        if high > low:
            norm = Normalize(vmin=low, vmax=high)
        else:
            padding = max(0.5, abs(low) * 0.01)
            norm = Normalize(vmin=low - padding, vmax=high + padding)
    else:
        norm = Normalize(vmin=0, vmax=1)

    point_colors = [
        '#CE4558' if score is None else cmap(norm(score))
        for score in scores
    ]
    row_inches = plot_height / n
    max_diameter = min(0.46, row_inches * 0.77, bubble_width * 0.15)
    scale = min(115.0, (max_diameter * 72) ** 2 / max(counts))
    if max(counts) * scale < 12 ** 2:
        scale = min((max_diameter * 72) ** 2 / max(counts), 12 ** 2 / max(counts))

    ticks = _rich_ticks(float(rich.max()))
    tick_labels = _rich_labels(ticks)
    if len(ticks) == 1:
        ax.set_xlim(-0.5, 0.5)
    else:
        span = float(ticks[-1])
        radius_inches = math.sqrt(max(counts) * scale) / 144
        side_padding = max(0.055, (radius_inches + 0.035) / bubble_width)
        padding = span * side_padding / max(0.01, 1 - 2 * side_padding)
        ax.set_xlim(-padding, span + padding)
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_xticks(ticks, tick_labels)
    ax.set_yticks(range(n), [''] * n)
    ax.set_axisbelow(True)
    ax.grid(color=GRID, lw=0.85)
    tick_width = bubble_width / max(1, len(ticks) - 1) * 0.79
    tick_size = min(_fit(label, 11, tick_width) for label in tick_labels)
    ax.tick_params(length=0, pad=7, labelsize=tick_size, colors=MUTED)
    ax.set_xlabel('Rich factor', color=INK, fontsize=13, labelpad=9)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.scatter(
        rich, np.arange(n), s=np.asarray(counts, dtype=float) * scale,
        c=point_colors, linewidths=0.85, edgecolors='white',
        clip_on=False, zorder=3, rasterized=False,
    )

    key_top = top - 0.30
    count_key_top = key_top - 3.28
    _draw_score_key(
        fig, w, h, legend_x, key_top, key_top - count_key_top - 0.12,
        scores, cmap, norm,
    )
    _draw_count_key(
        fig, w, h, legend_x, max(bottom + 0.15, count_key_top - 2.74),
        count_key_top, counts, scale,
    )

    notes = []
    if show_flow:
        notes.append('Each ribbon links one gene to one pathway.')
    elif not complete_members:
        notes.append('Ribbons omitted because gene membership is incomplete or inconsistent.')
    else:
        notes.append('Ribbons omitted for readability.')
    notes.append('Rich factor = matched gene count / background gene count for that pathway.')
    if display_limited:
        notes.append(f'Showing {n} pathways by FDR (requested top {top_n}).')
    if invalid:
        notes.append(f'{invalid} incomplete KEGG {_plural(invalid, "record")} excluded.')
    if any(score is None for score in scores):
        notes.append('Reported zero FDR values are shown separately.')
    finish(fig, stem, ' '.join(notes))
