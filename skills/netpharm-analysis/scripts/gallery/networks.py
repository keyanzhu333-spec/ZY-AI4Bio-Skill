from .theme import *
from collections import defaultdict
from matplotlib.path import Path as MplPath
from matplotlib.patches import Circle, PathPatch, FancyBboxPatch
from matplotlib.collections import LineCollection
import math
import re


def _clean(value):
    return ' '.join(str(value if value is not None else '').split())


def _symbol(value):
    return _clean(value).removeprefix('Gene:').strip()


def _compound(value):
    return _clean(value).removeprefix('Compound:').strip()


def _number(value, default=None):
    try:
        result = float(value)
        return result if math.isfinite(result) else default
    except (TypeError, ValueError, OverflowError):
        return default


def _integer(value, default=None):
    result = _number(value)
    if result is None or result < 0 or not result.is_integer():
        return default
    return int(result)


def _members(value):
    if isinstance(value, (list, tuple, set)):
        items = sorted(value, key=str) if isinstance(value, set) else value
    else:
        items = re.split(r'[,;|，；\n]+', str(value or ''))
    return list(dict.fromkeys(g for item in items if (g := _symbol(item))))


def _canvas(fig, w, h):
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, w), ylim=(0, h), aspect='equal')
    ax.axis('off')
    return ax


def _label(ax, x, y, text, size=12, color=INK, bold=False,
           ha='left', width=None):
    text = _clean(text)
    if width is not None and text:
        size = labelsize(text, size, max(.01, width), bold)
    return ax.text(
        x, y, text, fontsize=size, color=color, ha=ha, va='center',
        fontweight='bold' if bold else 'normal', zorder=6,
        parse_math=False
    )


def _curve(ax, x0, y0, x1, y1, color, lw=1.2, alpha=.5):
    dx = (x1 - x0) * .46
    path = MplPath(
        [(x0, y0), (x0 + dx, y0), (x1 - dx, y1), (x1, y1)],
        [MplPath.MOVETO] + [MplPath.CURVE4] * 3
    )
    ax.add_patch(PathPatch(
        path, fc='none', ec=color, lw=lw, alpha=alpha, zorder=1
    ))


def _contrast(color):
    rgb = np.array(mpl.colors.to_rgb(color))
    linear = np.where(
        rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055) ** 2.4
    )
    return INK if linear @ [.2126, .7152, .0722] > .235 else 'white'


def _fit_width(text, size, bold=False):
    text = _clean(text)
    if not text:
        return 0.
    probe = .1
    fitted = labelsize(text, size, probe, bold)
    return probe * size / max(fitted, .001)


def _wrap_members(members, width, size, max_lines):
    if not members or max_lines <= 0:
        return []
    lines = []
    line = ''
    used = 0
    for gene in members:
        candidate = f'{line}, {gene}' if line else gene
        if line and _fit_width(candidate, size) > width:
            lines.append(line)
            if len(lines) >= max_lines:
                break
            line = gene
        else:
            line = candidate
        used += 1
    else:
        if line and len(lines) < max_lines:
            lines.append(line)
    if used < len(members) and lines:
        suffix = f'  +{len(members) - used} more'
        last = lines[-1].split(', ')
        while len(last) > 1 and _fit_width(
            ', '.join(last) + suffix, size
        ) > width:
            last.pop()
            used -= 1
            suffix = f'  +{len(members) - used} more'
        lines[-1] = ', '.join(last) + suffix
    return lines


def _score_text(value):
    return f'{value:.3f}' if abs(value - round(value, 3)) < 1e-10 else f'{value:.5g}'


def _ppi_modules(rows, genes):
    valid = []
    invalid = 0
    seen = set()
    for row in rows or []:
        rank = _integer(row.get('rank'))
        score = _number(row.get('score'))
        nodes = _integer(row.get('nodes'))
        edges = _integer(row.get('edges'))
        members = _members(row.get('members'))
        if (
            rank is None or rank < 1 or rank in seen
            or score is None or score < 0
            or nodes is None or nodes == 0 or nodes != len(members)
            or edges is None or edges > nodes * (nodes - 1) // 2
            or not set(members).issubset(genes)
        ):
            invalid += 1
            continue
        seen.add(rank)
        valid.append((rank, score, nodes, edges, members))
    valid.sort(key=lambda item: item[0])
    return valid, invalid


def _ppi_radius(degree, maximum):
    if maximum <= 1:
        return .397 if degree else .335
    if degree == 0:
        return .335
    return .397 + .109 * (degree - 1) / (maximum - 1)


def _ppi_edgewidth(score, threshold):
    if threshold >= 1:
        return 3.
    fraction = (score - threshold) / (1. - threshold)
    return .65 + 2.35 * max(0., min(1., fraction))


def _ppi_color(degree, maximum):
    if degree == 0:
        return '#E5EAF0'
    return degree_color(degree, maximum=max(1, maximum))


def _ppi_scale(degrees):
    maximum = max(degrees, default=0)
    minimum = min(degrees, default=0)
    if maximum == 0:
        return [0]
    start = 0 if minimum == 0 else 1
    steps = min(5, maximum - start + 1)
    return sorted(set(int(round(v)) for v in np.linspace(start, maximum, steps)))


def _ppi_side_panel(ax, degree, threshold, modules, invalid_modules,
                    edge_count, shown_count, labeled_count, full_count,
                    has_edges):
    x = 8.29
    maximum = max(degree.values(), default=0)
    ax.plot([7.94, 7.94], [.89, 7.57], color=GRID, lw=1)
    _label(ax, x, 7.43, 'Degree', 13, INK, True)
    levels = _ppi_scale(list(degree.values()))
    positions = np.linspace(x + .22, 12.24, len(levels)) if len(levels) > 1 else [x + .26]
    for xx, d in zip(positions, levels):
        ax.add_patch(Circle(
            (xx, 6.89), _ppi_radius(d, maximum) * .61,
            fc=_ppi_color(d, maximum), ec='#AAB8C4', lw=.5, zorder=3
        ))
        _label(ax, xx, 6.40, d, 11, MUTED, ha='center', width=.77)

    _label(ax, x, 5.94, 'STRING confidence score', 13, INK, True)
    if has_edges:
        samples = [threshold, (threshold + 1.) / 2., 1.] if threshold < 1 else [1.]
        for xx, score in zip([x, x + 1.435, x + 2.87], samples):
            ax.plot(
                [xx, xx + .57], [5.49] * 2, color='#72869C',
                alpha=.74, lw=_ppi_edgewidth(score, threshold),
                solid_capstyle='round'
            )
            _label(ax, xx + .69, 5.49, _score_text(score), 11, MUTED, width=.68)
    else:
        _label(ax, x, 5.49, 'No retained associations', 11.5, MUTED)
    ax.plot([x, 12.52], [5.08] * 2, color=GRID, lw=1)

    if modules:
        displayed = modules[:2]
        heading = 'MCODE modules'
        if len(modules) > len(displayed):
            heading += f'  ·  Top {len(displayed)} of {len(modules)}'
        _label(ax, x, 4.72, heading, 13, INK, True, width=4.19)
        y = 4.23
        for i, (rank, score, nodes, edges, members) in enumerate(displayed):
            _label(ax, x, y, f'Module {rank}', 12, BLUE, True, width=2.03)
            _label(ax, 12.48, y, f'Score {score:.2f}', 12, INK, True,
                   'right', width=2.06)
            _label(
                ax, x, y - .35,
                f'{nodes} proteins  ·  {edges} associations',
                11, MUTED, width=4.15
            )
            max_lines = 3 if len(displayed) == 2 else 8
            if invalid_modules:
                max_lines -= 1
            lines = _wrap_members(members, 4.05, 11.5, max_lines)
            for j, line in enumerate(lines):
                _label(ax, x, y - .71 - .29 * j, line, 11.5, width=4.15)
            if i + 1 < len(displayed):
                y = min(y - 1.36 - .29 * (len(lines) - 1), 2.37)
        if invalid_modules:
            _label(ax, x, .85, f'{invalid_modules} inconsistent module records omitted.',
                   9.8, MUTED, width=4.16)
    else:
        _label(ax, x, 4.72, 'Network statistics', 13, INK, True)
        isolates = sum(d == 0 for d in degree.values())
        mean_degree = sum(degree.values()) / max(1, full_count)
        density = 2 * edge_count / (full_count * (full_count - 1)) if full_count > 1 else None
        statistics = [
            ('Proteins', f'{full_count:,}'),
            ('Associations', f'{edge_count:,}'),
            ('Isolated proteins', f'{isolates:,}'),
            ('Mean degree', f'{mean_degree:.2f}'),
            ('Maximum degree', f'{maximum:,}'),
            ('Network density', f'{density:.4f}' if density is not None else 'N/A')
        ]
        for i, (name, value) in enumerate(statistics):
            y = 4.22 - .43 * i
            _label(ax, x, y, name, 11.5, MUTED, width=2.92)
            _label(ax, 12.48, y, value, 12, INK, True, 'right', width=1.15)
        ax.plot([x, 12.52], [1.75] * 2, color=GRID, lw=1)
        if shown_count < full_count:
            note = f'Top {shown_count} proteins shown by degree.'
        elif labeled_count < full_count:
            note = f'Top {labeled_count} proteins labeled by degree.'
        else:
            note = 'All proteins are shown and labeled.'
        _label(ax, x, 1.40, note, 10.8, MUTED, width=4.15)
        if invalid_modules:
            note = f'{invalid_modules} inconsistent module records omitted.'
        elif isolates:
            note = 'Gray nodes indicate zero degree.'
        else:
            note = 'Degree counts unique adjacent proteins.'
        _label(ax, x, 1.02, note, 10.8, MUTED, width=4.15)


def draw_ppi(ctx):
    code = '03'
    stem = 'Fig03_PPI'
    title = 'Protein association network'
    threshold = _number(ctx.cfg.get('score'))
    if threshold is None or not 0 <= threshold <= 1:
        return ctx.empty(code, stem, title, 'A valid STRING score threshold is unavailable.')

    reported = {}
    centrality = {}
    invalid_nodes = 0
    for row in ctx.nodes or []:
        gene = _symbol(row.get('symbol'))
        d = _integer(row.get('degree'))
        if not gene or d is None:
            invalid_nodes += 1
            continue
        if gene in reported and reported[gene] != d:
            return ctx.empty(code, stem, title, 'Conflicting degree values were found for the same protein.')
        reported[gene] = d
        centrality[gene] = max(
            centrality.get(gene, 0.),
            _number(row.get('betweenness'), 0.)
        )

    if not reported:
        return ctx.empty(code, stem, title, 'No valid protein topology records are available.')

    pairs = {}
    invalid_edges = 0
    below_threshold = 0
    duplicates = 0
    for row in ctx.ppi or []:
        a = _symbol(row.get('source'))
        b = _symbol(row.get('target'))
        score = _number(row.get('score'))
        if (
            not a or not b or a == b or a not in reported or b not in reported
            or score is None or not 0 <= score <= 1
        ):
            invalid_edges += 1
            continue
        if score < threshold:
            below_threshold += 1
            continue
        key = (a, b) if a < b else (b, a)
        if key in pairs:
            duplicates += 1
        pairs[key] = max(pairs.get(key, 0.), score)

    degree = dict.fromkeys(reported, 0)
    for a, b in pairs:
        degree[a] += 1
        degree[b] += 1

    if not pairs and any(reported.values()):
        return ctx.empty(
            code, stem, title,
            'No valid STRING edges are available to support the reported nonzero degrees.'
        )

    mismatch = sum(degree[g] != reported[g] for g in degree)
    genes = sorted(degree, key=lambda g: (-degree[g], -centrality[g], g))
    maximum = max(degree.values())
    n = len(genes)
    modules, invalid_modules = _ppi_modules(ctx.modules, set(genes))

    max_display = 360
    shown = genes[:max_display]
    shown_set = set(shown)
    edges = [
        (a, b, score) for (a, b), score in pairs.items()
        if a in shown_set and b in shown_set
    ]
    full_induced_count = len(edges)
    edge_limit = 6000
    if len(edges) > edge_limit:
        edges = sorted(edges, key=lambda e: (-e[2], e[0], e[1]))[:edge_limit]
    edges.sort(key=lambda e: (e[2], e[0], e[1]))
    m = len(shown)
    compact = m > 32
    labeled_count = min(m, 16) if compact else m

    if m < n:
        scope = f'Top {m} of {n:,} proteins by degree'
    else:
        scope = f'{n:,} proteins'
    if len(edges) < full_induced_count:
        edge_scope = f'{len(edges):,} highest-scoring of {full_induced_count:,} subnetwork edges'
    elif m < n:
        edge_scope = f'{len(edges):,} of {len(pairs):,} STRING associations'
    else:
        edge_scope = f'{len(pairs):,} STRING association' + ('s' if len(pairs)!=1 else '')
    order_text = (
        f'Top {labeled_count} labeled by degree'
        if compact else 'Clockwise order by decreasing degree'
    )
    subtitle = f'{scope}    ·    {edge_scope}    ·    {order_text}'
    if _clean(ctx.title):
        subtitle = f'{_clean(ctx.title)}    ·    {subtitle}'

    fig = frame(code, title, subtitle, w=13, h=9)
    ax = _canvas(fig, 13, 9)
    center = np.array([4.04, 4.22])
    coords = {}
    radii = {}
    rank = {g: i for i, g in enumerate(shown)}

    if not compact:
        rx, ry = 3.12, 2.985
        if m == 1:
            coords[shown[0]] = center.copy()
        else:
            for i, gene in enumerate(shown):
                angle = np.pi / 2 - i * 2 * np.pi / m
                coords[gene] = center + [rx * np.cos(angle), ry * np.sin(angle)]
        spacing = 2 * min(rx, ry) * math.sin(math.pi / m) if m > 1 else 2.
        scale = min(1., .90 * spacing / (2 * _ppi_radius(maximum, maximum)))
        for gene in shown:
            radii[gene] = _ppi_radius(degree[gene], maximum) * scale

        edge_alpha = .74 if len(edges) <= 75 else max(.16, .74 * (75 / len(edges)) ** .5)
        for a, b, score in edges:
            p, q = coords[a], coords[b]
            gap = abs(rank[a] - rank[b])
            gap = min(gap, m - gap)
            mid = (p + q) / 2
            bend = .31 if gap == 2 else .126 if gap == 3 else 0.
            control = mid + bend * (center - mid)
            ax.add_patch(PathPatch(
                MplPath(
                    [p, control, q],
                    [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3]
                ),
                fc='none', ec='#72869C',
                lw=_ppi_edgewidth(score, threshold),
                alpha=edge_alpha, zorder=1
            ))

        for gene in shown:
            x, y = coords[gene]
            d = degree[gene]
            color = _ppi_color(d, maximum)
            radius = radii[gene]
            ax.add_patch(Circle(
                (x, y), radius, fc=color,
                ec='white' if d else '#AAB8C4',
                lw=1.6 if d else .9, zorder=3
            ))
            _label(
                ax, x, y, gene, min(12., radius * 39),
                _contrast(color), True, 'center',
                width=max(.08, 2 * radius - .075)
            )
    else:
        leaders = shown[:labeled_count]
        others = shown[labeled_count:]
        for i, gene in enumerate(leaders):
            angle = np.pi / 2 - i * 2 * np.pi / labeled_count
            coords[gene] = center + [2.54 * np.cos(angle), 2.48 * np.sin(angle)]
            radii[gene] = .095 + .075 * math.sqrt(degree[gene] / max(1, maximum))

        remaining = len(others)
        if remaining:
            golden_angle = math.pi * (3. - math.sqrt(5.))
            point_scale = min(.112, 1.22 / math.sqrt(remaining))
            for i, gene in enumerate(others):
                fraction = math.sqrt((i + .5) / remaining)
                angle = np.pi / 2 - i * golden_angle
                coords[gene] = center + [
                    2.12 * fraction * math.cos(angle),
                    2.07 * fraction * math.sin(angle)
                ]
                radii[gene] = point_scale * (
                    .52 + .48 * math.sqrt(degree[gene] / max(1, maximum))
                )

        if edges:
            segments = [(coords[a], coords[b]) for a, b, _ in edges]
            widths = [_ppi_edgewidth(s, threshold) * .44 for _, _, s in edges]
            alpha = max(.055, min(.52, 16. / math.sqrt(len(edges))))
            ax.add_collection(LineCollection(
                segments, colors='#72869C', linewidths=widths,
                alpha=alpha, zorder=1
            ))

        for gene in reversed(shown):
            color = _ppi_color(degree[gene], maximum)
            ax.add_patch(Circle(
                coords[gene], radii[gene],
                fc=color, ec='white' if degree[gene] else '#AAB8C4',
                lw=.85 if gene in leaders else .35, zorder=3
            ))

        for i, gene in enumerate(leaders):
            angle = np.pi / 2 - i * 2 * np.pi / labeled_count
            co, si = math.cos(angle), math.sin(angle)
            x = center[0] + 2.86 * co
            y = center[1] + 2.91 * si
            if abs(co) < .16:
                ha = 'center'
                available = 1.42
            elif co > 0:
                ha = 'left'
                available = 7.79 - x
            else:
                ha = 'right'
                available = x - .29
            p = coords[gene]
            ax.plot(
                [p[0] + .13 * co, x - .055 * co],
                [p[1] + .13 * si, y - .055 * si],
                color='#AAB8C4', lw=.7, zorder=2
            )
            _label(ax, x, y, gene, 10.8, INK, True, ha,
                   width=max(.45, min(1.48, available)))

    _ppi_side_panel(
        ax, degree, threshold, modules, invalid_modules,
        len(pairs), m, labeled_count, n, bool(pairs)
    )

    notes = [
        'Node size and color encode full-network degree.',
        f'Edge width encodes STRING confidence (minimum score {_score_text(threshold)}).'
    ]
    if compact:
        notes.append('Outer nodes are the highest-degree proteins.')
    if m < n:
        notes.append(f'{n - m:,} proteins outside the Top {m} are omitted.')
    if len(edges) < full_induced_count:
        notes.append(f'{full_induced_count - len(edges):,} lower-ranked edges omitted.')
    if mismatch:
        notes.append(f'{mismatch} degrees recalculated from retained edges.')
    if invalid_nodes or invalid_edges:
        notes.append(f'{invalid_nodes} invalid node and {invalid_edges} invalid edge records excluded.')
    if below_threshold:
        notes.append(f'{below_threshold} edges below threshold excluded.')
    if duplicates:
        notes.append(f'{duplicates} duplicate edge records merged by maximum score.')
    finish(fig, stem, ' '.join(notes))


def _barycentric_order(order, neighbors, opposite):
    positions = {value: i for i, value in enumerate(opposite)}
    fallback = len(positions) + 1

    def key(value):
        indices = [positions[u] for u in neighbors.get(value, ()) if u in positions]
        return sum(indices) / len(indices) if indices else fallback

    return sorted(order, key=key)


def _crossing_count(left, right, neighbors):
    positions = {value: i + 1 for i, value in enumerate(right)}
    tree = [0] * (len(right) + 1)
    crossings = 0
    inserted = 0
    for value in left:
        indices = [positions[u] for u in neighbors.get(value, ()) if u in positions]
        for index in indices:
            total = 0
            j = index
            while j:
                total += tree[j]
                j -= j & -j
            crossings += inserted - total
        for index in indices:
            j = index
            while j < len(tree):
                tree[j] += 1
                j += j & -j
            inserted += 1
    return crossings


def _target_order(genes, compounds, pathways, gene_compounds, gene_pathways):
    cpos = {c: i / max(1, len(compounds) - 1) for i, c in enumerate(compounds)}
    ppos = {p: i / max(1, len(pathways) - 1) for i, p in enumerate(pathways)}

    def key(gene):
        left = [cpos[c] for c in gene_compounds.get(gene, ()) if c in cpos]
        right = [ppos[p] for p in gene_pathways.get(gene, ()) if p in ppos]
        if not right:
            return (1, sum(left) / len(left) if left else 1.)
        values = [sum(right) / len(right)]
        if left and len(compounds) > 1:
            values.append(sum(left) / len(left))
        return (0, sum(values) / len(values))

    return sorted(genes, key=key)


def _optimize_pathways(genes, compounds, pathways, compound_links,
                       pathway_links, gene_compounds, gene_pathways):
    best_score = None
    best = (genes[:], compounds[:], pathways[:])
    link_count = sum(map(len, compound_links.values())) + sum(map(len, pathway_links.values()))
    trials = 12 if link_count <= 160 else 5 if link_count <= 500 else 2
    iterations = 10 if link_count <= 160 else 6
    rng = np.random.default_rng(0)

    for trial in range(trials):
        gs = genes[:] if trial == 0 else list(rng.permutation(genes))
        cs = compounds[:]
        ps = pathways[:]
        previous = None
        for _ in range(iterations):
            cs = _barycentric_order(cs, compound_links, gs)
            ps = _barycentric_order(ps, pathway_links, gs)
            gs = _target_order(gs, cs, ps, gene_compounds, gene_pathways)
            state = (tuple(gs), tuple(cs), tuple(ps))
            if state == previous:
                break
            previous = state
            score = (
                _crossing_count(cs, gs, compound_links)
                + _crossing_count(ps, gs, pathway_links)
            )
            if best_score is None or score < best_score:
                best_score = score
                best = (gs[:], cs[:], ps[:])
            if best_score == 0:
                return best
    return best


def _pathway_records(ctx, gene_set):
    records = {}
    invalid = 0
    conflicts = set()
    for row in ctx.terms or []:
        if _clean(row.get('category')).upper() != 'KEGG':
            continue
        pathway = _clean(row.get('ID'))
        fdr = _number(row.get('FDR'))
        if fdr is not None and fdr >= ctx.fdr:
            continue
        count = _integer(row.get('count'))
        members = _members(row.get('genes'))
        description = _clean(row.get('description')) or pathway
        if (
            not pathway or fdr is None or not 0 <= fdr <= 1
            or not members or count != len(members)
            or not set(members).issubset(gene_set)
        ):
            invalid += 1
            continue
        if pathway in conflicts:
            invalid += 1
            continue
        record = {
            'ID': pathway,
            'description': description,
            'count': count,
            'FDR': fdr,
            'genes': members
        }
        if pathway in records:
            old = records[pathway]
            if (
                old['count'] != count or old['FDR'] != fdr
                or set(old['genes']) != set(members)
                or old['description'] != description
            ):
                del records[pathway]
                conflicts.add(pathway)
                invalid += 2
            continue
        records[pathway] = record
    return records, invalid


def _pathway_selection(records, top, highlight):
    ordered = sorted(
        records,
        key=lambda p: (records[p]['FDR'], -records[p]['count'], p)
    )
    limit = min(len(ordered), max(1, int(top)), 32)
    selected = ordered[:limit]
    forced = False
    if highlight in records and highlight not in selected:
        selected[-1] = highlight
        forced = True
    return selected, forced


def _select_targets(genes, selected, records, full_gene_links,
                    gene_compounds, limit):
    if len(genes) <= limit:
        return genes[:], selected[:]

    rank = {g: i for i, g in enumerate(genes)}
    ordered_paths = selected[:]
    selected_genes = set()
    active_paths = []
    unmatched = [g for g in genes if not full_gene_links.get(g)]
    reserve = min(len(unmatched), max(1, limit // 5))
    available = limit - reserve

    for pathway in ordered_paths:
        members = records[pathway]['genes']
        if len(selected_genes) >= available:
            break
        candidates = [g for g in members if g not in selected_genes]
        if not candidates:
            active_paths.append(pathway)
            continue
        candidates.sort(key=lambda g: (
            -len(full_gene_links.get(g, ())),
            -len(gene_compounds.get(g, ())), rank[g], g
        ))
        if not selected_genes.intersection(members):
            selected_genes.add(candidates[0])
        active_paths.append(pathway)

    selected_genes.update(unmatched[:reserve])
    remainder = sorted(
        (g for g in genes if g not in selected_genes),
        key=lambda g: (
            -len(full_gene_links.get(g, ())),
            -len(gene_compounds.get(g, ())), rank[g], g
        )
    )
    selected_genes.update(remainder[:max(0, limit - len(selected_genes))])
    kept = [g for g in genes if g in selected_genes]
    active_paths = [
        p for p in selected if selected_genes.intersection(records[p]['genes'])
    ]
    return kept, active_paths


def _positions(items, top, bottom):
    if not items:
        return {}
    if len(items) == 1:
        return {items[0]: (top + bottom) / 2}
    return dict(zip(items, np.linspace(top, bottom, len(items))))


def _pathway_colors():
    return [
        '#326595', '#25877E', '#9460A4', '#BD643F',
        '#567C42', '#A44D70', '#467DAB', '#7663AC',
        '#14888E', '#AA762A', '#526F92', '#A35D54',
        '#617F65', '#875481'
    ]


def draw_pathways(ctx):
    code = '08'
    stem = 'Fig08_Pathways'
    title = 'Compound–target–pathway network'
    if not ctx.has_enrichment:
        return ctx.empty(code, stem, title, 'Enrichment results are unavailable.')

    genes = list(dict.fromkeys(
        gene for value in (ctx.genes or []) if (gene := _symbol(value))
    ))
    if not genes:
        return ctx.empty(code, stem, title, 'No shared target genes are available.')

    threshold = _number(ctx.fdr)
    if threshold is None or not 0 < threshold <= 1:
        return ctx.empty(code, stem, title, 'A valid enrichment FDR threshold is unavailable.')

    gene_set = set(genes)
    records, invalid_terms = _pathway_records(ctx, gene_set)
    if not records:
        reason = (
            'No valid KEGG records with consistent target membership are available.'
            if invalid_terms else
            f'No KEGG pathways meet the FDR < {threshold:g} criterion.'
        )
        return ctx.empty(code, stem, title, reason)

    compound_genes = defaultdict(set)
    all_gene_compounds = defaultdict(set)
    invalid_traces = 0
    for row in ctx.traces or []:
        compound = _compound(row.get('compound'))
        gene = _symbol(row.get('symbol'))
        if not compound or not gene or gene not in gene_set:
            invalid_traces += 1
            continue
        compound_genes[compound].add(gene)
        all_gene_compounds[gene].add(compound)

    if not compound_genes:
        return ctx.empty(
            code, stem, title,
            'No traceable compound–target associations are available.'
        )

    highlight = _clean(ctx.highlight)
    selected, forced = _pathway_selection(records, 32, highlight)
    if highlight in selected:
        selected = [highlight] + [p for p in selected if p != highlight]

    full_gene_links = defaultdict(list)
    for pathway in selected:
        for gene in records[pathway]['genes']:
            full_gene_links[gene].append(pathway)

    kept_genes, selected = _select_targets(
        genes, selected, records, full_gene_links,
        all_gene_compounds, limit=36
    )
    kept_set = set(kept_genes)
    if not selected:
        return ctx.empty(
            code, stem, title,
            'No KEGG memberships can be displayed for the selected targets.'
        )

    candidate_compounds = sorted(
        (c for c in compound_genes if compound_genes[c] & kept_set),
        key=lambda c: (-len(compound_genes[c] & kept_set), c)
    )
    compound_limit = 24
    if len(candidate_compounds) > compound_limit:
        uncovered = set(kept_genes)
        compounds = []
        remaining = set(candidate_compounds)
        while remaining and len(compounds) < compound_limit:
            chosen = min(
                remaining,
                key=lambda c: (
                    -len(compound_genes[c] & uncovered),
                    -len(compound_genes[c] & kept_set), c
                )
            )
            compounds.append(chosen)
            remaining.remove(chosen)
            uncovered.difference_update(compound_genes[chosen])
    else:
        compounds = candidate_compounds

    if not compounds:
        return ctx.empty(
            code, stem, title,
            'No traceable compounds are linked to the displayed targets.'
        )

    compound_links = {
        c: [g for g in kept_genes if g in compound_genes[c]]
        for c in compounds
    }
    pathway_links = {
        p: [g for g in records[p]['genes'] if g in kept_set]
        for p in selected
    }
    gene_compounds = {g: [] for g in kept_genes}
    gene_pathways = {g: [] for g in kept_genes}
    for compound, targets in compound_links.items():
        for gene in targets:
            gene_compounds[gene].append(compound)
    for pathway, targets in pathway_links.items():
        for gene in targets:
            gene_pathways[gene].append(pathway)

    gs, cs, ps = _optimize_pathways(
        kept_genes, compounds, selected,
        compound_links, pathway_links, gene_compounds, gene_pathways
    )
    from_complex={r['symbol'] for r in ctx.traces if int(r['complex']) and r['compound'] in cs and r['symbol'] in gs}

    total_compounds = len(compound_genes)
    total_targets = len(genes)
    total_terms = len(records)
    total_cp = sum(len(v) for v in compound_genes.values())
    total_gp = sum(r['count'] for r in records.values())
    shown_cp = sum(map(len, compound_links.values()))
    shown_gp = sum(map(len, pathway_links.values()))
    truncated_genes = len(gs) < total_targets
    truncated_compounds = len(cs) < total_compounds
    truncated_terms = len(ps) < total_terms
    truncated = truncated_genes or truncated_compounds or truncated_terms
    partial_counts = any(len(pathway_links[p]) != records[p]['count'] for p in ps)

    if truncated:
        scope = (
            f'Top subnetwork    ·    {len(cs)}/{total_compounds} compounds'
            f'    ·    {len(gs)}/{total_targets} targets'
            f'    ·    {len(ps)}/{total_terms} KEGG pathways'
            f'    ·    FDR < {threshold:g}'
        )
    else:
        scope = (
            f'{len(cs)} {"compound" if len(cs) == 1 else "compounds"}'
            f'    ·    {len(gs)} shared target{"s" if len(gs)!=1 else ""}'
            f'    ·    {shown_gp} gene–pathway link{"s" if shown_gp!=1 else ""}'
            f'    ·    {len(ps)} KEGG pathway{"s" if len(ps)!=1 else ""} with FDR < {threshold:g}'
        )

    project = _clean(ctx.title)
    subtitle = f'{project}    ·    {scope}' if project else scope

    w = 16.
    h = max(
        6.8,
        3.05 + .435 * max(0, len(gs) - 1),
        3.05 + .415 * max(0, len(ps) - 1),
        3.05 + .50 * max(0, len(cs) - 1)
    )
    h = min(18.5, h)
    fig = frame(code, title, subtitle, w=w, h=h)
    ax = _canvas(fig, w, h)

    header_y = h - 1.44
    rule_y = h - 1.68
    top_y = h - 1.94
    bottom_y = .98
    gy = _positions(gs, top_y - .08, bottom_y + .14)
    py = _positions(ps, top_y, bottom_y)
    cy = _positions(cs, top_y - .10, bottom_y + .12)

    single = len(cs) == 1
    compound_x = 1.02 if single else 1.17
    tx = 3.28 if single else 3.68
    cx, fx = 13.84, 15.36
    target_half = .51
    compound_half = .38 if single else .75

    descriptions = {p: records[p]['description'] for p in ps}
    name_width = max(
        _fit_width(descriptions[p], 13.2, p == highlight)
        for p in ps
    )
    count_width = max(
        .55,
        max(_fit_width(str(records[p]['count']), 13., p == highlight) for p in ps)
    )
    name_right = cx - count_width - .20
    px = max(tx + 2.05, min(8.50, name_right - name_width))
    available_name = name_right - px

    if single:
        compound_heading = 'Compound'
    else:
        compound_heading = 'Compounds'
    for x, text, ha, width in [
        (compound_x, compound_heading, 'center', 1.65),
        (tx, 'Target', 'center', 1.35),
        (px, 'KEGG pathway', 'left', available_name),
        (cx, 'Count', 'right', .92),
        (fx, 'FDR', 'right', 1.25)
    ]:
        _label(ax, x, header_y, text, 13, INK, True, ha, width=width)
    ax.plot([.48, 15.55], [rule_y] * 2, color=GRID, lw=1)

    palette = _pathway_colors()
    gene_colors = {g: palette[i % len(palette)] for i, g in enumerate(gs)}
    cp_alpha = .75 if shown_cp <= 55 else max(.20, .75 * math.sqrt(55 / shown_cp))
    gp_alpha = .70 if shown_gp <= 85 else max(.16, .70 * math.sqrt(85 / shown_gp))
    cp_width = 1.45 if shown_cp <= 90 else 1.05
    gp_width = 1.48 if shown_gp <= 120 else 1.02

    for gene in gs:
        y = gy[gene]
        color = gene_colors[gene]
        for compound in gene_compounds[gene]:
            _curve(
                ax, compound_x + compound_half - .01, cy[compound],
                tx - target_half, y, color, cp_width, cp_alpha
            )
        for pathway in gene_pathways[gene]:
            _curve(
                ax, tx + target_half, y,
                px - .19, py[pathway], color, gp_width, gp_alpha
            )

    for gene in gs:
        y = gy[gene]
        color = gene_colors[gene]
        ax.add_patch(FancyBboxPatch(
            (tx - target_half, y - .173), 2 * target_half, .346,
            boxstyle='round,pad=.018,rounding_size=.075',
            fc='white', ec=color, lw=1.45, zorder=4
        ))
        _label(
            ax, tx, y, gene+('*' if gene in from_complex else ''), 11.5, INK, True, 'center',
            width=2 * target_half - .09
        )

    for compound in cs:
        y = cy[compound]
        if single:
            alias = _clean(ctx.short) if total_compounds == 1 else ''
            display = alias or compound
            if _fit_width(display, 13, True) <= .96:
                ax.add_patch(Circle(
                    (compound_x, y), .38, fc=INK,
                    ec='white', lw=1.3, zorder=4
                ))
                _label(
                    ax, compound_x, y, display, 13, 'white',
                    True, 'center', width=.66
                )
            else:
                box_half = .71
                ax.add_patch(FancyBboxPatch(
                    (compound_x - box_half, y - .225),
                    2 * box_half, .45,
                    boxstyle='round,pad=.018,rounding_size=.11',
                    fc=INK, ec='white', lw=1.3, zorder=4
                ))
                _label(
                    ax, compound_x, y, display, 12.5, 'white',
                    True, 'center', width=2 * box_half - .11
                )
        else:
            ax.add_patch(FancyBboxPatch(
                (compound_x - compound_half, y - .19),
                2 * compound_half, .38,
                boxstyle='round,pad=.018,rounding_size=.085',
                fc=INK, ec='white', lw=1.2, zorder=4
            ))
            _label(
                ax, compound_x, y, compound, 11.5, 'white',
                True, 'center', width=2 * compound_half - .10
            )

    for pathway in ps:
        record = records[pathway]
        y = py[pathway]
        hit = pathway == highlight
        color = PURPLE if hit else INK
        ax.add_patch(Circle(
            (px - .19, y), .075 if hit else .052,
            fc=color if hit else MUTED, ec='white', lw=.6, zorder=4
        ))
        _label(
            ax, px, y, descriptions[pathway], 13.2, color, hit,
            width=available_name
        )
        _label(
            ax, cx, y, record['count'], 13., color, hit,
            'right', width=count_width + .04
        )
        _label(
            ax, fx, y, f"{record['FDR']:.2e}", 12.7, color, hit,
            'right', width=1.27
        )

    notes = []
    if from_complex:
        notes.append('* Includes a complex-level prediction.')
    if truncated_terms:
        if forced:
            notes.append('Pathways ranked by FDR with the highlighted term retained.')
        else:
            notes.append('Pathways selected by lowest FDR.')
    if truncated_genes:
        notes.append('Targets selected by pathway coverage with unmatched targets retained where possible.')
    if truncated_compounds:
        notes.append('Compounds selected by displayed target coverage.')
    if truncated:
        notes.append(
            f'Shown links: {shown_cp}/{total_cp} compound–target and '
            f'{shown_gp}/{total_gp} target–pathway.'
        )
    if partial_counts:
        notes.append('Count reports full enrichment membership.')
    unmatched = [g for g in gs if not gene_pathways[g]]
    if unmatched:
        if len(unmatched) <= 3:
            names = ', '.join(unmatched)
            verb = 'has' if len(unmatched) == 1 else 'have'
            notes.append(f'{names} {verb} no match among displayed pathways.')
        else:
            notes.append(f'{len(unmatched)} targets have no displayed pathway match.')
    no_compound = [g for g in gs if not gene_compounds[g]]
    if no_compound:
        notes.append(f'{len(no_compound)} targets have no displayed compound link.')
    if highlight in ps:
        notes.append(f'Purple text marks {descriptions[highlight]} ({highlight}).')
    elif highlight:
        notes.append(f'{highlight} is absent from the displayed eligible pathways.')
    if invalid_terms:
        notes.append(f'{invalid_terms} inconsistent KEGG records excluded.')
    if invalid_traces:
        notes.append(f'{invalid_traces} invalid trace records excluded.')
    if not notes:
        notes.append('Curves show recorded compound–target associations and KEGG gene membership.')
    finish(fig, stem, ' '.join(notes))
