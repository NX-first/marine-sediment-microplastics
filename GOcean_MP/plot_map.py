"""Plot the global sediment abundance scenario and its geographic support.

Run python plot_map.py GOcean_MP_Abundance.csv Global_MP_map.png
Requires numpy, pandas and matplotlib. The input CSV provides all geography.
"""
from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.font_manager import fontManager


def earth(lon, lat):
    """Equal Earth projection on the unit sphere, central meridian 0 degrees."""
    a, b, c, d = 1.340264, -0.081106, 0.000893, 0.003796
    lam, phi = np.deg2rad(lon), np.deg2rad(lat)
    t = np.arcsin(np.sqrt(3) / 2 * np.sin(phi))
    x = 2 * np.sqrt(3) * lam * np.cos(t) / (3 * (a + 3 * b * t**2 + 7 * c * t**6 + 9 * d * t**8))
    y = t * (a + b * t**2 + c * t**6 + d * t**8)
    return x, y


def figure(src, output, dpi):
    cols = ['lon_w', 'lat_s', 'ocean_area_m2', 'R4_ocean', 'MP_valid', 'MP_rep_items_kg',
            'MP_distance_km', 'MP_method_km', 'MP_polar', 'MP_near_obs']
    g = pd.read_csv(src, usecols=cols)
    assert not g.duplicated(['lon_w', 'lat_s']).any()
    ocean = g.loc[g.R4_ocean == 1]
    data = ocean.loc[ocean.MP_valid == 1]
    empty = ocean.loc[ocean.MP_valid == 0]
    assert data[cols].notna().all().all() and data.ocean_area_m2.min() > 0
    assert ((data.MP_distance_km <= 500) == (data.MP_near_obs == 1)).all()
    assert ((data.lat_s.add(.5).abs() >= 81) == (data.MP_polar == 1)).all()
    weights = data.ocean_area_m2.to_numpy() / data.ocean_area_m2.sum()
    close_pct = 100 * weights[data.MP_distance_km.le(500)].sum()
    same_pct = 100 * weights[data.MP_method_km.le(500)].sum()
    covered_pct = data.ocean_area_m2.sum() / ocean.ocean_area_m2.sum() * 100
    typical = np.average(data.MP_rep_items_kg, weights=weights)
    colors1 = ['#163361', '#205884', '#21849D', '#6AB4BF', '#B8DCD6',
               '#F6E5AC', '#EFBE69', '#DB8743', '#B64D36', '#7D293B']
    edges1 = [150, 160, 170, 180, 190, 195, 200, 210, 230]
    colors2 = ['#057369', '#B2DCCF', '#D6E8EE', '#B8CDE2',
               '#94A8CE', '#757DB5', '#645693', '#483365', '#2E1D45']
    edges2 = [500, 1000, 1500, 2000, 2500, 3000, 3500, 4000]
    ink, muted, accent, line = '#142D41', '#405968', '#00685F', '#BFCED4'
    land, missing = '#EEEDE7', '#75838A'
    fonts = {f.name for f in fontManager.ttflist}
    sans = 'Segoe UI' if 'Segoe UI' in fonts else 'DejaVu Sans'
    title = 'Georgia' if 'Georgia' in fonts else 'DejaVu Serif'
    W, H = 14.60, 13.82
    fig = plt.figure(figsize=(W, H), facecolor='white', dpi=dpi)

    def text(x, y, s, size=11, color=ink, bold=False, align='left', family=sans):
        fig.text(x / W, 1 - y / H, s, va='center', ha=align,
                 fontsize=size, fontfamily=family, fontweight='bold' if bold else 'normal', color=color)

    def rule(x, y, x2, color=line, lw=.8):
        fig.add_artist(Line2D([x/W, x2/W], [1-y/H, 1-y/H], color=color, lw=lw))

    def box(x, y, w, h, color, border='none'):
        fig.add_artist(Rectangle((x/W, 1-(y+h/2)/H), w/W, h/H,
                                 transform=fig.transFigure, fc=color, ec=border, lw=.65))

    def plot_layer(y, column, edges, colors):
        bins = np.searchsorted(edges, data[column].to_numpy(), side='left')
        # Do not interpolate across land, masked cells or grid boundaries.
        arr = np.zeros((180, 360), dtype=np.uint8)
        for points, ids in [(empty, 1), (data, bins+2)]:
            rows = points.lat_s.astype(int).to_numpy() + 90
            cols = points.lon_w.astype(int).to_numpy() + 180
            arr[rows, cols] = ids
        X, Y = earth(*np.meshgrid(np.arange(-180, 181), np.arange(-90, 91)))
        width = 9.98
        height = width * Y.max() / X.max()
        ax = fig.add_axes([.63/W, 1-(y+height)/H, width/W, height/H])
        ax.pcolormesh(X, Y, arr, shading='flat', cmap=ListedColormap([land, missing] + colors),
                      vmin=-.5, vmax=len(colors)+1.5, linewidth=0, antialiased=False)
        p = np.linspace(-90, 90, 361)
        l = np.linspace(-180, 180, 721)
        for lon in range(-180, 181, 60):
            boundary = abs(lon) == 180
            ax.plot(*earth(np.full_like(p, lon), p), lw=.6 if boundary else .39,
                    color=ink, alpha=.47 if boundary else .20, clip_on=False)
        for lat in range(-90, 91, 30):
            boundary = abs(lat) == 90
            ax.plot(*earth(l, np.full_like(l, lat)), lw=.6 if boundary else .39,
                    color=ink, alpha=.47 if boundary else .20, clip_on=False)
            if not boundary:
                label = f"{abs(lat)}°" + ('N' if lat > 0 else 'S' if lat < 0 else '')
                ax.annotate(label, earth(-180, lat), xytext=(-9, 0), textcoords='offset points',
                            va='center', ha='right', fontsize=9, color=muted, family=sans)
        for lat in (-81, 81):
            ax.plot(*earth(l, np.full_like(l, lat)), lw=.82, color=ink, ls=(0, (4, 3)), alpha=.85)
        for lon in range(-120, 121, 60):
            label = f"{abs(lon)}°" + ('E' if lon > 0 else 'W' if lon < 0 else '')
            ax.annotate(label, earth(lon, -90), xytext=(0, -4), textcoords='offset points',
                        va='top', ha='center', fontsize=9, color=muted, family=sans)
        ax.set_xlim(X.min(), X.max())
        ax.set_ylim(Y.min(), Y.max())
        ax.axis('off')
        return np.bincount(bins, weights=weights, minlength=len(colors))*100

    def legend(y, edges, colors, values, units, summary):
        x, x2 = 11.02, W-.42
        text(x, y+.09, units, 11, ink, True)
        text(x2, y+.09, 'Wet area', 11, ink, True, 'right')
        rule(x, y+.30, x2)
        inc = 3.27 / len(values)
        for i, (v, color) in enumerate(zip(values, colors)):
            yy = y+.31+(i+.5)*inc
            if i == 0:
                label = f"≤ {edges[0]:,}"
            elif i == len(values)-1:
                label = f"> {edges[-1]:,}"
            else:
                label = f"{edges[i-1]:,}–{edges[i]:,}"
            box(x, yy, .29, .205, color)
            text(x+.41, yy, label, 11.3)
            box(x+1.63, yy, .75, .10, '#EDF0F0')
            box(x+1.63, yy, .75*v/40, .10, color)
            text(x2, yy, f'{v:.1f}%', 11.3, ink, False, 'right')
        rule(x, y+3.62, x2)
        for j, (s, bold) in enumerate(summary):
            text(x, y+3.89+.277*j, s, 11.0, accent if bold else muted, bold)

    text(.42, .37, 'Microplastics in marine sediments', 23.5, ink, True, family=title)
    text(W-.42, .40, 'Global 1° grid   ·   Equal Earth projection', 11.2, muted, False, 'right')
    text(.42, .81, 'Standardized micro-FTIR scenario for submerged seabed sediments. The model leaves sea name, sampling year and particle size limits unspecified.', 12.0, muted)
    rule(.42, 1.09, W-.42)
    text(.42, 1.39, 'A', 15, accent, True)
    text(.80, 1.39, 'Estimated abundance', 15, ink, True)
    text(W-.42, 1.39, f'{len(data):,} cells   ·   {covered_pct:.2f}% of reference ocean area', 11.1, muted, False, 'right')
    a = plot_layer(1.721, 'MP_rep_items_kg', edges1, colors1)
    legend(1.721, edges1, colors1, a, 'Items per dry kg', [
        (f'{typical:.1f} items per dry kg', True),
        ('Area-weighted mean across all', False),
        ('cells with estimates.', False),
        (f'Cells span {data.MP_rep_items_kg.min():.1f}–{data.MP_rep_items_kg.max():.1f} items per dry kg.', False)])
    rule(.42, 6.86, W-.42)
    text(.42, 7.16, 'B', 15, accent, True)
    text(.80, 7.16, 'Distance to the nearest training site', 15, ink, True)
    text(W-.42, 7.16, 'Great-circle distance from each cell centre, across all methods', 11.1, muted, False, 'right')
    b = plot_layer(7.49, 'MP_distance_km', edges2, colors2)
    legend(7.49, edges2, colors2, b, 'Distance (km)', [
        (f'{100-close_pct:.1f}% of mapped area', True),
        ('lies over 500 km from the nearest site.', False),
        (f'Only {same_pct:.1f}% lies within 500 km', False),
        ('of a micro-FTIR site.', False)])
    # The footer is placed below the graticule labels.
    rule(.42, 12.66, W-.42)
    box(.43, 12.89, .20, .14, land, '#ABB4B6')
    text(.72, 12.89, 'Outside the ocean mask', 10.3)
    box(3.03, 12.89, .20, .14, missing)
    text(3.32, 12.89, f'No estimate for {len(empty):,} cells with sparse inputs or no wet pixel', 10.3)
    fig.add_artist(Line2D([9.27/W, 9.63/W], [1-12.89/H]*2, color=ink, lw=.9, ls=(0, (4, 3))))
    text(9.73, 12.89, 'Polar extrapolation beyond 81° N or S', 10.3)
    text(.42, 13.20, 'Area shares cover cells with estimates. Proximity within 500 km does not establish accuracy. Interpret estimates far from observations and in polar waters with caution.', 10.7, muted)
    # Read the companion validation summary when present. The CSV alone cannot recover
    # withheld observations, so the standalone figure uses the archived reference check.
    summary_file = src.with_name('summary.json')
    if summary_file.exists():
        reference = json.loads(summary_file.read_text(encoding='utf-8'))
        assert reference['n_valid'] == len(data)
        check = reference['matched_grid']
    else:
        if len(data) != 44212 or not np.isclose(typical, 188.5341290461521):
            raise ValueError('Place the matching summary.json beside the grid CSV to report the holdout check.')
        check = dict(n=58, log_r2=0.06816978140451169)
    text(.42, 13.525, f"With a log R² of {check['log_r2']:.3f} across {check['n']} matched holdout cells, this scenario provides too little evidence to identify pollution hotspots.", 11.4, ink, True)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=dpi, facecolor='white', metadata={'Title': 'Microplastics in marine sediments'})
    plt.close(fig)
    print(f'Wrote {output} at {dpi} dpi. Mapped cells: {len(data):,}. Missing wet cells: {len(empty):,}.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='GOcean_MP_Abundance.csv')
    parser.add_argument('output', type=Path, nargs='?', default=Path('Global_MP_map.png'))
    parser.add_argument('--dpi', type=int, default=300)
    args = parser.parse_args()
    figure(args.input, args.output, args.dpi)
