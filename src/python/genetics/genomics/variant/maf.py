from .variant_utils import load_df_from_plink_variant
import numpy as np
import pandas as pd
from infra.utils.io import load_df_from_space_sep, save_df_to_tsv, save_thresholds
from infra.utils.graph import (
    local_xy_density,
    plot_distribution_with_stats,
    plot_faceted_multi_line_series,
    plot_hexbin_density,
    plot_multi_line_series,
    plot_scatter_continuous_color,
)

def ana_minor_allele_frequency(
    input_file="/data1/dazheng_tusr1/vmap4.VCF.v1/chr002.maf.rm_germ_dup.afreq", 
    output_prefix="maf_dist_rm_germ_dup",
    ranges=None,
):
    # 1. Read Data
    df = load_df_from_plink_variant(input_file)
    if df is None: return

    # 2. Calculate MAF
    if 'ALT_FREQS' in df.columns:
        df['MAF'] = df['ALT_FREQS'].apply(lambda x: x if x <= 0.5 else 1 - x)
    else:
        col = 'ALT_FREQS' if 'ALT_FREQS' in df.columns else 'AF'
        if col in df.columns:
             df['MAF'] = df[col].apply(lambda x: x if x <= 0.5 else 1 - x)
        else:
             print("Error: Could not find ALT_FREQS or AF column")
             return

    # 3. Save Calculated Data
    save_df_to_tsv(df, f"{output_prefix}.info.tsv")

    # 4. Calculate Stats & Save
    df_sub = df[df['MAF'] <= 0.01].copy()
    mean_maf_all = df['MAF'].mean()
    median_maf_all = df['MAF'].median()
    
    stats_dict = {
        'Total_Variants': len(df),
        'Variants_MAF_le_0.01': len(df_sub),
        'Percent_MAF_le_0.01': (len(df_sub) / len(df)) * 100,
        'Global_Mean_MAF': mean_maf_all,
        'Global_Median_MAF': median_maf_all
    }
    save_thresholds(stats_dict, f"{output_prefix}.th.tsv")
    print(stats_dict)

    # 5. Plotting
    maf = df['MAF'].to_numpy(dtype=np.float64)
    if ranges:
        _plot_maf_range_panels(
            maf=maf,
            output_prefix=output_prefix,
            mean_maf=mean_maf_all,
            median_maf=median_maf_all,
            ranges=ranges,
        )
    else:
        _plot_maf_distribution_panels(
            maf=maf,
            output_prefix=output_prefix,
            mean_maf=mean_maf_all,
            median_maf=median_maf_all,
        )


def _plot_maf_distribution_panels(maf, output_prefix, mean_maf, median_maf):
    """
    Draw the four standard MAF distribution panels.

    Panels mirror the original ``ana_minor_allele_frequency`` output:
    0-0.01 linear, 0-0.01 log y, 0-0.05 linear, and 0-0.5 log y.
    """
    df_maf = pd.DataFrame({'MAF': maf})
    df_sub = df_maf[df_maf['MAF'] <= 0.01]
    df_sub_05 = df_maf[df_maf['MAF'] <= 0.05]

    # Common Thresholds
    thresh_lines = [
        {'value': 0.001, 'label': 'Threshold 0.001', 'color': '#55a868', 'linestyle': '--'},
        {'value': 0.005, 'label': 'Threshold 0.005', 'color': '#c44e52', 'linestyle': '--'}
    ]

    # Plot 1: 0-0.01 Linear
    plot_distribution_with_stats(
        data=df_sub, col='MAF',
        title='Distribution of Minor Allele Frequency (0-0.01) - Linear Scale',
        filename=f"{output_prefix}.dist.0.01.linear.png",
        x_label='MAF', y_label='Count of Variants',
        bins=100,
        mean_val=mean_maf, median_val=median_maf,
        thresholds=thresh_lines,
        xlim=(0, 0.01)
    )

    # Plot 2: 0-0.01 Log
    plot_distribution_with_stats(
        data=df_sub, col='MAF',
        title='Distribution of Minor Allele Frequency (0-0.01) - Log Scale',
        filename=f"{output_prefix}.dist.0.01.log.png",
        x_label='MAF', y_label='Count of Variants',
        bins=100,
        log_scale=True,
        mean_val=mean_maf, median_val=median_maf,
        thresholds=thresh_lines,
        xlim=(0, 0.01)
    )

    # Plot 3: 0-0.5 Log (Full Range)
    plot_distribution_with_stats(
        data=df_maf, col='MAF',
        title='Distribution of Minor Allele Frequency (0-0.5) - Log Scale',
        filename=f"{output_prefix}.dist.0.5.log.png",
        x_label='MAF', y_label='Count of Variants',
        bins=500,
        log_scale=True,
        mean_val=mean_maf, median_val=median_maf,
        xlim=(0, 0.5)
    )

    # Plot 4: 0-0.05 Linear
    plot_distribution_with_stats(
        data=df_sub_05, col='MAF',
        title='Distribution of Minor Allele Frequency (0-0.05)',
        filename=f"{output_prefix}.dist.0.05.linear.png",
        x_label='MAF', y_label='Count of Variants',
        bins=200,
        mean_val=mean_maf, median_val=median_maf,
        thresholds=[{'value': 0.01, 'label': 'Threshold 0.01', 'color': 'red', 'linestyle': '--'}],
        xlim=(0, 0.05)
    )


def _maf_bound_token(upper) -> str:
    """Stable filename token for a MAF window upper bound (0.01, 0.1, 0.5)."""
    return f"{float(upper):.6g}"


def _plot_maf_range_panels(maf, output_prefix, mean_maf, median_maf, ranges):
    """One linear MAF histogram per upper bound in ``ranges`` (window 0 to that bound)."""
    df_maf = pd.DataFrame({'MAF': maf})
    for upper in ranges:
        bound = float(upper)
        token = _maf_bound_token(bound)
        sub = df_maf[df_maf['MAF'] <= bound]
        # An empty slice (for example 0-0.01 on a MAF >= 0.05 panel) still has to
        # draw. Pass the full table and let the xlim bins come out empty.
        data = sub if len(sub) else df_maf
        if bound <= 0.01:
            thresholds = [
                {'value': 0.001, 'label': 'Threshold 0.001', 'color': '#55a868', 'linestyle': '--'},
                {'value': 0.005, 'label': 'Threshold 0.005', 'color': '#c44e52', 'linestyle': '--'},
            ]
            bins = 100
        elif bound <= 0.1:
            thresholds = [
                {'value': 0.01, 'label': 'Threshold 0.01', 'color': '#c44e52', 'linestyle': '--'},
                {'value': 0.05, 'label': 'Threshold 0.05', 'color': '#55a868', 'linestyle': '--'},
            ]
            bins = 200
        else:
            thresholds = [
                {'value': 0.05, 'label': 'Threshold 0.05', 'color': '#55a868', 'linestyle': '--'},
            ]
            bins = 250
        plot_distribution_with_stats(
            data=data,
            col='MAF',
            title=f'Distribution of Minor Allele Frequency (0-{token})',
            filename=f"{output_prefix}.dist.{token}.linear.png",
            x_label='MAF',
            y_label='Count of Variants',
            bins=bins,
            mean_val=mean_maf,
            median_val=median_maf,
            thresholds=thresholds,
            xlim=(0, bound),
        )


def _site_maf_from_afreq_series(raw):
    """
    Convert an ``ALT_FREQS`` column to per-site MAF.

    Biallelic rows parse directly; multiallelic rows carry comma-separated ALT
    frequencies and are reduced to the smallest allele frequency at the site,
    taking the reference frequency ``1 - sum(ALT)`` into account.
    """
    values = np.array(
        pd.to_numeric(raw, errors='coerce').to_numpy(dtype=np.float64), copy=True
    )
    multi = np.isnan(values)
    if multi.any():
        idx = np.flatnonzero(multi)
        texts = raw.to_numpy()[idx]
        for pos, text in zip(idx, texts):
            freqs = np.array([float(x) for x in str(text).split(',') if x], dtype=np.float64)
            if freqs.size:
                values[pos] = min(float(freqs.min()), max(1.0 - float(freqs.sum()), 0.0))
    return values


def load_maf_obs_from_afreq(afreq_path, chunksize=5_000_000):
    """
    Stream a PLINK2 ``.afreq`` table and return ``(MAF, OBS_CT)`` arrays.

    Only the frequency and allele-count columns are read, in chunks, and
    monomorphic sites (MAF 0) are dropped. ``OBS_CT`` is the number of observed
    alleles at the site, so ``MAF * OBS_CT`` is the minor allele copy count.
    """
    header = pd.read_csv(afreq_path, sep='\t', nrows=0)
    freq_col = next((c for c in ('ALT_FREQS', 'AF', 'MAF') if c in header.columns), None)
    if freq_col is None:
        print(f"[Warning] No ALT_FREQS/AF/MAF column in {afreq_path}")
        return np.empty(0, dtype=np.float64), np.empty(0, dtype=np.float64)
    if freq_col == 'MAF':
        # ``*.variant.maf.info.tsv`` stores MAF through ``save_df_to_tsv``, which
        # rounds to 4 decimals. At MAF ~1e-4 that quantises to a 1e-4 grid, so
        # ``MAF * OBS_CT`` no longer reconstructs the allele count. Point callers at
        # the raw ``.afreq`` instead.
        print(
            f"[Warning] {afreq_path} uses a rounded MAF column; MAC derived from it is "
            "unreliable below ~1e-3. Prefer the raw plink2 .afreq table."
        )
    obs_col = 'OBS_CT' if 'OBS_CT' in header.columns else None

    usecols = [freq_col] + ([obs_col] if obs_col else [])
    maf_parts, obs_parts = [], []
    for chunk in pd.read_csv(afreq_path, sep='\t', usecols=usecols, chunksize=chunksize):
        af = np.clip(_site_maf_from_afreq_series(chunk[freq_col]), 0.0, 1.0)
        maf = np.minimum(af, 1.0 - af)
        keep = np.isfinite(maf) & (maf > 0.0)
        if obs_col is not None:
            obs = pd.to_numeric(chunk[obs_col], errors='coerce').to_numpy(dtype=np.float64)
            keep &= np.isfinite(obs) & (obs > 0.0)
        else:
            obs = np.full(maf.shape, np.nan)
        if not keep.any():
            continue
        maf_parts.append(maf[keep])
        obs_parts.append(obs[keep])
    if not maf_parts:
        return np.empty(0, dtype=np.float64), np.empty(0, dtype=np.float64)

    maf = np.concatenate(maf_parts)
    obs = np.concatenate(obs_parts)
    print(f"[Info] {afreq_path}: {maf.size} polymorphic variant MAF values")
    return maf, obs


def load_maf_vector_from_afreq(afreq_path, chunksize=5_000_000):
    """
    Stream a PLINK2 ``.afreq`` table and return per-variant minor allele frequency.

    Only the frequency column is read, in chunks, so that pooled multi-chromosome
    tables can be summarised without materialising the full table in memory.
    """
    maf, _obs = load_maf_obs_from_afreq(afreq_path, chunksize=chunksize)
    return maf


def load_maf_vector_from_afreqs(afreq_paths, chunksize=5_000_000):
    """Concatenate minor allele frequencies from one or more ``.afreq`` tables."""
    parts = [load_maf_vector_from_afreq(p, chunksize=chunksize) for p in afreq_paths]
    parts = [p for p in parts if p.size]
    if not parts:
        return np.empty(0, dtype=np.float64)
    return np.concatenate(parts)


def load_minor_counts_from_afreqs(afreq_paths, chunksize=5_000_000):
    """
    Concatenate minor allele copy counts ``MAF * OBS_CT`` from ``.afreq`` tables.

    Rounded to the nearest integer, so the low end of the site-frequency spectrum
    is compared on allele-count classes instead of on a MAF grid whose bin width
    interacts with the discrete ``1 / (2N)`` frequencies.
    """
    parts = []
    for path in afreq_paths:
        maf, obs = load_maf_obs_from_afreq(path, chunksize=chunksize)
        if maf.size == 0:
            continue
        mc = np.rint(maf * obs).astype(np.int64)
        parts.append(mc[mc >= 1])
    if not parts:
        return np.empty(0, dtype=np.int64)
    return np.concatenate(parts)



def plot_maf_vs_an_scatter(
    afreq_paths,
    output_prefix,
    **kwargs,
):
    """Load ``(MAF, AN)`` from afreq tables and draw the MAF-vs-AN companions."""
    maf, obs = load_maf_obs_from_afreqs(afreq_paths)
    plot_maf_vs_an_from_arrays(maf, obs, output_prefix, **kwargs)


def plot_maf_vs_an_from_arrays(
    maf,
    obs,
    output_prefix,
    maf_max=0.01,
    max_scatter_points=150_000,
    max_hexbin_points=3_000_000,
    seed=20261117,
    mac_guides=None,
    max_guides=6,
    title_prefix='',
):
    """
    Scatter of per-site MAF against its allele count (AN).

    MAF is ``MAC / AN``, so at fixed AN the admissible MAF values form the discrete
    ladder ``i / AN``; plotted this way each minor-allele-count class is a hyperbola
    ``AN = MAC / MAF``. Colour shows local point density in the scatter and hexbin
    point counts in the density panel, so the guides can be compared against where
    the variants actually lie.

    ``mac_guides`` defaults to ``None``, which picks 1/2/5 x 10^n class values that
    actually cross the visible window for this MAF range and AN spread. Pass an
    explicit sequence of integers to pin them.

    Writes ``{output_prefix}.scatter.png`` (reproducible subsample) and
    ``{output_prefix}.hexbin.png`` (binned, up to ``max_hexbin_points``).
    """
    if maf is None or maf.size == 0:
        print(f"[Warning] No MAF/AN values for {output_prefix}; skipping MAF vs AN plots.")
        return

    in_range = maf <= maf_max
    maf_s = maf[in_range]
    an_s = obs[in_range]
    if maf_s.size == 0:
        print(f"[Warning] No sites with MAF <= {maf_max:g} for {output_prefix}; skipping.")
        return

    an_lo = float(np.percentile(an_s, 0.5))
    an_hi = float(np.percentile(an_s, 99.5))
    print(
        f"[Info] {output_prefix}: MAF<={maf_max:g} has {maf_s.size} of {maf.size} sites; "
        f"AN p0.5/p50/p99.5 = {an_lo:.0f}/{np.median(an_s):.0f}/{an_hi:.0f}"
    )
    edges = np.linspace(0.0, maf_max, 11)
    for lo, hi in zip(edges[:-1], edges[1:]):
        band = (maf_s >= lo) & (maf_s < hi)
        if not band.any():
            print(f"   MAF {lo:.1e}-{hi:.1e}: 0 sites")
            continue
        q = np.percentile(an_s[band], [5, 50, 95])
        print(
            f"   MAF {lo:.1e}-{hi:.1e}: n={int(band.sum())} "
            f"AN p5/p50/p95 = {q[0]:.0f}/{q[1]:.0f}/{q[2]:.0f} "
            f"MAC p50 = {np.median(maf_s[band] * an_s[band]):.1f}"
        )

    rng = np.random.default_rng(seed)
    plot_df = pd.DataFrame({'MAF': maf_s, 'AN': an_s})

    def _auto_guides():
        """1/2/5 x 10^n class values whose hyperbola crosses the visible window."""
        upper = max(an_hi * maf_max, 1)
        candidates = []
        decade = 1
        while decade <= upper * 10:
            for multiplier in (1, 2, 5):
                value = multiplier * decade
                if value <= upper:
                    candidates.append(value)
            decade *= 10
        candidates = sorted(set(candidates))
        # A line for class k is on-screen when k / maf_max <= an_hi and it reaches
        # the left edge of the plot inside the y window.
        visible = [
            k for k in candidates
            if k / maf_max <= an_hi and k >= an_lo * maf_max / 200.0 * 0.9
        ]
        if len(visible) > max_guides:
            index = np.linspace(0, len(visible) - 1, max_guides).round().astype(int)
            visible = [visible[i] for i in sorted(set(index.tolist()))]
        return visible or [2]

    guide_macs = list(mac_guides) if mac_guides else _auto_guides()
    print(f"[Info] MAC guide lines: {guide_macs}")

    def _guides(n_out):
        xs = np.linspace(maf_max / 200.0, maf_max, n_out)
        specs = []
        palette = ['#c44e52', '#dd8452', '#55a868', '#4c72b0', '#8172b2', '#da8bc3']
        for i, k in enumerate(guide_macs):
            ys = k / xs
            keep = (ys >= an_lo) & (ys <= an_hi)
            if not keep.any():
                continue
            specs.append({
                'x': xs[keep],
                'y': ys[keep],
                'label': f'MAC = {k}',
                'color': palette[i % len(palette)],
                'linestyle': '--',
                'linewidth': 1.4,
            })
        return specs

    scatter_df = plot_df
    if plot_df.shape[0] > max_scatter_points:
        idx = rng.choice(plot_df.shape[0], size=max_scatter_points, replace=False)
        scatter_df = plot_df.iloc[np.sort(idx)].copy()
    # Density coloring drawn through the generic continuous-color scatter so the
    # MAC guide labels land in a legend below the axes (plot_scatter_density keeps
    # a fixed canvas and would crop that legend away).
    scatter_df['_local_density'] = local_xy_density(scatter_df['MAF'], scatter_df['AN'])
    plot_scatter_continuous_color(
        scatter_df,
        'MAF',
        'AN',
        '_local_density',
        f"{title_prefix}MAF vs allele count (scatter, {scatter_df.shape[0]:,} of {maf_s.size:,} sites)",
        f"{output_prefix}.scatter.png",
        xlabel='MAF',
        ylabel='Allele count (AN)',
        cbar_label='Local point density',
        cmap='inferno',
        center=None,
        color_pad_fraction=0.0,
        log_color=True,
        alpha=0.85,
        s=6,
        xlim=(0.0, maf_max),
        ylim=(an_lo, an_hi),
        line_overlays=_guides(400),
        sort_by_color=True,
        legend_outside=True,
        bbox_inches='tight',
    )

    hexbin_df = plot_df
    if plot_df.shape[0] > max_hexbin_points:
        idx = rng.choice(plot_df.shape[0], size=max_hexbin_points, replace=False)
        hexbin_df = plot_df.iloc[np.sort(idx)]
    plot_hexbin_density(
        hexbin_df,
        'MAF',
        'AN',
        title=f"{title_prefix}MAF vs allele count (hexbin, {hexbin_df.shape[0]:,} of {maf_s.size:,} sites)",
        filename=f"{output_prefix}.hexbin.png",
        xlabel='MAF',
        ylabel='Allele count (AN)',
        cbar_label='Site count per hexagon (log scale)',
        line_overlays=_guides(400),
        xlim=(0.0, maf_max),
        ylim=(an_lo, an_hi),
    )


def plot_mac_panels_from_arrays(
    maf,
    obs,
    output_prefix,
    mac_cap_fraction=0.01,
    max_scatter_points=150_000,
    max_hexbin_points=3_000_000,
    seed=20261118,
    title_prefix='',
):
    """
    Minor-allele-copy panels: MAC against AN, plus the MAC distribution.

    MAC is the integer ``round(MAF * AN)``, so on the MAC-vs-AN plane each class is a
    horizontal band and AN is read as horizontal spread. The y range is capped at
    ``mac_cap_fraction * AN_max`` (default 1 % of the largest allele count, i.e. the
    MAC that reaches MAF 0.01 at that panel size).

    Only polymorphic sites are covered: the loader drops MAC = 0, so sites with no
    alternate call are not part of these figures.

    Guide lines: MAC = 1 and MAC = 2 as horizontal bands, plus the MAF = 0.5 and
    ``MAF = mac_cap_fraction`` diagonals, which are the two edges that truncate the
    site cloud (MAF = 0.5 bounds the low-AN classes, the cap is the plot top).

    Writes ``{output_prefix}.mac_vs_an.{scatter,hexbin}.png`` and
    ``{output_prefix}.mac.dist{,.log}.png``.
    """
    if maf is None or maf.size == 0:
        print(f"[Warning] No MAF/AN values for {output_prefix}; skipping MAC panels.")
        return

    mac = np.rint(maf * obs).astype(np.int64)
    an = obs.astype(np.int64)
    an_max = int(an.max())
    cap = mac_cap_fraction * an_max

    counts = np.bincount(mac[mac <= 60], minlength=61)
    print(
        f"[Info] {output_prefix}: polymorphic sites={mac.size}  AN_max={an_max}  "
        f"MAC cap={cap:.1f}  sites above cap={int(np.count_nonzero(mac > cap))}"
    )
    print(f"[Info] {output_prefix}: MAC 1..10 counts={counts[1:11].tolist()}")
    if counts[1]:
        print(f"[Info] {output_prefix}: MAC1/MAC2 = {counts[1] / max(counts[2], 1):.3f}")

    rng = np.random.default_rng(seed)
    plot_df = pd.DataFrame({'AN': an, 'MAC': mac})

    guides = [
        {'x': [int(an.min()), an_max], 'y': [1, 1], 'label': 'MAC = 1',
         'color': '#c44e52', 'linestyle': '--', 'linewidth': 1.4},
        {'x': [int(an.min()), an_max], 'y': [2, 2], 'label': 'MAC = 2',
         'color': '#dd8452', 'linestyle': '--', 'linewidth': 1.4},
        # The cap is the MAF = mac_cap_fraction boundary, and MAF = 0.5 truncates the
        # low-AN classes; both explain the edges of the site cloud.
        {'x': [int(an.min()), an_max],
         'y': [mac_cap_fraction * int(an.min()), mac_cap_fraction * an_max],
         'label': f'MAF = {mac_cap_fraction:g}', 'color': '#4c72b0',
         'linestyle': '-', 'linewidth': 1.4},
        {'x': [int(an.min()), an_max],
         'y': [0.5 * int(an.min()), 0.5 * an_max],
         'label': 'MAF = 0.5', 'color': '#55a868', 'linestyle': '-',
         'linewidth': 1.4, 'zorder': 4},
    ]

    scatter_df = plot_df
    if plot_df.shape[0] > max_scatter_points:
        idx = rng.choice(plot_df.shape[0], size=max_scatter_points, replace=False)
        scatter_df = plot_df.iloc[np.sort(idx)].copy()
    scatter_df['_local_density'] = local_xy_density(scatter_df['AN'], scatter_df['MAC'])
    plot_scatter_continuous_color(
        scatter_df,
        'AN',
        'MAC',
        '_local_density',
        f"{title_prefix}MAC vs allele count (scatter, {scatter_df.shape[0]:,} of {mac.size:,} sites)",
        f"{output_prefix}.mac_vs_an.scatter.png",
        xlabel='Allele count (AN)',
        ylabel='Minor allele copy count (MAC)',
        cbar_label='Local point density',
        cmap='inferno',
        center=None,
        color_pad_fraction=0.0,
        log_color=True,
        alpha=0.8,
        s=6,
        ylim=(0.0, cap),
        line_overlays=guides,
        sort_by_color=True,
        legend_outside=True,
        bbox_inches='tight',
    )

    hexbin_df = plot_df
    if plot_df.shape[0] > max_hexbin_points:
        idx = rng.choice(plot_df.shape[0], size=max_hexbin_points, replace=False)
        hexbin_df = plot_df.iloc[np.sort(idx)]
    # MAC is an integer, so the hexagon grid must resolve single-count bands:
    # about two hexagon rows per MAC unit rather than one row per 1/140 of the axis.
    mac_grid = (240, max(60, int(round(cap * 2))))
    plot_hexbin_density(
        hexbin_df,
        'AN',
        'MAC',
        f"{title_prefix}MAC vs allele count (hexbin, {hexbin_df.shape[0]:,} of {mac.size:,} sites)",
        f"{output_prefix}.mac_vs_an.hexbin.png",
        xlabel='Allele count (AN)',
        ylabel='Minor allele copy count (MAC)',
        cbar_label='Site count per hexagon (log scale)',
        gridsize=mac_grid,
        line_overlays=guides,
        ylim=(0.0, cap),
    )

    capped = mac[mac <= cap]
    edges = np.arange(-0.5, cap + 1.5, 1.0)
    df_hist = pd.DataFrame({'MAC': capped})
    median_mac = float(np.median(capped)) if capped.size else float('nan')
    base = dict(
        data=df_hist,
        col='MAC',
        x_label='Minor allele copy count (MAC)',
        y_label='Count of variants',
        bins=edges,
        median_val=median_mac,
        xlim=(-0.5, cap + 0.5),
        figure_size=(11, 6),
    )
    plot_distribution_with_stats(
        title=f"{title_prefix}MAC distribution (0-{cap:.0f}; {int(np.count_nonzero(mac > cap)):,} sites above cap not shown)",
        filename=f"{output_prefix}.mac.dist.png",
        **base,
    )
    plot_distribution_with_stats(
        title=f"{title_prefix}MAC distribution (0-{cap:.0f}, log y; {int(np.count_nonzero(mac > cap)):,} sites above cap not shown)",
        filename=f"{output_prefix}.mac.dist.log.png",
        log_scale=True,
        **base,
    )


def summarise_maf_distribution(maf, output_prefix):
    """
    Write the MAF summary and four standard distribution panels for a MAF vector.
    """
    if maf is None or maf.size == 0:
        print(f"[Warning] No MAF values for {output_prefix}; skipping MAF distribution plots.")
        return

    mean_maf = float(np.mean(maf))
    median_maf = float(np.median(maf))
    n_sub = int(np.count_nonzero(maf <= 0.01))
    stats_dict = {
        'Total_Variants': int(maf.size),
        'Variants_MAF_le_0.01': n_sub,
        'Percent_MAF_le_0.01': (n_sub / maf.size) * 100,
        'Global_Mean_MAF': mean_maf,
        'Global_Median_MAF': median_maf,
    }
    save_thresholds(stats_dict, f"{output_prefix}.th.tsv")
    print(stats_dict)

    _plot_maf_distribution_panels(
        maf=maf,
        output_prefix=output_prefix,
        mean_maf=mean_maf,
        median_maf=median_maf,
    )


def analyse_maf_distribution_from_afreqs(
    afreq_paths,
    output_prefix,
    plot_maf_vs_an=True,
    maf_vs_an_max=0.01,
):
    """
    Summarise a MAF distribution from one or more PLINK2 ``.afreq`` tables.

    Mirrors :func:`ana_minor_allele_frequency` plots, but streams the frequency
    column so pooled per-sub-genome chromosome tables do not need merging first.

    Writes ``{output_prefix}.th.tsv`` plus the four ``{output_prefix}.dist.*.png``
    panels, and (``plot_maf_vs_an``) the companions showing the allele-count
    background over ``0-maf_vs_an_max``: ``.scatter.png`` / ``.hexbin.png`` (MAF vs
    AN) and ``.mac_vs_an.*.png`` / ``.mac.dist{,.log}.png`` (MAC vs AN and the MAC
    distribution). Returns the MAF vector for downstream comparisons.
    """
    maf, obs = load_maf_obs_from_afreqs(afreq_paths)
    summarise_maf_distribution(maf, output_prefix)
    if plot_maf_vs_an:
        plot_maf_vs_an_from_arrays(maf, obs, output_prefix, maf_max=maf_vs_an_max)
        plot_mac_panels_from_arrays(maf, obs, output_prefix)
    return maf


def _resolve_maf_vector(spec):
    """Accept a MAF vector already in memory, or a path / list of afreq paths."""
    if isinstance(spec, np.ndarray):
        return spec
    return load_maf_vector_from_afreqs(spec)


def compare_maf_histograms(
    datasets,
    output_prefix,
    maf_max=0.01,
    bins=100,
    title_prefix='',
    colors=None,
):
    """
    Overlay the low-MAF histogram of several datasets on one MAF axis.

    ``datasets`` is a sequence of ``(label, spec)`` tuples where ``spec`` is either
    a MAF vector or a list of afreq paths. Each dataset is binned over
    ``[0, maf_max]`` and normalised to the fraction of its own variants, so sets
    with different sample counts and variant totals stay comparable.

    Writes ``{output_prefix}.info.tsv`` plus ``{output_prefix}{,.log}.png``.
    """
    edges = np.linspace(0.0, maf_max, bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])

    records = []
    for label, spec in datasets:
        maf = _resolve_maf_vector(spec)
        if maf.size == 0:
            print(f"[Warning] No MAF values for {label}; skipping.")
            continue
        counts, _ = np.histogram(maf, bins=edges)
        fractions = counts / float(maf.size)
        peak = int(np.argmax(fractions))
        print(
            f"[Info] {label}: variants={maf.size} peak_bin={peak + 1} "
            f"peak_maf={(peak + 0.5) / bins * maf_max:.2e} peak_frac={fractions[peak]:.3%} "
            f"first_bins={counts[:8].tolist()}"
        )
        for center, count, fraction in zip(centers, counts, fractions):
            records.append({
                'Dataset': label,
                'BinCenter': float(center),
                'Count': int(count),
                'Fraction': float(fraction),
                'TotalVariants': int(maf.size),
            })

    if not records:
        print(f"[Warning] No MAF bins to compare for {output_prefix}; skipping.")
        return

    df = pd.DataFrame(records)
    save_df_to_tsv(df, f"{output_prefix}.info.tsv", float_format='%.8g')

    labels = [label for label, _ in datasets if label in set(df['Dataset'])]
    palette = colors or ['#c44e52', '#4c72b0', '#55a868', '#8172b2', '#937860', '#da8bc3']
    y_specs = [
        {'y_col': label, 'label': label, 'color': palette[i % len(palette)], 'linewidth': 1.8}
        for i, label in enumerate(labels)
    ]
    wide = df.pivot_table(
        index='BinCenter', columns='Dataset', values='Fraction', aggfunc='first'
    ).reset_index()
    title = f"{title_prefix}MAF distribution (0-{maf_max:g}), fraction of variants per bin".strip()
    plot_multi_line_series(
        data=wide,
        x_col='BinCenter',
        y_specs=y_specs,
        title=title,
        filename=f"{output_prefix}.png",
        x_label='MAF',
        y_label='Fraction of variants per bin',
        xlim=(0.0, maf_max),
    )
    plot_multi_line_series(
        data=wide,
        x_col='BinCenter',
        y_specs=y_specs,
        title=title + ' (log y)',
        filename=f"{output_prefix}.log.png",
        x_label='MAF',
        y_label='Fraction of variants per bin',
        xlim=(0.0, maf_max),
        log_scale=True,
    )


def maf_by_obs_ct_bands(afreq_paths, output_prefix, maf_max=0.01, bins=100, band_count=5):
    """
    MAF histogram of one table split by allele-count (OBS_CT) bands.

    MAF is ``MAC / OBS_CT``, so mixing sites with different OBS_CT smears the
    discrete allele-count ladder across MAF bins. Splitting by OBS_CT shows how
    much of a low-MAF "rise then fall" is that mixing rather than the MAC spectrum.

    Writes ``{output_prefix}.info.tsv`` and ``{output_prefix}{,.log}.png``.
    """
    maf, obs = load_maf_obs_from_afreqs(afreq_paths)
    if maf.size == 0:
        print(f"[Warning] No MAF values for {output_prefix}; skipping.")
        return

    edges = np.linspace(0.0, maf_max, bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    quantiles = np.linspace(0.0, 1.0, band_count + 1)
    boundaries = np.unique(np.quantile(obs, quantiles))

    records = []
    for lo, hi in zip(boundaries[:-1], boundaries[1:]):
        band = (obs >= lo) & (obs <= hi)
        if not band.any():
            continue
        label = f"AN {int(lo)}-{int(hi)}"
        counts, _ = np.histogram(maf[band], bins=edges)
        fractions = counts / float(band.sum())
        peak = int(np.argmax(fractions))
        print(
            f"[Info] {label}: n={int(band.sum())} peak_bin={peak + 1} "
            f"peak_frac={fractions[peak]:.3%}"
        )
        for center, count, fraction in zip(centers, counts, fractions):
            records.append({
                'Band': label,
                'BinCenter': float(center),
                'Count': int(count),
                'Fraction': float(fraction),
                'BandSites': int(band.sum()),
            })

    df = pd.DataFrame(records)
    save_df_to_tsv(df, f"{output_prefix}.info.tsv", float_format='%.8g')

    labels = list(dict.fromkeys(df['Band']))
    palette = ['#c44e52', '#dd8452', '#55a868', '#4c72b0', '#8172b2', '#937860']
    y_specs = [
        {'y_col': label, 'label': label, 'color': palette[i % len(palette)], 'linewidth': 1.8}
        for i, label in enumerate(labels)
    ]
    wide = df.pivot_table(
        index='BinCenter', columns='Band', values='Fraction', aggfunc='first'
    ).reset_index()
    title = f"MAF distribution by allele-count band (0-{maf_max:g})"
    plot_multi_line_series(
        data=wide,
        x_col='BinCenter',
        y_specs=y_specs,
        title=title,
        filename=f"{output_prefix}.png",
        x_label='MAF',
        y_label='Fraction of variants in band',
        xlim=(0.0, maf_max),
    )
    plot_multi_line_series(
        data=wide,
        x_col='BinCenter',
        y_specs=y_specs,
        title=title + ' (log y)',
        filename=f"{output_prefix}.log.png",
        x_label='MAF',
        y_label='Fraction of variants in band',
        xlim=(0.0, maf_max),
        log_scale=True,
    )


def load_maf_obs_from_afreqs(afreq_paths):
    """Concatenate ``(MAF, OBS_CT)`` arrays from one or more afreq tables."""
    parts = [load_maf_obs_from_afreq(p) for p in afreq_paths]
    parts = [p for p in parts if p[0].size]
    if not parts:
        return np.empty(0, dtype=np.float64), np.empty(0, dtype=np.float64)
    return (
        np.concatenate([p[0] for p in parts]),
        np.concatenate([p[1] for p in parts]),
    )


def compare_maf_low_end(
    pairs,
    output_prefix,
    maf_max=0.01,
    bins=100,
    merged_label='merged',
    reference_label='reference',
    title_prefix='',
):
    """
    Compare the low-MAF bin shape of a merged set against a reference set.

    ``pairs`` is a sequence of ``(subgenome, merged, reference)`` tuples where each
    dataset is either a MAF vector already in memory or a list of afreq paths.
    Each dataset is binned over ``[0, maf_max]`` with fixed-width bins and
    normalised to the fraction of its own variants, so sets with different variant
    counts and sample sizes remain visually comparable.

    Writes ``{output_prefix}.info.tsv`` (per-bin counts and fractions) and a
    faceted figure ``{output_prefix}.png`` with one panel per sub-genome.
    """
    edges = np.linspace(0.0, maf_max, bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])

    records = []
    for subgenome, merged, reference in pairs:
        for dataset, spec in ((merged_label, merged), (reference_label, reference)):
            maf = _resolve_maf_vector(spec)
            if maf.size == 0:
                print(f"[Warning] No MAF values for {subgenome}/{dataset}; skipping.")
                continue
            counts, _ = np.histogram(maf, bins=edges)
            fractions = counts / float(maf.size)
            print(
                f"[Info] {subgenome}/{dataset}: total={maf.size} first_bins={counts[:24].tolist()}"
            )
            for center, count, fraction in zip(centers, counts, fractions):
                records.append({
                    'Subgenome': subgenome,
                    'Dataset': dataset,
                    'BinCenter': float(center),
                    'Count': int(count),
                    'Fraction': float(fraction),
                    'TotalVariants': int(maf.size),
                })

    if not records:
        print(f"[Warning] No MAF bins to compare for {output_prefix}; skipping.")
        return

    df = pd.DataFrame(records)
    save_df_to_tsv(df, f"{output_prefix}.info.tsv", float_format='%.8g')

    wide = df.pivot_table(
        index=['Subgenome', 'BinCenter'],
        columns='Dataset',
        values='Fraction',
        aggfunc='first',
    ).reset_index()
    facet_order = [sg for sg, _, _ in pairs if sg in set(wide['Subgenome'])]
    y_specs = [
        {'y_col': merged_label, 'label': merged_label, 'color': '#c44e52', 'linewidth': 1.8},
        {'y_col': reference_label, 'label': reference_label, 'color': '#4c72b0', 'linewidth': 1.8},
    ]
    title = f"{title_prefix}MAF distribution (0-{maf_max:g}), fraction of variants per bin".strip()
    plot_faceted_multi_line_series(
        data=wide,
        x_col='BinCenter',
        facet_col='Subgenome',
        facet_order=facet_order,
        y_specs=y_specs,
        title=title,
        filename=f"{output_prefix}.png",
        xlabel='MAF',
        ylabel='Fraction of variants per bin',
        xlim=(0.0, maf_max),
    )
    plot_faceted_multi_line_series(
        data=wide,
        x_col='BinCenter',
        facet_col='Subgenome',
        facet_order=facet_order,
        y_specs=y_specs,
        title=title + ' (log y)',
        filename=f"{output_prefix}.log.png",
        xlabel='MAF',
        ylabel='Fraction of variants per bin',
        xlim=(0.0, maf_max),
        log_scale=True,
    )


def compare_minor_count_low_end(
    datasets,
    output_prefix,
    max_mc=40,
    title_prefix='',
    colors=None,
):
    """
    Compare the low end of the site-frequency spectrum on allele-count classes.

    ``datasets`` is a sequence of ``(label, spec)`` tuples where ``spec`` is either
    a vector of minor allele copy counts (``MAF * OBS_CT``) or a list of afreq
    paths. Each dataset is reduced to the fraction of its variants per minor-copy
    class ``1..max_mc``.

    Writes ``{output_prefix}.info.tsv`` plus two figures:

    - ``{output_prefix}.png`` / ``.log.png``: fraction per class, linear and log y.
    - ``{output_prefix}.x_count.png``: ``i * fraction(i)``, which is flat for a
      ``1/i`` site-frequency spectrum. Sites lost from the rarest classes show up
      as a left-hand drop.
    """
    edges = np.arange(0.5, max_mc + 1.5, 1.0)
    centers = np.arange(1, max_mc + 1, dtype=np.int64)

    records = []
    for label, spec in datasets:
        mc = spec if isinstance(spec, np.ndarray) else load_minor_counts_from_afreqs(spec)
        if mc.size == 0:
            print(f"[Warning] No minor allele counts for {label}; skipping.")
            continue
        counts, _ = np.histogram(mc, bins=edges)
        fractions = counts / float(mc.size)
        ratio = counts[0] / counts[1] if counts[1] else float('nan')
        print(
            f"[Info] {label}: variants={mc.size} mc1_mc12={counts[:12].tolist()} "
            f"mc1_over_mc2={ratio:.3f}"
        )
        for i, count, fraction in zip(centers, counts, fractions):
            records.append({
                'Dataset': label,
                'MinorAlleleCount': int(i),
                'Count': int(count),
                'Fraction': float(fraction),
                'TimesCount': float(i * fraction),
                'TotalVariants': int(mc.size),
            })

    if not records:
        print(f"[Warning] No minor-copy bins to compare for {output_prefix}; skipping.")
        return

    df = pd.DataFrame(records)
    save_df_to_tsv(df, f"{output_prefix}.info.tsv", float_format='%.8g')

    labels = [label for label, _ in datasets if label in set(df['Dataset'])]
    palette = colors or ['#c44e52', '#4c72b0', '#55a868', '#8172b2', '#937860']
    y_specs = [
        {'y_col': label, 'label': label, 'color': palette[i], 'linewidth': 1.8}
        for i, label in enumerate(labels)
    ]
    wide = df.pivot_table(
        index='MinorAlleleCount', columns='Dataset', values='Fraction', aggfunc='first'
    ).reset_index()
    title = f"{title_prefix}minor allele copy classes 1-{max_mc}".strip()
    plot_multi_line_series(
        data=wide,
        x_col='MinorAlleleCount',
        y_specs=y_specs,
        title=f"{title}: fraction of variants",
        filename=f"{output_prefix}.png",
        x_label='Minor allele copy count',
        y_label='Fraction of variants',
    )
    plot_multi_line_series(
        data=wide,
        x_col='MinorAlleleCount',
        y_specs=y_specs,
        title=f"{title}: fraction of variants (log y)",
        filename=f"{output_prefix}.log.png",
        x_label='Minor allele copy count',
        y_label='Fraction of variants',
        log_scale=True,
    )

    wide_x = df.pivot_table(
        index='MinorAlleleCount', columns='Dataset', values='TimesCount', aggfunc='first'
    ).reset_index()
    plot_multi_line_series(
        data=wide_x,
        x_col='MinorAlleleCount',
        y_specs=y_specs,
        title=f"{title}: i x fraction (flat under a 1/i spectrum)",
        filename=f"{output_prefix}.x_count.png",
        x_label='Minor allele copy count',
        y_label='i x fraction of variants',
    )


def plot_allele_frequency(
    input_file,
    output_prefix="maf_distribution"
):
    """
    Plots histogram of Minor Allele Frequency (MAF) from .frq file.
    Input: .frq file (VCFtools output)
    """
    print(f"[Info] Processing Allele Frequency: {input_file}")
    try:
        # Load Raw using pandas directly for raw reading capability if format is messy, 
        # but standardized space-sep usually works.
        df = load_df_from_space_sep(input_file) # Replaces generic read_csv
        
        # If generic load fail or specialized parsing needed for {ALLELE:FREQ}
        # The logic below relies on columns at index 4 and 5 having 'Allele:Freq' string.
        # This implies standard whitespace separation worked for first few columns.
        if df is None: return

        if df.shape[1] < 6:
            print("[Warning] .frq file has fewer than 6 columns.")
            return

        def parse_maf(val):
            if isinstance(val, str) and ':' in val:
                try:
                    return float(val.split(':')[1])
                except ValueError:
                    return np.nan
            return np.nan

        freq1 = df.iloc[:, 4].apply(parse_maf)
        freq2 = df.iloc[:, 5].apply(parse_maf)
        freqs = pd.concat([freq1, freq2], axis=1)
        maf = freqs.min(axis=1).dropna()
        
        if len(maf) == 0:
            print("[Error] No valid MAF data found.")
            return

        # Create DataFrame for plotting/saving
        df_maf = pd.DataFrame({'MAF': maf})
        save_df_to_tsv(df_maf, f"{output_prefix}.tsv")

        plot_distribution_with_stats(
            data=df_maf, col='MAF',
            title='Minor Allele Frequency (MAF) Distribution',
            filename=f"{output_prefix}.png",
            x_label='MAF', y_label='Count',
            bins=100
        )

    except Exception as e:
        print(f"[Error] Failed to plot allele frequency: {e}")


if __name__ == "__main__":
    ana_minor_allele_frequency()
