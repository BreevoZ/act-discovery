"""Z126. The incidence and field response as the first radio cut expands."""
import numpy as np
from .completeness_figures import read, save, lookup, BLUE, RUST, TEAL, INK, GREY
from .microwave_center_figures import canvas
from .radio_symmetric_figures import layout, marker


def series(ax, data, sample, color, tag, fmt, rate=False):
    rows = data[(data['sample'] == sample) & (data.radius != 'reciprocal')]
    scale = 100. if rate else 1000.
    ax.errorbar(rows.radius.astype(float), scale * (rows.rate if rate else rows.value),
                yerr=1.96 * scale * rows.se, color=color, fmt=fmt, ms=4.6, lw=1.4,
                capsize=2.1, label=tag)


def run():
    fig, (a, b, c, d) = canvas()
    fig.set_size_inches(11.6, 7.65)
    fig.subplots_adjust(left=.084, right=.966, wspace=.48, hspace=.47, top=.933)
    support = read('radio_central_support').query("area == 'act'")
    trace = read('radio_central_trace').query("layer == 'y4' and obs == 'aperture'")
    parts = read('radio_central_parts').query("area == 'act' and term == 'aperture'")
    for ax, label, title in [(a, 'Positions rejected   [%]', 'a    How many positions are lost?'),
                             (b, 'Change in aperture contrast   [10⁻⁹]', 'b    Before subtraction'),
                             (c, 'Paired change   [10⁻⁹]', 'c    Galaxies minus randoms')]:
        ax.set(xscale='log', xlim=(4.3, 168.), xlabel='Radio exclusion radius   [arcsec]',
               ylabel=label)
        ticks = [5, 10, 20, 45, 72, 144]
        ax.set_xticks(ticks, [str(k) for k in ticks])
        ax.minorticks_off()
        ax.axvline(10., color=GREY, ls=':', lw=1., zorder=0)
        ax.set_title(title, loc='left', pad=11)
    a.set_yscale('log')
    a.set_yticks([.03, .1, .3, 1., 3., 10., 30.], ['0.03', '0.1', '0.3', '1', '3', '10', '30'])
    a.minorticks_off()
    b.axhline(0., c=GREY, lw=.8)
    for sample, tag, color, symbol in [('galaxy', 'Galaxies', BLUE, 'o-'),
                                      ('random', 'Randoms', RUST, 's--')]:
        series(a, support, sample, color, tag, symbol, rate=True)
        series(b, trace[trace.area == 'act'], sample, color, tag, symbol)
    a.legend(loc='upper left', fontsize=9.2)
    b.legend(loc='upper left', fontsize=9.2)
    for area, tag, color, symbol in [('act', 'ACT, full area', TEAL, 'o-'),
                                    ('west_both', 'ACT or X-ray, west', INK, 's--')]:
        series(c, trace[trace.area == area], 'residual', color, tag, symbol)
    c.legend(loc='lower left', fontsize=9.2)
    for j, layer in enumerate(['y4', 'cib4', 'triple']):
        for term, tag, color, dy, symbol in [('C', 'First 10″', TEAL, .145, 'o'),
                                           ('H', 'Remainder', INK, -.145, 's')]:
            row = lookup(parts, layer=layer, component=term, sample='residual')
            marker(d, row, -j + dy, color, symbol, tag if not j else None)
    layout(d, ['Standard', 'Single CIB', 'Triple CIB'], 'd    Two steps on the full area',
           'Contribution to P   [10⁻⁹]', (-7.4, 3.2))
    d.set_ylim(-2.56, 1.)
    d.legend(loc='upper center', ncol=2, fontsize=9.2, columnspacing=1.3)
    for ax in (a, b, c, d):
        key = ax.get_legend()
        key.set_frame_on(True)
        key.get_frame().set(facecolor='white', edgecolor='none', alpha=.98)
    save(fig, 'radio_central')


if __name__ == '__main__':
    run()
