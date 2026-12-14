"""Z121. Population and control selection at the same cluster clearance."""
import numpy as np
from .completeness_figures import read, save, lookup, GREY, TEAL, RUST, BLUE, INK
from .microwave_center_figures import canvas

PAIRS = [('act', 'ACT, full area', BLUE, .125, 'o'),
         ('west_both', 'ACT or X-ray, west', RUST, -.125, 's')]


def marker(ax, row, y, color, fmt, label=None):
    ax.errorbar(1000. * row.value, y, xerr=1960. * row.se, color=color,
                fmt=fmt, ms=5., capsize=2.3, lw=1.55, label=label)


def layout(ax, labels, title, xlabel, xlim):
    ax.axvline(0., c=GREY, lw=.85, zorder=0)
    ax.set(ylim=(-len(labels) + .35, .65), yticks=-np.arange(len(labels)),
           yticklabels=labels, xlabel=xlabel, xlim=xlim)
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y', length=0, pad=6)
    ax.set_title(title, loc='left', pad=11)


def run():
    fig, (a, b, c, d) = canvas()
    fig.set_size_inches(11.7, 7.8)
    fig.subplots_adjust(left=.143, right=.969, wspace=.56, hspace=.49, top=.932)
    parts = read('radio_symmetric_parts')
    data = read('radio_symmetric_main')
    for j, (area, name, color, delta, mark) in enumerate(PAIRS):
        for i, case in enumerate(['original', 'galaxy_only', 'reference_only', 'symmetric']):
            row = lookup(data, area=area, weight='full', case=case, term='center')
            marker(a, row, -i + delta, color, mark, name if not i else None)
        for i, case in enumerate(['original', 'symmetric']):
            for k, sample in enumerate(['galaxy', 'random']):
                row = lookup(parts, area=area, sample=sample, term='center', layer='y4',
                             cut='D', component=['full', 'outside'][i])
                marker(b, row, -2*i-k + delta, color, mark)
    layout(a, ['Neither', 'Galaxies only', 'Randoms only', 'Both'],
           'a    Which sample excludes clusters?', 'Residual at 2.1′   [10⁻⁹]', (-11., 11.))
    a.set_ylim(-3.65, 1.33)
    a.legend(loc='upper center', ncol=2, fontsize=8.5, handletextpad=.26, columnspacing=1.)
    layout(b, ['All galaxies', 'All randoms', 'Outer galaxies', 'Outer randoms'],
           'b    Contributions before subtraction', 'Change in y at 2.1′   [10⁻⁹]', (12., 36.))
    settings = [('act', 'Full area'), ('east_act', 'East'), ('west_act', 'West'),
                ('west_x', 'West, X-ray'), ('west_both', 'West, both')]
    for i, (name, _) in enumerate(settings):
        for ax, term in [(c, 'center'), (d, 'aperture')]:
            row = lookup(data, area=name, weight='full', case='symmetric', term=term)
            marker(ax, row, -i, TEAL if i in [0, 4] else INK, 'o' if i in [0, 4] else 's')
    labels = [z[1] for z in settings]
    layout(c, labels, 'c    Symmetric 10′ clearance', 'Residual at 2.1′   [10⁻⁹]', (-5., 8.))
    layout(d, labels, 'd    Symmetric 10′ clearance', 'Effect of aperture radius   [10⁻⁹]', (-17., 1.))
    save(fig, 'radio_symmetric')


if __name__ == '__main__':
    run()
