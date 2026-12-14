"""Z127. What nearest-distance reweighting transports to the opposite region."""
import numpy as np
from .completeness_figures import read, save, lookup, RUST, BLUE, TEAL, GREY, INK
from .microwave_center_figures import canvas
from .radio_symmetric_figures import layout

LABELS = ['First 10″', 'Remainder', 'Aperture P', 'Level, 60″', 'Level, 126″']


def run():
    fig, (a, b, c, d) = canvas()
    fig.set_size_inches(11.8, 7.65)
    fig.subplots_adjust(left=.12, right=.976, wspace=.48, hspace=.52, top=.933)
    main = read('radio_transport_main').query("model == 'fine' and layer == 'y4'")
    test = read('radio_transport_test').query("model == 'fine' and width == 6")
    bins = read('radio_transport_observed').query("obs == 'center' and layer == 'y4'")
    for name, tag, color, shift, fmt in [('galaxy', 'Galaxies', BLUE, -.08, 'o'),
                                         ('random', 'Randoms', RUST, .08, 's')]:
        v = bins[bins['sample'] == name]
        pos = np.arange(len(v))
        a.errorbar(pos + shift, 1000. * v.value, yerr=1960. * v.se, color=color,
                   fmt=fmt, lw=1.5, ms=4.6, capsize=2.2, label=tag)
    a.set_xticks(pos, v.edge.astype(int))
    a.set(xlabel='Upper edge of distance bin   [arcsec]', ylabel='Level relative to >144″   [10⁻⁹]',
          ylim=(-495., 130.))
    a.axhline(0., lw=.8, c=GREY)
    a.set_title('a    Mean signal at 2.1′ in each bin', loc='left', pad=11)
    a.legend(loc='upper left', ncol=2, fontsize=9., columnspacing=1.0, handletextpad=.2)
    for i, r in enumerate(test.itertuples()):
        entry = lookup(main, validation='joint', sample='residual', term=r.term)
        for key, label, shift, color, symbol in [('measured', 'Measured', .15, INK, 's'),
                                                 ('predicted', 'Predicted', -.15, TEAL, 'o')]:
            b.errorbar(getattr(entry, key) * 1000., -i + shift,
                       xerr=getattr(entry, key + '_se') * 1960., fmt=symbol, ms=4.8,
                       color=color, capsize=2., lw=1.5, label=label if i == 0 else None)
        level = i >= 3
        c.errorbar(1000. * r.error, -i, xerr=1000. * (r.hi - r.lo) / 2., fmt='o',
                   ms=5., color=RUST if level else INK, capsize=2.4, lw=1.55)
    layout(b, LABELS, 'b    Cross-region predictions', 'Paired change   [10⁻⁹]', (-13., 10.))
    b.set_ylim(-4.6, 1.35)
    b.legend(loc='upper center', ncol=2, fontsize=9., columnspacing=1.1)
    layout(c, LABELS, 'c    Simultaneous 95% intervals',
           'Measured minus predicted   [10⁻⁹]', (-8., 3.))
    c.axvspan(-2., 2., color=TEAL, alpha=.08)
    for j, sample in enumerate(['galaxy', 'random', 'residual']):
        for k, (name, label, color) in enumerate([('middle_ra', 'Region 1', BLUE),
                                                 ('outer_ra', 'Region 2', RUST),
                                                 ('joint', 'Pooled', INK)]):
            r = lookup(main, validation=name, sample=sample, term='X126')
            d.errorbar(1000. * r.error, -j + .19 * (1-k), xerr=1960. * r.error_se,
                       fmt=['o', 's', 'D'][k], label=label if j == 0 else None,
                       color=color, capsize=2., ms=4.5, lw=1.45)
    layout(d, ['Galaxies', 'Randoms', 'Paired'], 'd    Level with a 126″ veto',
           'Measured minus predicted   [10⁻⁹]', (-11.5, 5.2))
    d.set_ylim(-2.52, .97)
    d.legend(loc='upper center', ncol=3, columnspacing=.75, handletextpad=.3, fontsize=8.4)
    for ax in (a, b, d):
        key = ax.get_legend()
        key.set_frame_on(True)
        key.get_frame().set(facecolor='white', edgecolor='none', alpha=.99)
    save(fig, 'radio_transport')


if __name__ == '__main__':
    run()
