"""Z138. Spectral leakage, interval coverage and empirical selection sensitivity."""
import numpy as np
from numpy.polynomial import legendre as lg
from .completeness_figures import read, save, lookup, BLUE, RUST, GREY, TEAL, INK
from .microwave_center_figures import canvas
from .radio_symmetric_figures import layout
from .tail_window import FRACTION, ARCMIN


def run():
    fig, (a, b, c, d) = canvas()
    fig.set_size_inches(11.85, 8.05)
    fig.subplots_adjust(left=.118, right=.969, top=.928, bottom=.092, wspace=.48, hspace=.54)
    r = np.linspace(0., 15., 901)
    y = lg.legval(1.-2*np.sin(.5*r*ARCMIN)**2/FRACTION, read('tail_window_coefficients').coefficient)
    a.axhline(0., c=GREY, lw=.8)
    a.plot(r, y, lw=1.55, c=INK)
    a.fill_between(r, 0., y, where=y >= 0., color=BLUE, alpha=.22)
    a.fill_between(r, 0., y, where=y < 0., color=RUST, alpha=.28)
    a.set(xlim=(0., 15.), xlabel='Radius   [arcmin]', xticks=np.arange(0,16,3),
          ylabel='Weight per unit cap area', ylim=(-5.,21.))
    a.text(7.2,14.,'Zero mean on the sphere', c=INK, fontsize=9.)
    a.text(7.2,11.5,'First zero at 4.51′', c=INK, fontsize=9.)
    a.set_title('a    A smooth, finite aperture', loc='left', pad=11)
    m = read('tail_window_multipoles')
    b.axvspan(500., 3000., color=TEAL, alpha=.11)
    b.axvline(4000., c=GREY, lw=1.1, ls='--')
    b.axhline(0., c=GREY, lw=.7)
    b.plot(m.ell, m.response, lw=1.8, c=TEAL, label='Concentrated')
    b.plot(m.ell, m.disk21, lw=1.55, c=RUST, label='Disk at 2.1′')
    b.set(xlim=(0., 12000.), xlabel='Multipole', ylabel='Signed response', xticks=np.arange(0,12001,3000),
          ylim=(-.4, 1.03))
    b.legend(loc='upper right', fontsize=9.)
    b.set_title('b    99.97% of energy at 500–3,000', loc='left', pad=11)
    q = read('tail_window_estimates')
    spec = [('y4_21','original'), ('y4_21','both'), ('y4_broad','both'), ('cib4_broad','both'),
            ('triple_broad','both')]
    for k, (metric, name, delta, color, mark) in enumerate([('d21','C = 1 to 2',.145, BLUE, 'o'),
                                                             ('d32','C = 2 to 3',-.145,RUST,'s')]):
        def point(ax, j, row):
            ax.errorbar(row.value*1000., -j+delta, xerr=(row.hi-row.value)*1000.,
                        color=color, fmt=mark, capsize=2.3, lw=1.55, ms=4.8, label=name if j==0 else None)
        for j, (field, which) in enumerate(spec):
            point(c, j, lookup(q, field=field, reference='none', area='joint', sample=which, metric=metric))
        for j, area in enumerate(['middle','outer','joint']):
            point(d, j, lookup(q, field='cib4_broad', reference='y4_broad',
                               area=area, sample='both', metric=metric))
    layout(c, ['All, 2.1′', 'Clear, 2.1′', 'Broad', 'Broad + CIB', 'Broad + 3'],
              'c    Successive changes in y', 'Aperture statistic   [10⁻⁹]', (-54., 186.))
    layout(d, ['North', 'South', 'Pooled'], 'd    Paired CIB constraint effect',
              'Constrained less standard, broad   [10⁻⁹]', (-7.5, 4.))
    for ax, top in [(c,1.42), (d,1.)]:
        ax.set_ylim(ax.get_ylim()[0], top)
        ax.legend(loc='upper center', ncol=2, fontsize=8.8, handletextpad=.42, columnspacing=1.4,
                  frameon=True, facecolor='white', edgecolor='none', framealpha=1.)
    save(fig, 'tail_window')


if __name__ == '__main__':
    run()
