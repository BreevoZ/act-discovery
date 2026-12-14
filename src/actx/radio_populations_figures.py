"""Z129. Comparison on joint geographical, depth and redshift support."""
from .completeness_figures import read, save, lookup, RUST, BLUE, TEAL, INK
from .microwave_center_figures import canvas
from .radio_symmetric_figures import layout


def run():
    fig, (a, b, c, d) = canvas()
    fig.set_size_inches(12., 7.8)
    fig.subplots_adjust(left=.137, right=.97, wspace=.53, hspace=.51, top=.931)
    main = read('radio_populations_main').query("layer == 'y4' and term == 'X126'")
    test = read('radio_populations_test').query("family == 'union' and width == 6")
    for i, key in enumerate(['paired_A', 'paired_E', 'paired_A-E']):
        r = lookup(main, label=key, validation='joint')
        for k, msg, off, col, sym in [('observed', 'Measured', .15, BLUE, 'o'),
                                      ('predicted', 'Predicted', -.15, RUST, 's')]:
            a.errorbar(1000. * r[k], off - i, xerr=1960. * r[k + '_se'], color=col, ms=5.,
                       capsize=2.4, fmt=sym, lw=1.5, label=msg if not i else None)
    layout(a, ['LRG', 'ELG', 'LRG − ELG'], 'a    Full redshift ranges, 126″ veto',
           'Change relative to reference   [10⁻⁹]', (-3.45, 10.))
    for ax, title, tags, labels, bounds in [
        (b, 'b    236 cells, 210 for matched z',
         ['paired_A', 'paired_E', 'paired_A-E', 'overlap_A-E'],
         ['LRG', 'ELG', 'LRG − ELG', 'Matched z, Δ'], (-9., 3.5)),
        (d, 'd    Including empty annuli, 120 cells',
         ['triple_A', 'triple_I', 'triple_E', 'triple_A-I', 'triple_A-E'],
         ['LRG', 'Empty', 'ELG', 'LRG − empty', 'LRG − ELG'], (-42., 42.))]:
        for j, tag in enumerate(tags):
            r = lookup(test, label=tag)
            ax.errorbar(1000. * r.error, -j, xerr=500. * (r.hi - r.lo), ms=5.,
                        fmt='o', color=TEAL if '-' in tag else INK, capsize=2.7, lw=1.55)
        layout(ax, labels, title, 'Prediction error, joint 95% interval   [10⁻⁹]', bounds)
    for i, key in enumerate(['middle_ra', 'outer_ra', 'joint']):
        for kind, msg, off, col, sym in [('paired', 'Full ranges', .15, BLUE, 'o'),
                                         ('overlap', 'Matched z', -.15, RUST, 's')]:
            r = lookup(main, label=kind + '_A-E', validation=key)
            c.errorbar(1000. * r.error, off - i, xerr=1960. * r.error_se, color=col, ms=5.,
                       capsize=2.4, fmt=sym, lw=1.5, label=msg if not i else None)
    layout(c, ['Middle RA', 'Outer RA', 'Joint'], 'c    Cross-region validation',
           'LRG − ELG prediction error   [10⁻⁹]', (-10., 8.))
    for ax in (a, c):
        ax.set_ylim(-2.54, .99)
        key = ax.legend(loc='upper center', ncol=2, columnspacing=1.4, fontsize=9.)
        key.set_frame_on(True)
        key.get_frame().set(facecolor='white', edgecolor='none', alpha=.99)
    save(fig, 'radio_populations')


if __name__ == '__main__':
    run()
