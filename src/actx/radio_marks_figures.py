"""Z128. Marked profile transfer, flux, separation and spatial sensitivity."""
import numpy as np
from .completeness_figures import read, save, lookup, RUST, BLUE, TEAL, GREY, INK
from .microwave_center_figures import canvas
from .radio_symmetric_figures import layout

KEY = [('X60', '60″ veto', BLUE, .14, 'o'), ('X126', '126″ veto', RUST, -.14, 's')]


def run():
    fig, (a, b, c, d) = canvas()
    fig.set_size_inches(11.9, 7.75)
    fig.subplots_adjust(left=.144, right=.97, wspace=.55, hspace=.51, top=.931)
    test = read('radio_marks_test')
    primary = test.query("model == 'joint' and width == 6")
    effect = read('radio_marks_shape_contribution').query("sample == 'residual' and term == 'X126'")
    shapes = read('radio_marks_shape_projection').query("reference == 'joint'")
    earlier = read('radio_transport_main')
    main = read('radio_marks_main').query("sample == 'residual' and validation == 'joint' and layer == 'y4'")
    for term, name, color, v, sym in KEY:
        for j, kind in enumerate(['change', 'error']):
            r = lookup(primary, term=term, contrast=kind)
            a.errorbar(1000. * r.value, -j + v, xerr=1000. * (r.hi - r.lo) / 2., color=color,
                       fmt=sym, label=name if not j else None, ms=5., capsize=2.6, lw=1.6)
        for j, model in enumerate(['multiple', 'flux', 'joint', 'bright', 'finer', 'joint_limit']):
            if model == 'joint_limit':
                r = lookup(shapes, term=term, model=model, contrast='error')
            else:
                r = lookup(test, term=term, model=model, contrast='error', width=6)
            c.errorbar(1000. * r.value, -j + v, xerr=1960. * r.se, color=color,
                       fmt=sym, ms=4.4, capsize=2., lw=1.3)
    layout(a, ['Model change', 'Residual error'], 'a    Simultaneous 95% intervals',
           'Paired change in y   [10⁻⁹]', (-6.7, .9))
    a.set_ylim(-1.6, .84)
    a.legend(loc='upper center', ncol=2, columnspacing=1.5, fontsize=9.)
    layout(c, ['Multiple', 'Flux', 'Both', 'Split bright', 'Finer bins', 'Add size flag'],
           'c    Error after adding radio properties', 'Measured minus predicted   [10⁻⁹]', (-7., .7))
    b.axhline(0., lw=.85, color=GREY)
    v = effect.query("model == 'joint'")
    x = np.arange(len(v))
    b.bar(x, v.value * 1000., color=np.where(x <= 2, TEAL, INK), width=.71)
    b.set_xticks(x, v.edge)
    b.set(ylabel='Contribution   [10⁻⁹]', xlabel='Upper edge of distance bin   [arcsec]',
          ylim=(-.48, .13))
    b.set_title('b    Change in the 126″ prediction', loc='left', pad=11)
    for j, term in enumerate(['C', 'H', 'P']):
        r = lookup(main, model='joint', term=term)
        for key, name, color, v, sym in [('baseline', 'Distance', INK, .15, 's'),
                                        ('predicted', 'With marks', TEAL, -.15, 'o')]:
            err = (r.measured - r[key]) * 1000.
            se = (lookup(earlier, model='fine', sample='residual',
                         term=term, validation='joint', layer='y4').error_se if key == 'baseline' else r.se)
            d.errorbar(err, -j + v, xerr=1960. * se, ms=4.6, fmt=sym, color=color,
                       label=name if not j else None, capsize=2., lw=1.55)
    layout(d, ['First 10″', 'Remainder', 'Aperture P'], 'd    Partial cancellation of errors',
           'Measured minus predicted   [10⁻⁹]', (-5., 4.1))
    d.set_ylim(-2.57, .98)
    d.legend(loc='upper center', ncol=2, columnspacing=1.25, fontsize=9.)
    for ax in (a, d):
        key = ax.get_legend()
        key.set_frame_on(True)
        key.get_frame().set(facecolor='white', edgecolor='none', alpha=.99)
    save(fig, 'radio_marks')


if __name__ == '__main__':
    run()
