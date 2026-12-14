"""Z137. Distinguish separate-region lines from a test of equality between regions."""
from .completeness_figures import read, save, lookup, BLUE, RUST, INK, TEAL
from .microwave_center_figures import canvas
from .radio_symmetric_figures import layout
from .radio_completeness_figures import points


def run():
    fig, (a, b, c, d) = canvas()
    fig.set_size_inches(12.4, 8.)
    fig.subplots_adjust(left=.152, right=.97, top=.932, bottom=.095, wspace=.58, hspace=.52)
    values = read('tail_regions_increments').query("mode == 'balanced'")
    sign = read('tail_signs').query("scenario == 'fitted' and degree == 2")
    labels = ['Middle RA', 'Outer RA', 'Outer less middle']
    for j, area in enumerate(['middle', 'outer', 'difference']):
        for k, (key, name, color, sym) in enumerate([('d21', '2 less 1', BLUE, 'o'), ('d32', '3 less 2', RUST, 's')]):
            for field, ax in zip(['y4_21', 'mv_low'], [a, b], strict=True):
                row = lookup(values, area=area, field=field, metric=key)
                points(ax, row, -j, 'value', name, color, sym, .17-.34*k, j == 0, True)
    layout(a, labels, 'a    Equal tile shares, ACT y', 'Change in y   [10⁻⁹]', (-80., 156.))
    layout(b, labels, 'b    Equal tile shares, ACT lensing', 'Change in convergence   [10⁻³]', (-9., 7.))
    tests = read('tail_regions_test').query("mode == 'balanced' and width == 6")
    for j, area in enumerate(['middle', 'outer', 'difference']):
        row = lookup(tests, area=area)
        c.plot([row.minimum, row.maximum], [-j, -j], color=INK, lw=1.8)
        c.scatter(row.statistic, -j, color=TEAL, s=35., zorder=4)
        c.scatter(row.full95, -j, marker='|', color=RUST, s=130., zorder=4, lw=2.)
    layout(c, ['Middle shape', 'Outer shape', 'Regional gap'], 'c    Omitting each 6° cell',
           'Statistic and full 95% threshold', (-2., 31.))
    names = []
    for j, (width, off) in enumerate([(6, 0), (24, 0), (24, 12)]):
        names.append(f'{width}°'+(' shifted' if off else ''))
        for k, (area, title, color, sym) in enumerate([('middle', 'Middle RA', BLUE, 'o'), ('outer', 'Outer RA', RUST, 's')]):
            row = lookup(sign, area=area, width=width, offset=off, lever=False)
            d.errorbar(100.*row.rejection, -j+.17-.34*k, xerr=196.*row.se,
                       label=title if j == 0 else None, fmt=sym, ms=4.6, color=color, lw=1.4, capsize=2.3)
    layout(d, names, 'd    Proportional input by construction', 'Rejection rate   [%]', (0., 8.))
    d.axvline(5., c=INK, lw=1., ls='--')
    for ax in (a, b, d):
        ax.set_ylim(-2.61, 1.04)
        key = ax.legend(loc='upper center', ncol=2, columnspacing=1.15, handletextpad=.4, fontsize=8.7)
        key.set_frame_on(True)
        key.get_frame().set(facecolor='white', edgecolor='none', alpha=.99)
    save(fig, 'tail_regions')


if __name__ == '__main__':
    run()
