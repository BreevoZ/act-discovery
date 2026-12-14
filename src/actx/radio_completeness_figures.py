"""Z131. How local completeness weighting moves a compensated y stack."""
from .completeness_figures import read, save, lookup, RUST, BLUE, TEAL, INK
from .microwave_center_figures import canvas
from .radio_symmetric_figures import layout


def points(ax, row, y, tag, title, color, symbol, off, first, joint=False):
    value = row[tag]
    err = .5 * (row.hi - row.lo) if joint else 1.96 * row['se' if tag == 'value' else tag + '_se']
    ax.errorbar(1000. * value, y + off, xerr=1000. * err, color=color, lw=1.4,
                fmt=symbol, ms=4.6, capsize=2.3, label=title if first else None)


def run():
    fig, (a, b, c, d) = canvas()
    fig.set_size_inches(12.3, 7.95)
    fig.subplots_adjust(left=.146, right=.97, top=.931, bottom=.095, wspace=.54, hspace=.51)
    levels = read('radio_completeness_levels').query("area == 'joint' and weights == 'comp' and radius == 126")
    tests = read('radio_completeness_test').query("width == 6")
    field = read('radio_completeness_field').query(
        "field == 'F21' and layer == 'y4' and weights == 'comp' and step == 'before' and depth == 'all'")
    types = [('A-R', 'LRG', BLUE, 'o', .15), ('E-R', 'ELG', RUST, 's', -.15)]
    for j, (sample, title, color, sym, off) in enumerate(types):
        for k, stage in enumerate(['', 'clean_']):
            index = 2*j + k
            for key, name, col, mark, delta in [('unit', 'Unit', BLUE, 'o', .15),
                                               ('weighted', 'Completeness', RUST, 's', -.15)]:
                metric = stage + key if stage or key != 'unit' else 'initial'
                row = lookup(levels, contrast=sample, metric=metric)
                points(a, row, -index, 'value', name, col, mark, delta, index == 0)
        for i, key in enumerate(['field', 'error', 'veto']):
            row = lookup(tests, contrast=sample, metric=key)
            points(b, row, -i, 'value', title, color, sym, off, i == 0, True)
        for i, key in enumerate(['composition', 'within_hit', 'within_clear', 'change']):
            row = lookup(levels, contrast=sample, metric=key)
            points(d, row, -i, 'value', title, color, sym, off, i == 0)
    for j, area in enumerate(['middle_ra', 'outer_ra', 'joint']):
        r = lookup(field, area=area, contrast='A-R')
        for key, name, col, mark, off in [('measured', 'Measured', TEAL, 'o', .15),
                                          ('predicted', 'Predicted', INK, 's', -.15)]:
            points(c, r, -j, key, name, col, mark, off, j == 0)
    unit = '   [10⁻⁹]'
    layout(a, ['LRG, full', 'LRG, veto', 'ELG, full', 'ELG, veto'], 'a    Paired levels at 2.1′',
           'Galaxies minus survey randoms' + unit, (-14., 40.))
    layout(b, ['Level change', 'Prediction error', 'Veto interaction'],
           'b    Joint 95% intervals', 'Completeness response' + unit, (-3.2, 14.5))
    layout(c, ['Middle RA', 'Outer RA', 'Joint'], 'c    Opposite-region radio forecast',
           'LRG level change' + unit, (-3.5, 20.))
    layout(d, ['Hit fraction', 'Within hits', 'Within clear', 'Total'],
           'd    Radio composition at 126″', 'Contribution to level change' + unit, (-2., 12.))
    for ax in (a, b, c, d):
        ax.set_ylim(ax.get_ylim()[0], 1.19 if ax in (a, d) else 1.02)
        key = ax.legend(loc='upper center', ncol=2, columnspacing=1.3, handletextpad=.5, fontsize=9.)
        key.set_frame_on(True)
        key.get_frame().set(facecolor='white', edgecolor='none', alpha=.99)
    save(fig, 'radio_completeness')


if __name__ == '__main__':
    run()
