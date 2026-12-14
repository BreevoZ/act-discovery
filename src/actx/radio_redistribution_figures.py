"""Z132. Contributions of the amount and location of completeness mass."""
from .completeness_figures import read, save, lookup, RUST, BLUE, TEAL, INK
from .microwave_center_figures import canvas
from .radio_symmetric_figures import layout
from .radio_completeness_figures import points


def run():
    fig, (a, b, c, d) = canvas()
    fig.set_size_inches(12.4, 7.85)
    fig.subplots_adjust(left=.15, right=.97, top=.93, bottom=.1, wspace=.56, hspace=.55)
    tests = read('radio_redistribution_test')
    levels = read('radio_redistribution_levels').query("pop == 'A' and field == 'y4' and weights == 'comp'")
    effects = read('radio_redistribution_effects').query("pop == 'A' and field == 'y4' and weights == 'comp'")
    labels = ['RA regions', 'Tile depth', 'RA, balanced']
    for i, comp in enumerate(['region', 'depth', 'balanced']):
        for title, arm, color, symbol, off in [('Outer or shallow', 'shallow' if i == 1 else 'outer', BLUE, 'o', .17),
                                               ('Middle or deep', 'deep' if i == 1 else 'middle', RUST, 's', -.17)]:
            row = lookup(levels, comparison=comp, arm=arm)
            a.errorbar(100.*row.weight, -i+off, xerr=196.*row.weight_se,
                       label=title if i == 0 else None, fmt=symbol, ms=4.6, color=color, lw=1.4, capsize=2.3)
        for key, title, color, symbol, off in [('quantity', 'Amount', TEAL, 'o', .17),
                                              ('association', 'Contrast', INK, 's', -.17)]:
            row = lookup(effects, comparison=comp, metric=key)
            points(b, row, -i, 'value', title, color, symbol, off, i == 0)
        for pop, name, color, sym, off in [('A', 'LRG', BLUE, 'o', .17), ('E', 'ELG', RUST, 's', -.17)]:
            row = lookup(tests, width=6, pop=pop, comparison=comp, metric='difference')
            points(c, row, -i, 'value', name, color, sym, off, i == 0, True)
    sizes = []
    for i, r in enumerate(tests.query("pop == 'A' and comparison == 'balanced' and metric == 'per_unit'").itertuples()):
        sizes.append(f'{r.width}°' + (' shifted' if r.offset else ''))
        d.errorbar(1000.*r.value, -i, xerr=500.*(r.hi-r.lo), fmt='o' if i == 0 else 's',
                   color=BLUE if i == 0 else INK, ms=4.6, lw=1.4, capsize=2.3)
    unit = '   [10⁻⁹]'
    layout(a, labels, 'a    LRG mass moved', 'Fraction redistributed   [%]', (0., 19.5))
    layout(b, labels, 'b    Decomposition of the LRG gap', 'Contribution to change in y' + unit, (-4., 11.))
    layout(c, labels, 'c    Difference in response', 'Paired change in y' + unit, (-13., 18.))
    layout(d, sizes, 'd    Balanced RA comparison, LRG', 'Difference per unit mass moved' + unit, (-14., 84.))
    for ax in (a, b, c):
        ax.set_ylim(ax.get_ylim()[0], 1.02)
        key = ax.legend(loc='upper center', ncol=2, columnspacing=1.15, handletextpad=.4, fontsize=8.7)
        key.set_frame_on(True)
        key.get_frame().set(facecolor='white', edgecolor='none', alpha=.99)
    save(fig, 'radio_redistribution')


if __name__ == '__main__':
    run()
