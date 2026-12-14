"""Z134. Direct exclusion and curvature in the ACT signal by completeness."""
from .completeness_figures import read, save, lookup, BLUE, RUST, TEAL, INK
from .microwave_center_figures import canvas
from .radio_symmetric_figures import layout, marker
from .radio_increment_figures import joint


def run():
    fig, (a, b, c, d) = canvas()
    fig.set_size_inches(12.25, 7.8)
    fig.subplots_adjust(left=.13, right=.968, top=.93, bottom=.095, wspace=.52, hspace=.53)
    outcomes = read('radio_tail_effects').query("radius == 2.1 and limit == 0 and area == 'joint'")
    base = outcomes[outcomes.field == 'y4']
    tests = read('radio_tail_test').query("width == 6")
    unit = '   [10⁻⁹]'
    joint(a, tests, ['max2', 'max3', 'max4plus'], BLUE)
    layout(a, ['2', '3', '4 or more'], 'a    Maximum C in a pair',
           'Contribution to change in y' + unit, (-.3, 7.))
    for tag, label, color, sym, dy in [('survive', 'Exclude above', BLUE, 'o', .14),
                                        ('clip', 'Clip at', RUST, 's', -.14)]:
        for j, val in enumerate([2, 3, 4]):
            marker(b, lookup(base, metric=tag+str(val)), -j+dy, color, sym, label if j == 0 else None)
    marker(b, lookup(base, metric='direct'), -3, INK, 'D')
    layout(b, ['2', '3', '4', 'No limit'], 'b    Excluding or capping large C',
           'Change in y' + unit, (-.5, 12.))
    b.set_ylim(-3.65, 1.10)
    b.legend(loc='upper center', ncol=2, fontsize=9., handletextpad=.4)
    for j, (tag, label, color, sym) in enumerate([('three', 'C = 1 to 3', BLUE, 'o'), ('four', 'C = 1 to 4', RUST, 's')]):
        for k in range(1, 4+j):
            marker(c, lookup(base, metric=tag+'_c'+str(k)), 1-k+.16-.32*j,
                   color, sym, label if k == 1 else None)
    layout(c, ['1', '2', '3', '4'], 'c    Same strata at every C',
           'Mean y by completeness weight' + unit, (-24., 168.))
    c.set_ylim(-3.65, 1.1)
    c.legend(loc='upper center', ncol=2, fontsize=9., handletextpad=.4)
    for j, metric in enumerate(['three_d21', 'three_d32', 'three_curve']):
        for k, (field, label, color, sym) in enumerate([('y4', 'Standard', BLUE, 'o'), ('cib4', 'CIB', RUST, 's'),
                                                       ('triple', 'CIB + derivatives', TEAL, 'D')]):
            marker(d, lookup(outcomes, field=field, metric=metric), -j + (1-k)*.205,
                   color, sym, label if j == 0 else None)
    layout(d, ['2 less 1', '3 less 2', 'Difference'], 'd    Change in successive increments',
           'Contrast on common strata' + unit, (-27., 125.))
    d.set_ylim(-2.64, 1.03)
    d.legend(loc='upper center', ncol=3, fontsize=8.4, handletextpad=.35, columnspacing=1.)
    save(fig, 'radio_tail')


if __name__ == '__main__':
    run()
