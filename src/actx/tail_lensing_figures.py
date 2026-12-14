"""Z135. Conditional levels on distinct ACT and Planck sky, with failed predictions."""
from .completeness_figures import read, save, lookup, BLUE, RUST, TEAL, INK
from .microwave_center_figures import canvas
from .radio_symmetric_figures import layout, marker


def run():
    fig, (a, b, c, d) = canvas()
    fig.set_size_inches(12.3, 7.7)
    fig.subplots_adjust(left=.127, right=.97, top=.93, bottom=.098, wspace=.54, hspace=.56)
    data = read('tail_lensing_effects').query("width == 6 and cut == 'all' and tag == 'lrg'")
    act = read('radio_tail_effects').query("area == 'joint' and radius == 2.1 and limit == 0 and field == 'y4'")
    for i, name in enumerate(['c1', 'c2', 'c3']):
        marker(a, lookup(act, metric='three_'+name), -i, RUST, 's')
        marker(b, lookup(data, field='MV_low', metric=name), -i, BLUE, 'o')
    titles = ['C = 1', 'C = 2', 'C = 3']
    unit = '   [10⁻³]'
    layout(a, titles, 'a    ACT y on the original LRG sky', 'Mean compensated y   [10⁻⁹]', (-18., 132.))
    layout(b, titles, 'b    Planck lensing on northern sky', 'Convergence less controls' + unit, (-2.5, 6.8))
    for j, key in enumerate(['d21', 'd32', 'curve']):
        for k, (field, label, color, sym) in enumerate([('MV_low', 'MV', BLUE, 'o'), ('TT_low', 'TT', RUST, 's'),
                                                       ('MV_ctrl', 'MV controls', TEAL, 'D')]):
            marker(c, lookup(data, field=field, metric=key), -j+(1-k)*.20,
                   color, sym, label if j == 0 else None)
    layout(c, ['2 less 1', '3 less 2', 'Difference'], 'c    Lensing increments in the north',
           'Contrast on common strata' + unit, (-9., 8.))
    c.set_ylim(-2.61, 1.08)
    c.legend(loc='upper center', ncol=3, fontsize=8.7, columnspacing=1., handletextpad=.4)
    for j, field in enumerate(['MV_low', 'MV_long', 'MV_conservative', 'TT_low', 'MV_mf']):
        marker(d, lookup(data, field=field, metric='dominance'), -j, BLUE if not j else INK, 'o' if not j else 's')
    layout(d, ['MV to 800', 'MV to 600', 'MV to 400', 'TT to 800', 'Mean field'],
           'd    Do pairs involving C ≥ 3 dominate?', 'Large-C less small-C contribution' + unit, (-.16, .52))
    save(fig, 'tail_lensing')


if __name__ == '__main__':
    run()
