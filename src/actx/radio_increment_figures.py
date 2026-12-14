"""Z133. Where the response comes from in depth and discrete completeness."""
import numpy as np
from .completeness_figures import read, save, lookup, BLUE, RUST, TEAL, INK
from .microwave_center_figures import canvas
from .radio_symmetric_figures import layout, marker
from .radio_increment import TILES, STEPS


def joint(ax, data, keys, color):
    for i, key in enumerate(keys):
        row = lookup(data, metric=key)
        ax.errorbar(row.value * 1000., -i, xerr=(row.hi-row.lo)*500., color=color,
                    fmt='o', capsize=2.3, ms=5., lw=1.6)


def run():
    fig, (a, b, c, d) = canvas()
    fig.set_size_inches(11.7, 7.7)
    fig.subplots_adjust(left=.126, right=.97, top=.925, bottom=.1, wspace=.5, hspace=.55)
    primary = read('radio_increment_test').query("width == 6")
    support = read('radio_increment_support').query("zbin == -1")
    pieces = read('radio_increment_pieces').query(
        "radius == 2.1 and field == 'y4' and area == 'joint' and kind == 'value'")
    joint(a, primary, TILES, BLUE)
    joint(c, primary, STEPS, TEAL)
    unit = '   [10⁻⁹]'
    layout(a, ['One', 'Two', 'Three', 'Four or more'], 'a    Number of DESI tiles',
           'Change in y' + unit, (-1., 26.))
    for area, name, color, sym, dy in [('middle', 'Middle RA', BLUE, 'o', -13),
                                        ('outer', 'Outer RA', RUST, 's', 7)]:
        part = support[support.area == area].set_index('tile').loc[TILES[::-1]]
        b.plot(100.*part.q, 1000.*part.change, color=color, marker=sym, ms=5., lw=1.3, label=name)
        for x, y, text in zip(100.*part.q, 1000.*part.change, ['4+', '3', '2', '1'], strict=True):
            b.annotate(text, (x, y), xytext=(0, dy), textcoords='offset points',
                       fontsize=8., color=color, ha='center')
    b.set(xlim=(0., 24.), ylim=(-1., 26.), ylabel='Change in y' + unit, xlabel='Mass redistributed   [%]')
    b.set_title('b    Response by region and tile count', loc='left', pad=11)
    b.legend(loc='upper left', fontsize=9.)
    layout(c, ['First extra', 'Second extra', 'All further'], 'c    Steps in completeness weight',
           'Contribution to change in y' + unit, (-.25, 5.6))
    for i in range(8):
        marker(d, lookup(pieces, number=i+1), -i, INK if i < 2 else RUST, 'o')
    layout(d, np.arange(1, 9), 'd    Contribution at each weight C',
           'Stratum-centered contribution' + unit, (-.45, 4.))
    save(fig, 'radio_increment')


if __name__ == '__main__':
    run()
