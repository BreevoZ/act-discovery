"""Z130. An angular deficit, its endpoint masks and response to DESI weights."""
import numpy as np
from .completeness_figures import read, save, lookup, RUST, BLUE, TEAL, GREY, INK
from .microwave_center_figures import canvas
from .radio_symmetric_figures import layout


def run():
    fig, (a, b, c, d) = canvas()
    fig.set_size_inches(12.15, 7.85)
    fig.subplots_adjust(left=.13, right=.969, top=.931, bottom=.095, wspace=.52, hspace=.5)
    profile = read('radio_incidence_offsets_profile').query("area == 'all'")
    matched = read('radio_incidence_depth_profile').query("area == 'all' and radius == 126")
    tests = read('radio_incidence_depth_test').query("width == 6")
    a.axhline(0., lw=.85, color=GREY)
    a.axvline(126., lw=.85, color=GREY, ls='--')
    for key, name, color, shape in [('A', 'LRG', BLUE, 's'), ('R', 'Random', INK, '^'),
                                     ('E', 'ELG', RUST, 'o')]:
        v = profile[(profile.control == 'pair') & (profile.contrast == key)].sort_values('radius')
        x, y, e = v.radius.values, v.value.values * 100., v.se.values * 196.
        a.fill_between(x, y-e, y+e, color=color, alpha=.18, lw=0.)
        a.plot(x, y, marker=shape, ms=3.8, color=color, lw=1.5, label=name)
    a.set(xlim=(0., 365.), xticks=np.arange(0, 361, 60), ylim=(-1.25, 2.7),
          xlabel='Nearest NVSS component within radius   [arcsec]',
          ylabel='On − offset   [percentage points]')
    a.set_title('a    Local control at 12′', loc='left', pad=11)
    a.legend(loc='upper right', handlelength=1.4, fontsize=8.8)
    for j, tag in enumerate(['raw', 'holes', 'pair', 'isotropic', 'weighted']):
        for key, name, color, offset, shape in [('E', 'ELG', RUST, .15, 'o'),
                                                 ('E-R', 'ELG − random', TEAL, -.15, 's')]:
            row = lookup(profile, control=tag, contrast=key, radius=126)
            b.errorbar(100. * row.value, -j + offset, xerr=196. * row.se, color=color, fmt=shape,
                       label=name if not j else None, lw=1.4, capsize=2.5, ms=4.4)
    layout(b, ['Unchecked', 'Map masks', 'All cuts', 'Random angle', 'Weighted'],
           'b    Offset selection at 126″', 'Local difference   [percentage points]', (-1.9, .13))
    b.set_ylim(-4.55, 1.35)
    for j, (tag, depth) in enumerate([('A-R', 'shallow'), ('A-R', 'deep'),
                                        ('E-R', 'shallow'), ('E-R', 'deep')]):
        for key, name, color, offset, shape in [('unit', 'Unit', BLUE, .15, 'o'),
                                                ('catalogue', 'Catalogue', RUST, -.15, 's')]:
            row = lookup(matched, side=depth, weights=key, contrast=tag)
            c.errorbar(100. * row.value, -j + offset, xerr=196. * row.se, color=color, fmt=shape,
                       label=name if not j else None, lw=1.4, capsize=2.5, ms=4.4)
    layout(c, ['LRG, shallow', 'LRG, deep', 'ELG, shallow', 'ELG, deep'],
           'c    Subtracting randoms in 156 cells', 'Local excess   [percentage points]', (-1.5, 3.5))
    c.set_ylim(-3.55, 1.13)
    for j, tag in enumerate(['A-R', 'E-R', 'A-E']):
        for key, name, color, offset, shape in [('unit', 'Unit', BLUE, .22, 'o'),
                    ('catalogue', 'Catalogue', RUST, 0., 's'), ('change', 'Change', INK, -.22, '^')]:
            row = lookup(tests, contrast=tag, weights=key)
            d.errorbar(100. * row.value, -j + offset, xerr=50. * (row.hi - row.lo), color=color,
                       fmt=shape, label=name if not j else None, lw=1.4, capsize=2.5, ms=4.4)
    layout(d, ['LRG − random', 'ELG − random', 'LRG − ELG'],
           'd    Deep minus shallow, joint 95%', 'Difference at 126″   [percentage points]', (-1.05, 1.3))
    d.set_ylim(-2.57, 1.03)
    for ax in (b, c, d):
        key = ax.legend(loc='upper center', ncol=3, columnspacing=1., handletextpad=.3, fontsize=8.8)
        key.set_frame_on(True)
        key.get_frame().set(facecolor='white', edgecolor='none', alpha=.99)
    save(fig, 'radio_incidence')


if __name__ == '__main__':
    run()
