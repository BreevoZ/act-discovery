"""Z136. Compare increments at identical LRGs without a division by a noisy level."""
import numpy as np
from .completeness_figures import read, save, lookup, BLUE, RUST, GREY, INK, TEAL
from .microwave_center_figures import canvas
from .radio_symmetric_figures import layout, marker


def ellipse(ax, row, start, unit, color, name):
    indices = range(start, start+2)
    center = np.array([row[f'x{k}'] for k in indices]) / unit
    v = np.array([[row[f'cov{min(i,j)}{max(i,j)}'] for j in indices] for i in indices])
    t = np.linspace(0., 2.*np.pi, 361)
    pts = center[:, None] + np.linalg.cholesky(v*row.critical) @ np.array([np.cos(t), np.sin(t)]) / unit
    ax.plot(pts[0], pts[1], color=color, lw=1.25)
    ax.fill(pts[0], pts[1], color=color, alpha=.11)
    ax.plot([0., center[0]], [0., center[1]], color=color, lw=1.2)
    ax.scatter(*center, c=color, label=name, s=20., zorder=4)


def run():
    fig, (a, b, c, d) = canvas()
    fig.set_size_inches(12., 8.55)
    fig.subplots_adjust(left=.108, right=.968, top=.93, bottom=.091, wspace=.44, hspace=.56)
    tab = read('tail_shape_effects').query("tag == 'act' and cut == 'all' and area == 'joint'")
    row = lookup(read('tail_shape_rank'), tag='act', cut='all', width=6, left='y4_21', right='mv_low')
    curve = read('tail_shape_profile')
    for j, key in enumerate(['c1', 'c2', 'c3']):
        marker(a, lookup(tab, metric=key, field='y4_21'), -j, RUST, 's')
        for k, (field, name, color, mark) in enumerate([('mv_low', 'MV', BLUE, 'o'),
                            ('pol_low', 'Polarization', TEAL, 's'), ('mv_control', 'Controls', INK, 'D')]):
            marker(b, lookup(tab, metric=key, field=field), -j+.20*(1-k),
                   color, mark, name if j == 0 else None)
    lab = ['C = 1', 'C = 2', 'C = 3']
    layout(a, lab, 'a    ACT y on shared sky', 'Compensated y at 2.1′   [10⁻⁹]', (-12., 128.))
    layout(b, lab, 'b    ACT lensing at the same galaxies', 'Filtered convergence   [10⁻³]', (-4., 6.))
    b.set_ylim(-2.61, 1.04)
    b.legend(loc='upper center', ncol=3, fontsize=8.6, handletextpad=.4, columnspacing=1.2)
    c.axvline(0., lw=.8, color=GREY, zorder=0)
    c.axhline(0., lw=.8, color=GREY, zorder=0)
    ellipse(c, row, 0, .1, RUST, 'y / 10⁻⁷')
    ellipse(c, row, 2, .004, BLUE, 'κ / 0.004')
    c.set(xlim=(-.53, 1.47), ylim=(-.51, 1.24), xlabel='First change   (2 less 1)',
          ylabel='Second change   (3 less 2)')
    c.set_aspect('equal', adjustable='box')
    c.set_title('c    Two directions', loc='left', pad=11)
    c.legend(loc='upper right', fontsize=8.8, handletextpad=.4)
    d.plot(curve.angle, curve.statistic, c=INK, lw=1.7)
    d.axhline(row.critical, color=BLUE, lw=1.3, ls='--', label='Two components')
    d.axhline(row.boot_critical, color=TEAL, lw=1.3, ls=':', label='Full bootstrap')
    d.scatter(row.angle, row.minimum, c=RUST, s=22., zorder=4)
    d.annotate(f'Minimum {row.minimum:.2f}', (row.angle, row.minimum),
               xytext=(0, 46), textcoords='offset points', ha='center', fontsize=9., color=RUST,
               arrowprops=dict(arrowstyle='-', lw=.9, color=RUST))
    d.set_title('d    Testing a common direction', loc='left', pad=11)
    d.set(xlim=(-90., 90.), ylim=(0., 92.), xlabel='Orientation of line   [degrees]',
          ylabel='Projected test statistic', xticks=np.arange(-90, 91, 30))
    d.legend(loc='upper center', ncol=2, fontsize=8.8, columnspacing=1.1)
    save(fig, 'tail_shape')


if __name__ == '__main__':
    run()
