"""Z120. ACT field selection across independently varied physical radii."""
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from .completeness_figures import read, save, lookup, INK, TEAL, BLUE, GREY, RUST
from .microwave_center_figures import canvas


def panel(ax, data, label, lo, hi):
    r = [1.2, 2.1, 2.4]
    points = [lookup(data, aperture=a, veto=v) for a in r for v in r]
    val, err = np.array([(x.value, x.se) for x in points]).T.reshape(2, 3, 3) * 1.e3
    cmap = LinearSegmentedColormap.from_list('radio', [RUST, '#f8f7f2', BLUE]
                                           if lo < 0 else ['#f8f7f2', BLUE])
    ax.imshow(val, aspect='auto', cmap=cmap, vmin=lo, vmax=hi, interpolation='nearest')
    for i, j in np.ndindex(3, 3):
        value = val[i, j]
        col = 'white' if abs(value) > .60 * hi else INK
        ax.text(j, i - .105, f'{value:+.2f}'.replace('-', '−'), color=col,
                ha='center', va='center', fontsize=13, weight='bold')
        ax.text(j, i + .17, f'± {err[i, j]:.2f}', color=col, va='center',
                ha='center', fontsize=10)
    for k in (.5, 1.5):
        ax.axvline(k, lw=2., color='white')
        ax.axhline(k, lw=2., color='white')
    ax.set(xticks=np.arange(3), yticks=np.arange(3), xticklabels=r, yticklabels=r,
           xlabel='Radio exclusion radius   [arcmin]', ylabel='ACT aperture   [arcmin]')
    ax.tick_params(length=0, pad=5.)
    for x in ax.spines.values():
        x.set_visible(False)
    ax.set_title(label, loc='left', pad=10)


def run():
    fig, (a, b, c, d) = canvas()
    fig.set_size_inches(11.3, 7.8)
    fig.subplots_adjust(left=.10, right=.972, wspace=.49, hspace=.52)
    t = read('radio_scales_main')
    main = t[(t['case'] == 'main') & (t.cut == 'D') & (t.field == 'ap') & (t.layer == 'y4')]
    panel(a, main[main['sample'] == 'galaxy'], 'a    Change at galaxies', 0., 25.)
    panel(b, main[main['sample'] == 'random'], 'b    Change at survey randoms', 0., 25.)
    panel(c, main[main['sample'] == 'residual'], 'c    Galaxies minus randoms', -8., 8.)
    controls = read('radio_scales_retained_contrast')
    d.axvline(0., c=GREY, lw=1.)
    order = [('common', 'raw', 'Common support'), ('common', 'adjusted', 'Conditional null'),
             ('five', 'raw', 'At least five'), ('prior_overlap', 'raw', 'Optical weights'),
             ('all', 'raw', 'All anchors'), ('all_outside', 'raw', 'Outside 10′')]
    for j, (case, sample, label) in enumerate(order):
        row = lookup(controls, case=case, sample=sample, width=6, term='aperture')
        color = TEAL if j == 0 else INK
        d.errorbar(row.value * 1000., -j, xerr=row.se * 1960., c=color,
                   lw=1.6, capsize=2.5, marker='o' if j == 0 else 's', ms=5.)
    d.set(yticks=-np.arange(len(order)), yticklabels=[x[-1] for x in order],
          xlim=(-15., 1.), ylim=(-5.6, .6), xticks=[-15, -12, -9, -6, -3, 0],
          xlabel='Effect of aperture radius   [10⁻⁹]')
    d.spines['left'].set_visible(False)
    d.tick_params(axis='y', length=0, pad=5.)
    d.set_title('d    Paired aperture contrast', loc='left', pad=10)
    save(fig, 'radio_scales')


if __name__ == '__main__':
    run()
