"""Z140. Prediction interval display with disjoint sky and band diagnostics."""
from .completeness_figures import read, save, lookup, BLUE, RUST, GREY, TEAL, INK
from .microwave_center_figures import canvas
from .radio_symmetric_figures import layout


def mark(ax, row, i, color, fmt='o', label=None):
    ax.errorbar(row.value*1000., -i, xerr=(row.hi-row.value)*1000., fmt=fmt, color=color,
                ms=5.2, lw=1.6, capsize=2.8, label=label, zorder=4)


def run():
    fig, (a,b,c,d) = canvas()
    fig.set_size_inches(12.,8.55)
    fig.subplots_adjust(left=.142,right=.965,top=.925,bottom=.092,wspace=.53,hspace=.52)
    modes = read('tail_transfer_modes')
    for key, name, color in [('broad','Broad',TEAL), ('mid','Middle',BLUE), ('high','High',RUST)]:
        sel = modes[modes.tag == key]
        a.plot(sel.ell, sel.response, label=name, color=color, lw=1.8)
    a.axvline(11000., lw=1.1, ls='--', c=GREY)
    a.axhline(0., c=GREY, lw=.85)
    a.set_title('a    Concentrated filters', pad=11, loc='left')
    a.set(xlabel='Multipole', ylabel='Signed response', xlim=(0., 18000.),
          ylim=(-.068, .97), xticks=[0,4000,8000,12000,16000])
    a.legend(loc='upper right', fontsize=9.3)
    a.annotate('11,000', xy=(11000.,.4), xytext=(8400., .47), fontsize=8.7, color=INK,
               arrowprops=dict(arrowstyle='-',lw=.8,color=GREY))
    main = read('tail_transfer_primary').query('width==6')
    aux = read('tail_transfer_auxiliary').query('width==6 and area=="joint"')
    band = read('tail_transfer_bands').query('width==6 and area=="joint"')
    tags = ['paired','outside','separated','cells','full']
    labels = ['Lensing set','Complement','Over 30′ away','Other cells','Union']
    for i,sample in enumerate(tags):
        src = main if sample=='outside' else aux
        color = RUST if i==1 else (TEAL if i in (2,3) else INK)
        for ax, key in [(b, '21'),(c, 'broad')]:
            mark(ax, lookup(src, sample=sample, window=key), i, color, 's' if i==1 else 'o')
        mark(d, lookup(band,sample=sample, window='mid_minus_broad'),i-.15,BLUE,'o',
             'Middle less broad' if not i else None)
        mark(d, lookup(band,sample=sample, window='high'),i+.15,RUST,'s','High' if not i else None)
    layout(b,labels,'b    Positive prediction at 2.1′','Change in single less standard   [10⁻⁹]',(-1.,7.))
    layout(c,labels,'c    Negative broad prediction','Change in single less standard   [10⁻⁹]',(-1.,.15))
    layout(d,labels,'d    Dependence on angular band','Paired change in y   [10⁻⁹]',(-1.6,3.3))
    d.set_ylim(-4.65, 1.37)
    d.legend(loc='upper center', ncol=2, fontsize=8.9, handletextpad=.4,
             frameon=True,facecolor='white', framealpha=1.,edgecolor='none')
    save(fig,'tail_transfer')


if __name__ == '__main__':
    run()
