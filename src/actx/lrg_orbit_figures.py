"""Z147. Direct radial profiles and simultaneous angular decomposition."""
import numpy as np

from . import lrg_orbit as m
from .lrg_alignment_figures import point, canvas, layout, read, lookup, save, BLUE, TEAL, GREY, RUST, INK


def profiles(raw):
    n,v = m.extract(raw,2)
    counts = v[:,1,:,:-1,0]
    if np.any(counts<=0.):
        raise ValueError("unrepresented random profile")
    profile = v[:,1,:,:-1,2]/counts
    pg = v[:,0,:,:-1,3]/n[:,0,None,None]
    pr = v[:,1,:,:-1,3]/n[:,1,None,None]
    dp = pg-pr
    expected = dp*profile
    mean = v[:,1,:,:-1,2].sum(axis=2)/counts.sum(axis=2)
    radial = expected-mean[:,:,None]*dp
    target = m.estimate(raw)[:,:2,0]
    np.testing.assert_allclose(radial.sum(axis=2),target,atol=1.e-13)
    return np.stack([profile,pg,pr,dp,expected,radial],axis=-1)


def table():
    levels, n, groups, site = m.load()
    blocks = m.r.group(levels,m.pack(n,groups,site),(6,0))
    names = (m.r.ORDERS,list(range(6)),["mean","LRG","random","dp","forecast","radial"])
    h = m.m.o.geo.ARCMIN/2.
    edge = np.arcsin(np.sqrt(np.arange(7)/6.)*np.sin(2.1*h))/h
    rows = []
    for row in m.r.prior.point_rows(blocks,profiles,["order","bin","term"],names):
        k = row["bin"]
        rows.append(dict(inner=edge[k],outer=edge[k+1],**row))
    m.a.write("profile",rows)


def run():
    table()
    fig, (a,b,c,d) = canvas()
    fig.set_size_inches(12.4, 8.35)
    fig.subplots_adjust(left=.154, right=.958, top=.923, bottom=.095, wspace=.56, hspace=.59)
    v = read("lrg_orbit_profile")
    test = read("lrg_orbit_test").query("width==6")
    obs = read("lrg_orbit_effects").query("nb==6 and field=='y4' and order=='sum'")
    for ax, name, scale, title, ylabel in [
            (a,"mean",1.,"a    Profile at random sightlines","Mean around circle   [10⁻⁶]"),
            (b,"dp",1.e6,"b    Change in event probability","LRG − random   [per million]")]:
        for i,(key,label,col,marker) in enumerate([
                ("foreground","Cluster in front",TEAL,"s"),("background","Cluster behind",RUST,"o")]):
            p = v[(v["order"]==key) & (v.term==name)]
            x = 2.1*np.sqrt((p["bin"]+.5)/6.)
            ax.errorbar(x+(i-.5)*.042,p.value*scale,yerr=1.96*p.se*scale,label=label,c=col,fmt=marker+"-",
                        ms=5.,capsize=2.2,lw=1.55)
        ax.set(xlabel="Distance to ACT centre   [arcmin]",ylabel=ylabel,xlim=(.44,2.14))
        ax.set_title(title,loc="left",pad=11)
        ax.axhline(0.,color=GREY,lw=.7)
        ax.legend(frameon=False,fontsize=9.4,loc="upper right")
    for i, term in enumerate(["radius","system","angle","residual"]):
        point(c,lookup(test,term=term),i,[TEAL,BLUE,RUST,INK][i],1000.,True,"s")
    layout(c,["Radius","Systems in bin","Direction","Residual"],
           "c    Beyond a constant profile","Contribution to y change   [10⁻⁹]",(-.137,.773))
    c.axhline(-2.5,c=GREY,lw=.6,alpha=.65)
    for i,(case,label) in enumerate([("default","Original"),("complete","Full circle"),("even","Even"),
                        ("odd","Odd"),("radio","Radio clear"),("no_public_spec","Spectroscopic")]):
        point(d,lookup(obs,case=case,term="angle"),i,RUST if i==0 else BLUE)
    layout(d,["Main","All angles valid","Even angles","Odd angles","Radio clear","Spec. excl. PublicSpec"],
           "d    Directional contribution","Contribution to y change   [10⁻⁹]",(-.08,.093))
    save(fig,"lrg_orbit")


if __name__ == "__main__":
    run()
