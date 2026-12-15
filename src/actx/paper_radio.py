"""Radio selection on the actual sky and conditional reference samples."""
from .paper_figures import (
    GREY, GRID, INK, LIGHT, Y,
    axes, canvas, estimate, forest, heading, interval, key, one, save,
)

PRIMARY = dict(width=6, offset=0)
JOINT = ("lo", "hi")


def reference():
    fig = canvas(2.73)
    heading(fig, .005, "(a)  Mean after selection")
    heading(fig, .522, "(b)  Effect of the disk cut")
    a = forest(fig, .114, .47, ["Uncut", "Disk", "Annulus", "Joint"], (-24, 65),
               [-20, 0, 20, 40, 60], "Compensated " + r"$y$ " + Y, bottom=.21, top=.77)
    b = forest(fig, .65, .972, ["Inner disk", "Annulus", "Difference"], (-28, 29),
               [-20, -10, 0, 10, 20], "Change in " + r"$y$ " + Y, bottom=.21, top=.77)
    choices = [(.15, "galaxy", "Galaxies", INK, "o"),
               (.384, "random", "Randoms", GREY, "s"),
               (.615, "residual", "Galaxies minus randoms", INK, "D")]
    for j, (x, name, label, col, marker) in enumerate(choices):
        key(fig, x, .845, label, col, marker, hollow=j == 2)
        q = dict(test="main", radius=2.1, map="y4", sample=name)
        for i, stage in enumerate(("all", "D", "A", "joint")):
            r = one("radio_random_profile", stage=stage, field="ap", **q)
            interval(a, i+(j-1)*.256, estimate(r, 1000), col, marker, hollow=j == 2)
        for i, field in enumerate(("disk", "annulus", "ap")):
            r = one("radio_random_profile", stage="D_change", field=field, **q)
            interval(b, i+(j-1)*.24, estimate(r, 1000), col, marker, hollow=j == 2)
    a.axhline(.5, color=GRID, lw=.7)
    b.axhline(1.5, color=GRID, lw=.7)
    save(fig, "reference", "Selection by NVSS components for a 2.1 arcmin aperture")


def south():
    fig = canvas(2.32)
    heading(fig, .005, "(a)  Uniform positions")
    heading(fig, .53, "(b)  Same sky, different surveys")
    key(fig, .1, .831, "South", INK, "o")
    key(fig, .29, .831, "North", GREY, "s", hollow=True)
    key(fig, .64, .831, "SUMSS", INK, "o")
    key(fig, .83, .831, "NVSS", GREY, "s", hollow=True)
    a = forest(fig, .111, .465, ["Disk", "Annulus", "Joint"], (-23, 30),
               [-20, -10, 0, 10, 20, 30], "Change in " + r"$y$ " + Y, bottom=.257, top=.74)
    b = forest(fig, .651, .97, ["Full", "20 mJy"], (10, 50),
               [10, 20, 30, 40, 50], "Disk less annulus " + Y, ref=None, bottom=.257, top=.74)
    for j, (area, survey, color, marker) in enumerate([("south", "SUMSS", INK, "o"),
                                                       ("north", "NVSS", GREY, "s")]):
        for i, stage in enumerate(("D_change", "A_change", "joint_change")):
            r = one("radio_uniform_profile", area=area, case="main", stage=stage, map="y4", field="ap")
            interval(a, i+(j-.5)*.33, estimate(r, 1000), color, marker, hollow=j == 1)
        for i, cut in enumerate(("full", "flux20")):
            r = one("radio_uniform_profile", area="strip", case=survey+"_"+cut,
                    stage="exchange", map="y4", field="ap")
            interval(b, i+(j-.5)*.31, estimate(r, 1000), color, marker, hollow=j == 1)
    save(fig, "south", "The sign of the radio cut on disjoint southern sky")


def scales():
    fig = canvas(2.4)
    choices = [(.279, 1.2, INK, "o", "-"), (.486, 2.1, GREY, "^", "--"),
               (.694, 2.4, INK, "s", ":")]
    fig.text(.084, .84, "Radio radius", va="center", size=9.5)
    for x, v, color, marker, style in choices:
        key(fig, x, .84, f"{v} arcmin", color, marker, line=style, hollow=marker == "s")
    for j, (sample, title) in enumerate([("galaxy", "(a)  Galaxies"), ("random", "(b)  Randoms"),
                                          ("residual", "(c)  Difference")]):
        x = .077+j*.322
        heading(fig, x, title)
        ax = axes(fig, x, x+.253, bottom=.236, top=.752)
        ax.set(xlim=(1.04, 2.57), xticks=[1.2, 2.1, 2.4])
        if j < 2:
            ax.set(ylim=(-1.5, 27), yticks=[0, 5, 10, 15, 20, 25])
        else:
            ax.set(ylim=(-7, 9.5), yticks=[-6, -3, 0, 3, 6, 9])
        ax.axhline(0, color=GREY, lw=.75)
        if j == 0:
            ax.set_ylabel("Shift " + Y)
        for k, (_, v, col, marker, style) in enumerate(choices):
            radii = [1.2, 2.1, 2.4]
            data = [one("radio_scales_main", case="main", sample=sample, cut="D", layer="y4",
                        field="ap", aperture=r, veto=v) for r in radii]
            ax.errorbar([r+(k-1)*.046 for r in radii], [1000*float(t["value"]) for t in data],
                        yerr=[1000*float(t["se"]) for t in data], color=col, marker=marker,
                        ls=style, mfc="white" if marker == "s" else col, lw=1.05,
                        elinewidth=.9, ms=4.1, capsize=1.8)
    fig.text(.524, .042, "Microwave aperture radius [arcmin]", ha="center", va="bottom")
    save(fig, "scales", "Varying the microwave and radio radii independently")


def boundary():
    fig = canvas(2.13)
    heading(fig, .005, "(a)  Change at 2.1 arcmin")
    heading(fig, .517, "(b)  Aperture dependence")
    labels = ["Neither", "Galaxies", "Randoms", "Both"]
    a = forest(fig, .124, .465, labels, (-7.8, 8.7), [-6, -3, 0, 3, 6],
               r"Difference $X$ " + Y, bottom=.283, top=.815)
    b = forest(fig, .649, .972, labels, (-14, 1), [-12, -9, -6, -3, 0],
               r"Aperture term $P$ " + Y, bottom=.283, top=.815)
    for ax, mode in [(a, "center"), (b, "aperture")]:
        for i, case in enumerate(["original", "galaxy_only", "reference_only", "symmetric"]):
            r = one("radio_symmetric_main", area="act", weight="full", case=case, term=mode)
            interval(ax, i, estimate(r, 1000), INK if i == 3 else GREY, "s" if i == 3 else "o")
        ax.axhline(2.5, lw=.7, color=GRID)
    save(fig, "boundary", "Applying the same ACT cluster exclusion to both populations")


def predict():
    fig = canvas(2.45)
    heading(fig, .005, "(a)  Fixed aperture")
    heading(fig, .517, "(b)  Expanded model")
    key(fig, .04, .837, "Distance", INK, "o")
    key(fig, .235, .837, "Add flux and multiplicity", GREY, "s", hollow=True)
    a = forest(fig, .102, .46, ["60″", "126″"], (-8, 2.6), [-8, -6, -4, -2, 0, 2],
               "Prediction error " + Y, bottom=.25)
    b = forest(fig, .63, .973, [r"Close $C$", r"Other $H$", r"Sum $P$"],
               (-4, 3.3), [-4, -2, 0, 2], "Prediction error " + Y, top=.8, bottom=.25)
    for ax in (a, b):
        ax.axvspan(-2, 2, lw=0, color=LIGHT, zorder=0)
    for j, term in enumerate(("X60", "X126")):
        old = one("radio_transport_test", model="fine", term=term, **PRIMARY)
        new = one("radio_marks_test", model="joint", term=term, contrast="error", **PRIMARY)
        interval(a, j-.145, estimate(old, 1000, value="error", band=JOINT), INK)
        interval(a, j+.145, estimate(new, 1000, band=JOINT), GREY, "s", hollow=True)
    for j, term in enumerate(("C", "H", "P")):
        r = one("radio_marks_main", model="joint", validation="joint",
                sample="residual", term=term, layer="y4")
        interval(b, j, estimate(r, 1000, value="error"), GREY, "s", hollow=True)
    b.axhline(1.5, lw=.7, color=GRID)
    save(fig, "predict", "Observed minus predicted radio response on opposite regions")


def tracers():
    fig = canvas(2.63)
    heading(fig, .005, "(a)  Prediction by tracer")
    heading(fig, .529, "(b)  Radio incidence at ELGs")
    a = forest(fig, .154, .472, ["LRG", "ELG", "LRG − ELG", "Matched z"],
               (-9, 3.5), [-8, -6, -4, -2, 0, 2], "Prediction error " + Y, bottom=.226, top=.813)
    b = forest(fig, .613, .972, ["10″", "60″", "126″"], (-1.12, .132),
               [-1., -.75, -.5, -.25, 0.], "Difference [percentage points]", bottom=.226)
    key(fig, .549, .845, "ELG", INK, "o")
    key(fig, .694, .845, "ELG minus randoms", GREY, "s", hollow=True)
    for i, label in enumerate(("paired_A", "paired_E", "paired_A-E", "overlap_A-E")):
        r = one("radio_populations_test", family="union", label=label, **PRIMARY)
        interval(a, i, estimate(r, 1000, value="error", band=JOINT),
                 INK if i > 1 else GREY, "D" if i > 1 else "o", hollow=i == 3)
    a.axhline(1.5, color=GRID, lw=.7)
    for i, r in enumerate((10, 60, 126)):
        for j, contrast in enumerate(["E", "E-R"]):
            row = one("radio_incidence_offsets_test", contrast=contrast, radius=r, **PRIMARY)
            interval(b, i+(j-.5)*.316, estimate(row, 100, band=JOINT),
                     INK if j == 0 else GREY, "o" if j == 0 else "s", hollow=j == 1)
    save(fig, "tracers", "Radio prediction and incidence at two DESI galaxy populations")


def run():
    reference()
    south()
    scales()
    boundary()
    predict()
    tracers()
