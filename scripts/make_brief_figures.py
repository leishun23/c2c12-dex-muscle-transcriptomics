"""Build the fixed three-figure display from verified, frozen result tables.

No model fitting, score alteration, gene selection, or new uncertainty calculation.
Run from the Brief package root. All writes remain in BRIEF_RUN.
"""
from pathlib import Path
import json
import hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Polygon
from PIL import Image

import os
RUN = Path(os.environ['C2C12_BRIEF_RUN_ROOT']).resolve()
ROOT = RUN.parent
PROV = json.loads((RUN / "audit/INPUT_PROVENANCE.json").read_text(encoding="utf-8-sig"))
SRC = Path(PROV["source_root"])
FIG = RUN / "figures"
SD = FIG / "source_data"
for p in (FIG, SD, RUN / "tables", RUN / "manuscript", RUN / "audit"):
    p.mkdir(parents=True, exist_ok=True)
assert (RUN / "ANALYSIS_ADDENDUM_LOCK.json").is_file(), "Requires the post-hoc execution lock"
assert len(pd.read_csv(SRC / "config/DEX_SIGNATURE_200.csv")) == 200

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.0,
    "axes.titlesize": 9.5, "axes.labelsize": 8.0,
    "xtick.labelsize": 7.5, "ytick.labelsize": 8.0,
    "axes.linewidth": 0.6, "svg.fonttype": "none",
    "pdf.fonttype": 42, "savefig.facecolor": "white",
})
BLUE = "#176C89"
TEAL = "#087F73"
ORANGE = "#B45D24"
GRAY = "#6E7983"
INK = "#18313C"
PALE = "#F0F5F7"
INPUTS = {}

def read(path):
    path = Path(path)
    INPUTS[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
    return pd.read_csv(path)

def dump(df, name):
    df.to_csv(SD / name, index=False, lineterminator="\n")

def pstr(v):
    return f"{v:.3g}"

def ci(r):
    def bound(v):
        return f"{v:.3f}" if 0 < abs(v) < .005 else f"{v:.2f}"
    return f"{r['beta']:.2f} [{bound(r['CI_low'])}, {bound(r['CI_high'])}]"

baseline = read(RUN / "results/baseline_reproduction.csv").set_index("cohort")
strict = read(RUN / "results/strict_reference_effects.csv").set_index("cohort")
meta = read(RUN / "results/meta_estimates.csv")
summary = meta.loc[meta.scope.eq("THREE_SARCOPENIA_COHORTS_FOCAL_EXPLORATORY")].iloc[0]
assert summary["method"] == "REML" and summary["test"] == "adhoc" and summary["k"] == 3
coverage = read(SRC / "results/integration/D_to_H_coverage.csv").set_index("cohort")
h_effect = read(SRC / "results/integration/H_to_D_program_effects.csv").set_index("cohort")
stability = read(RUN / "results/module_direction_stability.csv").set_index("module")
weights = read(SRC / "results/integration/human_discovery_module_weights.csv").set_index("module")
not_eval = read(SRC / "results/integration/not_evaluable_registry.csv")
module_names = {
    "M01": "SR calcium transport", "M02": "Muscle contraction", "M03": "Oxidative phosphorylation",
    "M04": "Proteasomal catabolism", "M05": "Autophagy", "M06": "ECM organization",
    "C01": "Glucocorticoid response", "C02": "ER stress response", "C03": "Myoblast differentiation",
}
for m in module_names:
    assert np.isclose(stability.loc[m, "frozen_beta"], weights.loc[m, "discovery_beta"], atol=1e-12)
    assert stability.loc[m, "frozen_sign"] == weights.loc[m, "weight_sign"]

# Table 1 is derived from the retained sample manifests, rather than raw study totals.
manifests = {}
accessions = {"HSS":"GSE111006", "JSS":"GSE111010", "SSS":"GSE111016", "PEREZ":"GSE167186"}
table = []
meta_rows = []
for c in ("HSS", "JSS", "SSS", "PEREZ"):
    d = read(SRC / f"data/public/prepared/{c}_sample_manifest.csv")
    eligible = d.primary_eligible.astype(str).str.lower().eq("true")
    d = d.loc[eligible].copy()
    manifests[c] = d
    ncase = int(d.group.eq("Impaired").sum())
    nref = int(d.group.eq("Reference").sum())
    assert len(d) == baseline.loc[c, "N"]
    role = ("Module discovery; DEX-program association" if c in ("HSS", "JSS") else
            "Same-study module holdout; DEX-program association" if c == "SSS" else
            "Different-study/phenotype module transfer; DEX-program association")
    definition = "Sarcopenia versus non-sarcopenia" if c != "PEREZ" else "Older impaired versus older healthy"
    table.append({
        "Dataset / source": f"{c} / {accessions[c]}",
        "Contrast / definition": definition,
        "Analyzed units / groups": f"{len(d)} men: {ncase} cases / {nref} references",
        "Sex / age (years)": f"Male; {d.age.min():g}–{d.age.max():g}",
        "Repeat design": "Cross-sectional; one sample per participant",
        "Coverage": f"DEX genes {int(coverage.loc[c,'mapped'])}/200; modules {int(h_effect.loc[c,'n_modules'])}/9",
        "Analysis role in V3": role,
    })
    meta_rows.append(dict(cohort=c, study="Migliavacca_2019" if c != "PEREZ" else "Perez_2022",
                          N=len(d), N_case=ncase, N_reference=nref, age_min=d.age.min(), age_max=d.age.max(),
                          sample_unit="participant", n_modules=int(h_effect.loc[c,"n_modules"])))
assert sum(len(d) for d in manifests.values()) == 171
priv = read(SRC / "data/private/sample_manifest.csv")
assert set(priv["sample"]) == {"V1","V2","V3","DEX1","DEX2","DEX3"}
ext = read(SRC / "data/public/external/GSE14901_sample_manifest.csv")
ext = ext.loc[ext.included_primary.astype(str).str.lower().eq("true")].copy()
assert len(ext) == 48 and ext.subject_id.nunique() == 24
assert set(ext.groupby("subject_id").size()) == {2}
table.insert(0, {
    "Dataset / source": "Private DEX / six archived RNA-seq samples",
    "Contrast / definition": "Mature C2C12 myotubes; DEX 75 μM, 24 h versus control",
    "Analyzed units / groups": "6 samples: 3 DEX / 3 control",
    "Sex / age (years)": "Cell line; not applicable",
    "Repeat design": "Unpaired samples; culture independence requires author confirmation",
    "Coverage": "DEX program source: 200 genes; human modules 8/9",
    "Analysis role in V3": "DEX-program derivation; exposed perturbation comparison for human modules",
})
table.append({
    "Dataset / source": "Disuse / GSE14901",
    "Contrast / definition": "14-day unilateral leg immobilization versus pre-cast",
    "Analyzed units / groups": "24 participants; 48 paired measurements",
    "Sex / age (years)": "12 men / 12 women; young adults; individual ages unavailable",
    "Repeat design": "Within-person paired; participant blocking",
    "Coverage": "Human modules 9/9; DEX program not evaluated",
    "Analysis role in V3": "External non-glucocorticoid comparison for human modules",
})
pd.DataFrame(table).to_csv(RUN / "tables/Table_1.csv", index=False, lineterminator="\n")
pd.DataFrame(meta_rows).to_csv(SD / "Table_1_cohort_metadata.csv", index=False)
dump(baseline.reset_index().merge(coverage.reset_index(), on="cohort"), "Figure_2A_original_cohort_effects.csv")
dump(summary.to_frame().T, "Figure_2A_three_cohort_posthoc_summary.csv")
dump(strict.reset_index(), "Figure_2B_strict_reference_effects.csv")
dump(baseline.loc[["HSS","JSS"]].reset_index(), "Figure_2B_original_comparators.csv")
targets = ["SSS", "PEREZ", "DEX", "GSE14901"]
dump(h_effect.loc[targets].reset_index(), "Figure_3A_human_program_transfer.csv")
dump(stability.reset_index().merge(weights.reset_index(), on="module"), "Figure_3B_discovery_direction_stability.csv")
dump(not_eval, "Figure_3_module_not_evaluable.csv")

def save(fig, name):
    fig.savefig(FIG / f"{name}.svg", bbox_inches=None)
    fig.savefig(FIG / f"{name}.png", dpi=600, bbox_inches=None)
    # Journal TIFFs must have three RGB channels; matplotlib's TIFF export
    # otherwise preserves an opaque fourth alpha channel. The white-background
    # PNG is lossless, so dropping its verified fully opaque alpha changes no RGB pixel.
    with Image.open(FIG / f"{name}.png") as png:
        if "A" in png.getbands():
            assert png.getchannel("A").getextrema() == (255, 255), "Unexpected transparent figure background"
        png.convert("RGB").save(FIG / f"{name}.tiff", format="TIFF", dpi=(600,600), compression="tiff_lzw")
    fig.savefig(FIG / f"{name}_preview.png", dpi=160, bbox_inches=None)
    plt.close(fig)

def text(fig, x, y, txt, **kwargs):
    return fig.text(x, y, txt, color=INK, **kwargs)

def box(ax, x, y, w, h, title, body, color=BLUE, face=PALE, title_size=9, body_size=8):
    p = FancyBboxPatch((x,y), w,h, boxstyle="round,pad=0.006,rounding_size=0.013",
                       linewidth=0.8, edgecolor=color, facecolor=face, transform=ax.transAxes)
    ax.add_patch(p)
    ax.text(x+.015,y+h-.025,title,va="top",ha="left",fontsize=title_size,fontweight="bold",color=color,transform=ax.transAxes)
    ax.text(x+.015,y+h-.071,body,va="top",ha="left",fontsize=body_size,color=INK,linespacing=1.4,transform=ax.transAxes)

# Figure 1: arrows denote analyses that actually ran. No DEX-program -> disuse arrow.
fig = plt.figure(figsize=(7.2,6.45))
ax = fig.add_axes([0,0,1,1]); ax.set_axis_off()
text(fig,.045,.971,"FIGURE 1  |  Fixed programs and analysis populations",fontsize=11,fontweight="bold",va="top")
text(fig,.045,.927,"Data units retained from V3",fontsize=9,fontweight="bold")
box(ax,.045,.730,.268,.175,"DEX perturbation","6 cell samples\n3 control + 3 DEX\n75 μM DEX · 24 h",color=ORANGE)
box(ax,.337,.730,.365,.175,"Human aging cohorts","171 men · 4 cohorts · 2 studies\nHSS 40 / JSS 39 / SSS 39\nPEREZ 53",color=BLUE)
box(ax,.726,.730,.229,.175,"Human disuse","24 participants\n48 paired measurements\nPre-cast and day 14",color=TEAL,body_size=7.8)

text(fig,.045,.684,"A  Human-derived module program — original V3 primary route",fontsize=9.4,fontweight="bold")
box(ax,.045,.434,.330,.208,"HSS + JSS discovery","79 men · 13 cases / 66 references\n9 fixed GO modules\nInverse-variance pooled directions\nEqual-magnitude signs (−1 or +1)",color=BLUE,body_size=7.9)
box(ax,.442,.434,.513,.208,"Frozen directions applied to target contexts","SSS: same-study holdout · 39 men · 9/9 modules\nPEREZ: different phenotype/study · 53 men · 7/9\nDEX: exposed perturbation comparison · 6 samples · 8/9\nDisuse: external paired comparison · 24 people · 9/9",color=BLUE,body_size=7.65)
ax.add_patch(FancyArrowPatch((.384,.538),(.433,.538),arrowstyle="-|>",mutation_scale=14,lw=1.25,color=BLUE,transform=ax.transAxes))

text(fig,.045,.386,"B  DEX-derived 200-gene program — original V3 secondary route",fontsize=9.4,fontweight="bold")
box(ax,.045,.170,.330,.175,"Fixed DEX gene program","3 DEX versus 3 control samples\n200 one-to-one orthologue genes\nSigned, weighted within-sample ranks",color=ORANGE,body_size=7.9)
box(ax,.442,.170,.513,.175,"Four retained age-adjusted human associations","HSS: 187/200 genes  |  JSS: 183/200 genes\nSSS: 184/200 genes  |  PEREZ: 117/200 genes\nOriginal within-cohort score standardization preserved\nOriginal four-test BH family retained",color=ORANGE,body_size=7.8)
ax.add_patch(FancyArrowPatch((.384,.257),(.433,.257),arrowstyle="-|>",mutation_scale=14,lw=1.25,color=ORANGE,transform=ax.transAxes))
text(fig,.045,.125,"Brief additions after V3 results were known",fontsize=9,fontweight="bold")
text(fig,.045,.088,"Three-cohort exploratory summary  •  Strict HSS/JSS references  •  Reused direction diagnostics",fontsize=8.1)
text(fig,.045,.043,"Different score constructions; these routes do not constitute a symmetric algorithm comparison.",fontsize=8.1)
save(fig,"Figure_1")
nodes = [
    ("DEX",6,"cell samples","3 DEX / 3 control", "perturbation source and target"),
    ("HSS",40,"participants","4 cases / 36 references","human module discovery"),
    ("JSS",39,"participants","9 cases / 30 references","human module discovery"),
    ("SSS",39,"participants","19 cases / 20 references","same-study human holdout"),
    ("PEREZ",53,"participants","24 impaired / 29 healthy","different-study and phenotype human transfer"),
    ("GSE14901",24,"participants","48 paired measurements","human-program disuse transfer"),
]
dump(pd.DataFrame(nodes,columns=["node","analysis_unit_count","unit","groups_or_measurements","role"]),"Figure_1_nodes.csv")
edges = [("HSS+JSS","human_module_sign_program",c,"V3_PRIMARY") for c in targets]
edges += [("DEX","DEX_200_gene_program",c,"V3_SECONDARY") for c in ["HSS","JSS","SSS","PEREZ"]]
dump(pd.DataFrame(edges,columns=["source","program","target","original_role"]),"Figure_1_executed_routes.csv")

def forest_axis(fig, rect, xlim, ylim):
    a=fig.add_axes(rect)
    a.set_xlim(*xlim); a.set_ylim(*ylim)
    a.axvline(0,color="#9DAAB2",lw=.8,zorder=0)
    a.grid(axis="x",color="#E6ECF0",lw=.5,zorder=-1)
    a.set_yticks([])
    for s in ("left","right","top"): a.spines[s].set_visible(False)
    a.spines["bottom"].set_color("#9DAAB2")
    a.tick_params(axis="x",length=3)
    return a

def yfig(a,y):
    return fig.transFigure.inverted().transform(a.transData.transform((0,y)))[1]

def error(a,r,y,color=BLUE,marker="o"):
    a.plot([r["CI_low"],r["CI_high"]],[y,y],color=color,lw=1.45,solid_capstyle="round")
    a.plot([r["CI_low"],r["CI_low"]],[y-.075,y+.075],color=color,lw=.8)
    a.plot([r["CI_high"],r["CI_high"]],[y-.075,y+.075],color=color,lw=.8)
    a.plot(r["beta"],y,marker=marker,markersize=4.7,color=color)

# Figure 2 retains original families and separates construct-specific pooling.
fig=plt.figure(figsize=(7.2,7.5))
text(fig,.045,.968,"FIGURE 2  |  DEX-derived program in human cohorts",fontsize=11,fontweight="bold",va="top")
text(fig,.045,.919,"A  Original cohort effects and the post-hoc three-cohort summary",fontsize=9.4,fontweight="bold")
a=forest_axis(fig,[.265,.472,.390,.393],(-.85,2.20),(-.6,5.8))
a.set_xticks([-.5,0,.5,1,1.5,2])
a.set_xlabel("Score difference (original cohort SD units)",labelpad=4)
text(fig,.045,.882,"Cohort · cases / references\nDEX genes available",fontsize=7.8,fontweight="bold",va="top")
text(fig,.675,.882,"β [95% CI]\nOriginal BH4",fontsize=7.8,fontweight="bold",va="top")
for c,y in [("HSS",5),("JSS",4),("SSS",3),("PEREZ",.15)]:
    r=baseline.loc[c]; error(a,r,y,color=BLUE if c!="PEREZ" else ORANGE)
    yy=yfig(a,y)
    text(fig,.045,yy+.007,f"{c} · {int(r.N_case)} / {int(r.N_reference)}",fontsize=8.6,fontweight="bold",va="center")
    fig.text(.045,yy-.017,f"{int(coverage.loc[c,'mapped'])}/200 genes",fontsize=7.6,color=GRAY,va="center")
    text(fig,.675,yy+.007,ci(r),fontsize=8.0,va="center")
    fig.text(.675,yy-.017,f"q = {pstr(r.FDR_4)}",fontsize=7.6,color=GRAY,va="center")
y=1.65
a.add_patch(Polygon([[summary.CI_low,y],[summary.beta,y+.14],[summary.CI_high,y],[summary.beta,y-.14]],closed=True,facecolor=TEAL,edgecolor=TEAL,lw=.9))
yy=yfig(a,y)
text(fig,.045,yy+.011,"HSS + JSS + SSS",fontsize=8.1,fontweight="bold",va="center")
fig.text(.045,yy-.013,"Post hoc · REML + safeguarded HK",fontsize=6.9,color=TEAL,va="center")
text(fig,.675,yy+.007,ci(summary),fontsize=8.0,va="center")
fig.text(.675,yy-.017,f"p = {pstr(summary.PValue)} (unadjusted)",fontsize=7.3,color=TEAL,va="center")
liney=yfig(a,.88)
fig.add_artist(plt.Line2D([.045,.958],[liney,liney],transform=fig.transFigure,color="#B8C6CE",lw=.6))
text(fig,.045,liney-.018,"PEREZ: a different functional-impairment definition; shown separately",fontsize=7.3)
text(fig,.045,.402,f"Three-cohort summary: k = 3; τ² = {summary.tau2:.2f}; I² = {summary.I2:.0f}%; Q = {summary.Q:.2f}. Small-k uncertainty remains.",fontsize=7.7)

text(fig,.045,.351,"B  Strict-reference sensitivity (post hoc; HSS and JSS only)",fontsize=9.4,fontweight="bold")
b=forest_axis(fig,[.265,.135,.390,.164],(-.85,2.20),(-.4,3.8))
b.set_xticks([-.5,0,.5,1,1.5,2]); b.set_xlabel("Same original score units; no restandardization",labelpad=4)
text(fig,.675,.318,"β [95% CI]",fontsize=7.8,fontweight="bold")
for c,ys in [("HSS",[3.2,2.35]),("JSS",[.9,.05])]:
    for kind,y,r,col in [("Original",ys[0],baseline.loc[c],GRAY),("Strict",ys[1],strict.loc[c],TEAL)]:
        error(b,r,y,color=col,marker="o" if kind=="Original" else "s")
        yy=yfig(b,y)
        text(fig,.045,yy,f"{c} {kind.lower()} · {int(r.N_case)} / {int(r.N_reference)}",fontsize=7.9,va="center")
        text(fig,.675,yy,ci(r),fontsize=8,va="center")
text(fig,.045,.057,f"Strict-reference BH2: HSS q = {pstr(strict.loc['HSS','FDR_strict_2'])}; JSS q = {pstr(strict.loc['JSS','FDR_strict_2'])}. All original cases retained.",fontsize=7.7)
text(fig,.045,.028,"Original and strict comparisons are nested. SSS/PEREZ: matching individual flags unavailable.",fontsize=7.7)
save(fig,"Figure_2")

# Figure 3: unchanged human-derived signs and reused discovery-only diagnostics.
fig=plt.figure(figsize=(7.2,7.8))
text(fig,.045,.970,"FIGURE 3  |  Human-derived module transfer and direction stability",fontsize=10.4,fontweight="bold",va="top")
text(fig,.045,.918,"A  Original human-derived composite applied to target contexts",fontsize=9.3,fontweight="bold")
a=forest_axis(fig,[.282,.614,.378,.236],(-3.4,1.55),(-.55,3.9))
a.set_xticks([-3,-2,-1,0,1]); a.set_xlabel("Composite-score difference (target-cohort SD units)",labelpad=4)
text(fig,.045,.876,"Target · analysis units\nAvailable modules",fontsize=7.8,fontweight="bold",va="top")
text(fig,.685,.876,"β [95% CI]\nOriginal unadjusted p",fontsize=7.8,fontweight="bold",va="top")
for c,y in zip(targets,[3.15,2.15,1.15,.15]):
    r=h_effect.loc[c]; error(a,r,y,color=BLUE)
    yy=yfig(a,y)
    labels={"SSS":"SSS · 39 men","PEREZ":"PEREZ · 53 men","DEX":"DEX · 6 cell samples","GSE14901":"Disuse · 24 paired people"}
    text(fig,.045,yy+.006,labels[c],fontsize=8.0,fontweight="bold",va="center")
    fig.text(.045,yy-.017,f"{int(r.n_modules)}/9 modules",fontsize=7.4,color=GRAY,va="center")
    text(fig,.685,yy+.006,ci(r),fontsize=7.9,va="center")
    fig.text(.685,yy-.017,f"p = {pstr(r.PValue)}",fontsize=7.4,color=GRAY,va="center")
text(fig,.045,.550,"DEX M01: 9 genes, below the 10-gene minimum. PEREZ M06/C01: below coverage threshold.",fontsize=7.6)
text(fig,.045,.516,"B  Discovery-only direction diagnostic (reused; no sign or weight changes)",fontsize=9.3,fontweight="bold")
b=fig.add_axes([.368,.136,.338,.323])
b.set_xlim(0,50); b.set_ylim(-.65,8.65)
b.set_yticks([]); b.set_xticks([0,10,20,30,40,50])
b.grid(axis="x",color="#E6ECF0",lw=.5,zorder=0)
for s in ("left","right","top"): b.spines[s].set_visible(False)
b.spines["bottom"].set_color("#9DAAB2")
b.set_xlabel("Bootstraps with reversed sign (%)",labelpad=4)
text(fig,.045,.479,"Fixed module",fontsize=7.8,fontweight="bold")
text(fig,.747,.479,"Frozen sign; discovery β (SE)",fontsize=7.4,fontweight="bold")
for y,m in zip(range(8,-1,-1),module_names):
    r=stability.loc[m]; val=100*r.flip_sign_fraction
    col=BLUE if m.startswith("M") else ORANGE
    b.barh(y,val,height=.56,color=col,zorder=2)
    b.text(min(val+.8,47.6),y,f"{val:.2f}",va="center",ha="left",fontsize=7.3,color=INK)
    yy=yfig(b,y)
    text(fig,.045,yy,f"{m}  {module_names[m]}",fontsize=7.7,va="center")
    sign="+1" if r.frozen_sign>0 else "−1"
    text(fig,.747,yy,f"{sign}; {r.frozen_beta:+.3f} ({r.frozen_SE:.3f})",fontsize=7.1,va="center")
text(fig,.045,.065,"HSS/JSS: 79 participants, 13 cases; 2,000 stratified participant bootstraps. Flip rates are not p values.",fontsize=7.6)
text(fig,.045,.033,"Nine overlapping GO modules include glucocorticoid response, ER stress and myoblast differentiation.",fontsize=7.6)
save(fig,"Figure_3")

(RUN / "tables/Table_1_NOTES_EN.md").write_text("""Table 1. Data sources, analysis populations and retained program coverage.

Counts are for the frozen V3 comparisons used in this Brief. HSS, JSS and SSS are participant-disjoint cohorts from one study (Migliavacca et al., 2019; super-series GSE111017); PEREZ is a second study. HSS/JSS discovery comprises 79 men, including 13 cases. SSS contributes 39 of 40 deposited participants after the original eligibility/QC exclusion. PEREZ uses 53 older men (24 impaired, 29 healthy); 19 younger participants and four unmatched/unclassified bulk records are outside this comparison. This totals 171 men across four human aging cohorts, not four independent studies. The non-sarcopenic reference label does not require absence of every low-mass/low-function component. PEREZ uses a different impairment construct. Strict-reference changes in HSS/JSS are shown separately in Figure 2 and do not replace these original populations.

The DEX coverage denominator is the frozen 200-gene program. Human-module coverage denotes the number of evaluable modules of the nine fixed modules; these counts do not mean every member was measured. DEX M01 had nine genes and failed the ten-gene minimum; PEREZ M06 and C01 failed the prespecified coverage requirement. GSE14901 includes 24 paired participants and 48 measurements, not 48 independent people. Its 48-hour measurements were not analyzed. Individual disuse ages were not included in the archived sample manifest; no age range has been imputed. Private samples were analyzed without pairing, and independent culture, batch, and vehicle records remain subject to author confirmation. DEX, dexamethasone; ER, endoplasmic reticulum; GO, Gene Ontology.
""",encoding="utf-8")

qa={"source_mode":PROV["source_mode"],"source_read_only":True,"new_statistical_models_run":False,
    "expected_main_figures":3,"expected_main_tables":1,"human_cohort_N":171,
    "human_source_studies":2,"private_samples":6,"disuse_participants":24,"disuse_measurements":48,
    "stability_modules":9,"stability_recomputed":False,"inputs":INPUTS,"figures":[]}
for n in (1,2,3):
    for extn in ("png","tiff","svg"):
        p=FIG / f"Figure_{n}.{extn}"
        rec={"path":p.relative_to(RUN).as_posix(),"bytes":p.stat().st_size,"sha256":hashlib.sha256(p.read_bytes()).hexdigest()}
        if extn != "svg":
            with Image.open(p) as im:
                rec.update(width_pixels=im.width,height_pixels=im.height,dpi=[float(x) for x in im.info.get("dpi",[])],mode=im.mode)
        qa["figures"].append(rec)
qa["visual_review_status"]="PENDING_REVIEW_OF_RENDERED_PREVIEWS"
(RUN / "audit/FIGURE_QA.json").write_text(json.dumps(qa,indent=2),encoding="utf-8")
print(json.dumps({k:qa[k] for k in ["expected_main_figures","expected_main_tables","human_cohort_N","private_samples","disuse_participants","disuse_measurements"]}))
