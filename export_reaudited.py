#!/usr/bin/env python3
"""Recreate the exact archived 4S156 ABS/both-means atlas model design without PCA refitting."""
import argparse, hashlib, importlib, json, os, sys
from pathlib import Path
os.umask(0o077)
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key] = "1"
os.environ.setdefault("MPLBACKEND", "Agg")
import numpy as np
import pandas as pd
from rebuild_clinical import history, read, ids, column, CLINICAL

HERE = Path(__file__).resolve().parent
ROOT = Path("/data02/linzhenzong/GB2/Pan-neuro/C3_CV")
RUN = ROOT / "results_c3_7582/run_20261213_154153"
ATLAS = RUN / "atlases/atlas_fixed9_20261213_164001_371921"
TAGS = ("m3","m6","m12")
COV = ["gender","age","a_nihss","h_mrs","h_stroke","log_volume","d_hypt","d_diab","d_lipid","cst_load(%)","mean_fdc","mean_sdc"]

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def jsonread(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))

def close(a,b,msg,tol=1e-7):
    require(np.allclose(a,b,rtol=tol,atol=tol), f"{msg}: reconstructed={a}, archived={b}")

def archive_args(run, atlas, explicit):
    paths = [explicit] if explicit else sorted(run.glob("logs_*/pipeline_status.json"), reverse=True)
    for p in paths:
        m = jsonread(p)
        stage = m.get("stages",{}).get("atlases",{})
        if (not m.get("check_only") and Path(m["run_dir"]).resolve()==run and
            stage.get("returncode")==0 and Path(stage["output"]).resolve()==atlas.parent):
            return p, stage["arguments"]
    raise RuntimeError("No successful archived atlases stage found. Use --pipeline-status with the original successful pipeline_status.json.")

def load_new_clinical(merged_dir,mod):
    raw=read(merged_dir/"C3_clinical_7582_with_meanSDC_HSTROKE.csv")
    raw.index=pd.Index(ids(raw[column(raw,"selected_id")]),name="id")
    require(len(raw)==7582,"Expected 7582 unique clinical IDs")
    f=pd.DataFrame(index=raw.index)
    qc=[]
    def values(name):
        v=raw[column(raw,name)].map(history)
        return v
    def number(name,lower=None,upper=None,integer=False,target=None):
        v=values(name); z=pd.to_numeric(v,errors="coerce").astype(float)
        good=np.isfinite(z)
        if lower is not None: good &= z.ge(lower)
        if upper is not None: good &= z.le(upper)
        if integer: good &= z.mod(1).eq(0)
        bad=v.notna() & ~good
        z=z.where(good)
        key=target or name
        qc.append(dict(variable=key,source=name,n_valid=int(z.notna().sum()),n_missing_raw=int(v.isna().sum()),
                       n_invalid=int(bad.sum()),invalid_codes=json.dumps(v[bad].value_counts().to_dict()),
                       levels="",min=z.min(),max=z.max()))
        f[key]=z
    for name in ("gender","h_stroke","d_hypt","d_diab","d_lipid","h_mrs"):
        v=values(name)
        levels=set(v.dropna())
        if name=="h_mrs":
            allowed=set(map(str,range(6)))
        elif name=="h_stroke":
            allowed={"1","2"}
        else:
            allowed=levels if any(levels<=a for a in ({"0","1"},{"1","2"})) else set()
        require(bool(levels) and levels<=allowed,name+" has unexpected category codes "+str(sorted(levels))+"; verify data dictionary")
        f[name]=v
        qc.append(dict(variable=name,source=name,n_valid=int(v.notna().sum()),n_missing_raw=int(v.isna().sum()),
                       n_invalid=0,invalid_codes="",levels=json.dumps(v.value_counts().to_dict())))
    number("age",lower=0)
    number("a_nihss",lower=0,upper=42,integer=True)
    number("lesion_volume_ml",lower=0,target="volume_ml")
    f["log_volume"]=np.log1p(f.volume_ml)
    qc.append(dict(variable="log_volume",source="log1p(lesion_volume_ml)",n_valid=int(f.log_volume.notna().sum())))
    number("cst_load(%)",lower=0,upper=100)
    number("mean_sdc",lower=0)
    for t in TAGS: number(t+"_mrs",lower=0,upper=6,integer=True)
    require(f.h_stroke.notna().all(),"Latest H_STROKE missing")
    return f,pd.DataFrame(qc)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--source-run",type=Path,default=RUN)
    ap.add_argument("--atlas-run",type=Path,default=ATLAS)
    ap.add_argument("--pipeline-status",type=Path)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--merged-dir",type=Path,required=True)
    a=ap.parse_args()
    run=a.source_run.resolve(strict=True); atlas=a.atlas_run.resolve(strict=True)
    require(atlas.parent==run/"atlases","Atlas results must belong to source-run/atlases")
    out=a.out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    marker=out/"READY"
    marker.unlink(missing_ok=True)
    p, oldargs=archive_args(run,atlas,a.pipeline_status)
    locked=jsonread(atlas/"run_manifest.json")
    require(locked["status"]=="complete" and locked["mode"]=="ABS" and locked["baseline"]=="both-means",
            "Archive is not the complete ABS/both-means atlas run")
    sys.path.insert(0,str(HERE/"engine"))
    orig=importlib.import_module("20_compare_atlas_fixed9")
    from cv_inputs import _read_patients
    old_argv=sys.argv[:]
    try:
        sys.argv=["20_compare_atlas_fixed9.py",*oldargs]
        args=orig.parse_args()
    finally:
        sys.argv=old_argv
    require(args.mode=="ABS" and args.baseline=="both-means","Archived argument mismatch")
    meta=jsonread(run/"inputs/input_manifest.json")
    require(meta["settings"]["expected_count"]==7582,"Not the expanded 7582 clinical roster")
    for arg,name in [(t+"_fdnt",meta["visits"][t]) for t in TAGS]:
        source=Path(getattr(args,arg)).resolve(strict=True)
        require(source==(run/"inputs"/name).resolve(),"Prepared input path mismatch: "+str(source))
        require(hashlib.sha256(source.read_bytes()).hexdigest()==meta["prepared_sha256"][name],
                "Prepared input checksum mismatch: "+name)
    upstream=orig.core.get_upstream(); mod=upstream["06"]
    require(locked["upstream_commit"]==orig.core.UPSTREAM_REV,"Upstream code differs from archive")
    clinical=[*mod.clinical_candidate_covariates,"cst_load(%)"]
    adjustment=["mean_fdc","mean_sdc"]
    mod.known_continuous_covariates.add("mean_sdc")
    cov=clinical+adjustment
    require(set(cov)==set(COV) and len(cov)==12 and cov==locked["covariates"],"Covariates mismatch")
    print("Read ONLY archived FDC imaging inputs; all clinical fields come from the new table.",flush=True)
    ref={}
    id_col=args.fdnt_id_col.strip().lower()
    mean_col=args.mean_fdc_col.strip().lower()
    for t in TAGS:
        source=Path(getattr(args,t+"_fdnt"))
        imaging=_read_patients(source,t+" FDC imaging",id_col,mod)
        ref[t]=imaging.set_index(id_col,verify_integrity=True)[[*orig.FEATURES,mean_col]].rename(columns={mean_col:"mean_fdc"})
        ref[t]=ref[t].apply(pd.to_numeric,errors="raise").replace([np.inf,-np.inf],np.nan)
    matrices,means,issues=orig.read_atlases(args,ref,{"atlas_inputs":{}})
    require(not issues,"Atlas imaging input errors: "+str(issues))
    require((a.merged_dir/"READY").is_file(),"Merged inputs incomplete")
    new,clinical_qc=load_new_clinical(a.merged_dir,mod)
    clinical_qc.to_csv(out/"clinical_source_QC.csv",index=False)
    new.to_csv(out/"clinical_model_input.csv",index_label="id")
    old_sdc=means["4S156"]["mean_sdc"].reindex(new.index)
    sdc=new.mean_sdc
    same=np.isclose(old_sdc,sdc,rtol=1e-10,atol=1e-12,equal_nan=True)
    pd.DataFrame([dict(n_clinical=len(new),old_valid=int(old_sdc.notna().sum()),new_valid=int(sdc.notna().sum()),
        equal_including_missing=int(same.sum()),changed=int((~same).sum()),max_abs_difference=(old_sdc-sdc).abs().max())]).to_csv(out/"mean_SDC_comparison.csv",index=False)
    means["4S156"]["mean_sdc"]=sdc.rename("mean_sdc")
    # Use the full latest roster at every visit; frozen PC1 / three-atlas imaging coverage
    # restrict eligible patients. No original visit-clinical membership is imposed.
    newref={t:new[[*clinical,t+"_mrs"]].copy() for t in TAGS}
    common,frames,counts=orig.matched_samples(newref,matrices,means,clinical,adjustment,{})
    counts.to_csv(out/"sample_counts_before_frozen_roster.csv",index=False)
    archived=pd.read_csv(atlas/"pc1_mrs_ordinal.csv")
    archived=archived.loc[archived.atlas.eq("4S156") & archived["mode"].eq("ABS") & archived.baseline.eq("both-means")].set_index("timepoint")
    require(archived.index.is_unique and set(archived.index)==set(TAGS) and archived.status.eq("ok").all(),"Invalid original model results")
    # The immutable archived score roster, not newly available non-discovery imaging,
    # defines the fixed-nine cohort. Restrict to it before constructing final samples.
    frozen=pd.read_csv(atlas/"4S156/frozen9_scores.csv",dtype={"id":str}).set_index("id",verify_integrity=True)
    require(len(frozen)==7523 and archived.n_pca.eq(len(frozen)).all(),"Frozen PCA roster differs from archive")
    require(set(frozen.index)<=set(common),"Archived PCA IDs missing from current imaging/clinical roster")
    newref={t:fr.loc[fr.index.intersection(frozen.index)] for t,fr in newref.items()}
    common,frames,counts=orig.matched_samples(newref,matrices,means,clinical,adjustment,{})
    counts.to_csv(out/"sample_counts_reconstructed.csv",index=False)
    require(set(common)==set(frozen.index),"Frozen PCA roster mismatch")
    ff=atlas/"4S156/frozen9_formula.csv"
    formula=pd.read_csv(ff).set_index("feature",verify_integrity=True)
    features=list(orig.FEATURES)
    require(len(formula)==9 and set(formula.index)==set(features) and formula["mode"].eq("4S156").all() and
            formula.formula_scope.eq("pooled").all(),"Not the exact nine-feature pooled 4S156 formula")
    formula= formula.loc[features]
    w=formula.unit_pc1_fisher_z_weight
    intercept=formula.unit_pc1_intercept
    require(np.isfinite(w).all() and np.isfinite(intercept).all() and intercept.nunique()==1,"Invalid frozen score coefficients")
    z=matrices["4S156"].loc[common,features]
    score=z.dot(w)+intercept.iloc[0]
    sf=atlas/"4S156/frozen9_scores.csv"
    saved=pd.read_csv(sf,dtype={"id":str}).set_index("id",verify_integrity=True)
    saved=saved.pc1_in_frozen_sd
    require(set(saved.index)==set(common),"Frozen-score patient IDs differ from shared PCA roster")
    close(score.loc[saved.index],saved,"Frozen patient scores")
    score=saved
    audit=[]
    comparisons=[]
    for time in TAGS:
        outcome=time+"_mrs"
        f=frames["4S156",time][[outcome,*cov]].copy()
        f[outcome]=mod.valid_mrs(f[outcome])
        f["pc1"]=score.reindex(f.index)
        for k in [*cov,"pc1"]:
            if k in mod.known_categorical_covariates:
                v=f[k].astype(object); f[k]=v.where(~v.isin([np.inf,-np.inf]))
            else:
                f[k]=pd.to_numeric(f[k],errors="coerce").astype(float).replace([np.inf,-np.inf],np.nan)
        f=f.dropna()
        r=archived.loc[time]
        # Refit the updated Python model independently; do not force equality to archived coefficients.
        y,x,dropped=mod.build_design(f,outcome,[*cov,"pc1"])
        require(not dropped and y.index.equals(f.index),time+" invalid updated design")
        require(f[outcome].nunique()==7,time+" missing mRS levels; inspect sample")
        # Diagnose fitted-sample H_STROKE/mRS cells (including zero counts) and SDC distribution.
        pd.crosstab(f.h_stroke,f[outcome]).reindex(columns=range(7),fill_value=0).to_csv(out/f"{time}_h_stroke_by_mrs_model.csv")
        f.groupby(outcome).mean_sdc.agg(["count","mean","std","min","median","max"]).to_csv(out/f"{time}_mean_sdc_by_mrs.csv")
        fitted=orig.effects.fit_score_effect(f,outcome,cov,f.pc1,mod)
        require(fitted["n_model"]==len(f),time+" new model sample mismatch")
        # Reuse the exact standardized and one-hot design. Map all dummy columns back to their source predictor.
        groups={}
        for term in [*cov,"pc1"]:
            _,one,drop=mod.build_design(f,outcome,[term])
            require(not drop and len(one.columns)>0 and one.index.equals(x.index),time+" invalid term: "+term)
            for col in one.columns:
                require(col in x and col not in groups and np.allclose(one[col],x[col]),"Design mismatch: "+str(col))
                groups[col]=term
        require(set(groups)==set(x.columns),"Unmapped design columns")
        ren={c:("pc1" if c=="pc1" else f"x{i+1:02d}") for i,c in enumerate(x.columns)}
        data=x.rename(columns=ren).copy()
        data.insert(0,"mrs",y)
        # No patient identifiers exported into R or publication-ready tables.
        data.to_csv(out/f"{time}_design.csv",index=False)
        pd.DataFrame([{"column":ren[c],"original_column":c,"term":groups[c]} for c in x.columns]).to_csv(out/f"{time}_terms.csv",index=False)
        audit.append(dict(timepoint=time,n=len(f),n_mrs_levels=int(f[outcome].nunique()),n_design=x.shape[1],
                          expected_beta_per_model_sd=fitted["beta_per_model_sd"],expected_beta_per_input_unit=fitted["beta_per_input_unit"],
                          expected_or=fitted["or_per_input_unit"],expected_ll=fitted["llf_extended"],score_sd=fitted["score_sd_model"]))
        comparisons.append(dict(timepoint=time,n_archived=int(r.n_model),n_updated=len(f),
            or_archived=r.or_per_input_unit,or_updated=fitted["or_per_input_unit"],
            beta_archived=r.beta_per_input_unit,beta_updated=fitted["beta_per_input_unit"],
            ll_archived=r.llf_extended,ll_updated=fitted["llf_extended"],
            or_updated_low=fitted["or_per_input_unit_wald_low"],or_updated_high=fitted["or_per_input_unit_wald_high"]))
        print(f"[UPDATED] {time}: N={len(f)}, OR={fitted['or_per_input_unit']:.6f}",flush=True)
    pd.DataFrame(comparisons).to_csv(out/"archived_vs_updated_model.csv",index=False)
    pd.DataFrame(audit).to_csv(out/"model_reference.csv",index=False)
    (out/"provenance.json").write_text(json.dumps({"source_run":str(run),"atlas_run":str(atlas),"pipeline_status":str(p),
        "mode":"ABS","baseline":"both-means","pca_n":len(common),"features":features,"covariates":cov,
        "formula":str(ff),"frozen_scores":str(sf),"merged_dir":str(a.merged_dir),"clinical_source":str(CLINICAL),"clinical_policy":"all clinical predictors/CST/outcomes from newest CSV only; all 7582 considered at each visit; fixed original PCA scores; three-atlas imaging eligibility","reference_model":"updated Python fit, not archived coefficients"},indent=2),encoding="utf-8")
    marker.write_text("validated updated input export\n")
    print("EXPORT SUCCESS:",out,flush=True)

if __name__=="__main__":
    main()
