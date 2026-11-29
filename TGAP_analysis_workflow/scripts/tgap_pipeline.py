#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
TGAP analysis pipeline
Input-defined gene library; reference-annotation CDS mapping; genotype and phenotype
association; global BH-FDR; OR-union favorable haplotypes; F/N/U/NO_QC status
matrices; pairwise hybrid scoring; and diagnostic marker search.

The gene library and module assignments are supplied by the user. All annotated CDS
features are considered for gene-level variant mapping.
It keeps biallelic A/C/G/T SNPs only; indels and multiallelic records are audited.
Reference REF/ALT swaps are accompanied by genotype allele-index inversion.
Variant order within each gene follows the source VCF order.

Association follows the recovered original method: one-way ANOVA, minimum
20 observations per common haplotype, minimum 10 observations per ANOVA group,
trait-specific major haplotype as reference, and GLOBAL BH-FDR across all tests.
Favorable haplotypes follow the multi-trait OR rule: any positive effect with
global FDR <= 0.05 qualifies; significant negative effects are retained as
trade-offs and do not veto favorable status.

The genotype panel and matched phenotype panel are kept distinct.
Formula B = 0.60*Q + 0.25*G + 0.15*D.

IMPORTANT: compare the rebuilt CDS marker set with the historical 20,378
Stage-10 markers. This script does not force-filter data to reach 20,378.
"""

from __future__ import annotations
import argparse, gzip, itertools, json, re, sys, traceback
from bisect import bisect_right
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import f_oneway
from statsmodels.stats.multitest import multipletests

# ============================== CONFIG =======================================
# All analysis parameters below are retained from the uploaded source script.
# Only file paths are loaded from config.json, so the package can run on another
# workstation/HPC without editing this analysis code.
PACKAGE_DIR = Path(__file__).resolve().parent.parent
ROOT = PACKAGE_DIR
GENE_LIBRARY = PACKAGE_DIR / "input/gene_library.tsv"
GFF3 = PACKAGE_DIR / "input/reference.gff3"
REFERENCE_FASTA = PACKAGE_DIR / "input/reference.fa"
REFERENCE_FAI = Path(str(REFERENCE_FASTA) + ".fai")
RAW_VCF = PACKAGE_DIR / "input/genotypes.vcf.gz"
PHENOTYPE_FILE = PACKAGE_DIR / "input/phenotypes.tsv"
SAMPLE_AUDIT_FILE = PACKAGE_DIR / "input/sample_id_audit.tsv"
OUT = PACKAGE_DIR / "results/tgap_analysis"


def configure_runtime():
    """Load external file paths from JSON; leave all analysis rules unchanged."""
    parser = argparse.ArgumentParser(
        description="TGAP analysis pipeline"
    )
    parser.add_argument(
        "--config",
        default=str(PACKAGE_DIR / "config.json"),
        help="JSON configuration file (default: package/config.json)"
    )
    args = parser.parse_args()
    config_path = Path(args.config).expanduser().resolve()
    if not config_path.is_file():
        raise FileNotFoundError(f"Configuration file not found: {config_path}")
    cfg = json.loads(config_path.read_text(encoding="utf-8"))
    base = config_path.parent

    def resolve_path(value, root):
        if value is None or str(value).strip() == "":
            return None
        p = Path(str(value)).expanduser()
        return p.resolve() if p.is_absolute() else (root / p).resolve()

    global ROOT, GENE_LIBRARY, GFF3, REFERENCE_FASTA, REFERENCE_FAI
    global RAW_VCF, PHENOTYPE_FILE, SAMPLE_AUDIT_FILE, OUT

    ROOT = resolve_path(cfg.get("project_root", "."), base)
    inputs = cfg.get("inputs", {})
    required = [
        "gene_library", "gff3", "reference_fasta", "raw_vcf",
        "phenotype_file", "sample_audit_file"
    ]
    missing = [key for key in required if key not in inputs]
    if missing:
        raise ValueError(f"Missing input path keys in config: {missing}")

    GENE_LIBRARY = resolve_path(inputs["gene_library"], ROOT)
    GFF3 = resolve_path(inputs["gff3"], ROOT)
    REFERENCE_FASTA = resolve_path(inputs["reference_fasta"], ROOT)
    REFERENCE_FAI = resolve_path(
        inputs.get("reference_fai") or (str(REFERENCE_FASTA) + ".fai"), ROOT
    )
    RAW_VCF = resolve_path(inputs["raw_vcf"], ROOT)
    PHENOTYPE_FILE = resolve_path(inputs["phenotype_file"], ROOT)
    SAMPLE_AUDIT_FILE = resolve_path(inputs["sample_audit_file"], ROOT)
    OUT = resolve_path(
        cfg.get("output_dir", "results/tgap_analysis"), ROOT
    )

    log("Configuration:", config_path)
    log("Project root:", ROOT)
    log("Output directory:", OUT)

COMMON_FREQ, MIN_HAP_N = 0.05, 20
ANOVA_MIN_N, FDR_CUTOFF = 10, 0.05
WQ, WG, WD = 0.60, 0.25, 0.15
MIN_CALL_RATE = 0.0
GENE_RE = re.compile(r"(Zm\d+d\d+)", re.I)
DNA = {"A","C","G","T"}
MISSING_GT = {"", ".", "./.", ".|.", "NA", "NAN"}
META_COLS = {"Sample","Original_Sample","VCF_ID","Normalized_ID","Status",
             "dataset_name","*dataset_name","*stock_name","genus","species",
             "*sample_id","site_name","data_year","Material","Accession","ID"}

def log(*x): print(*x, flush=True)
def check_file(p, label):
    if not p.is_file(): raise FileNotFoundError(f"{label} not found: {p}")
def clean(x):
    s = "" if x is None else str(x).strip()
    return "" if s.upper() in {"NA","N/A","NAN","NONE","NULL","."} else s
def norm_chr(x):
    s = re.sub(r"^(chr|chromosome)", "", clean(x), flags=re.I)
    try: return str(int(float(s)))
    except Exception: return s
def gene_id(x):
    m = GENE_RE.search(str(x))
    return m.group(1) if m else None
def read_table(path, label):
    check_file(path, label)
    sep = "\t" if path.suffix.lower() in {".tsv",".txt"} else ","
    d = pd.read_csv(path, sep=sep, dtype=str, encoding="utf-8-sig",
                    keep_default_na=False, low_memory=False)
    d.columns = [str(c).strip().lstrip("\ufeff") for c in d.columns]
    if d.columns.duplicated().any(): raise ValueError(f"Duplicate columns in {label}")
    return d
def write(df, name):
    p = OUT / name
    if p.exists(): raise FileExistsError(f"Refusing to overwrite {p}")
    df.to_csv(p, sep="\t", index=False, encoding="utf-8-sig")
    log("WROTE", p, len(df), "rows")
    return p

def load_gene_library():
    d = read_table(GENE_LIBRARY, "gene library")
    if "Gene_ID" not in d: raise ValueError("Gene library lacks Gene_ID")
    mc = next((c for c in ["Module","Gene_module","Functional_module"] if c in d), None)
    if not mc: raise ValueError("Gene library lacks a module column")
    d = d[["Gene_ID",mc]].copy()
    d.columns = ["Gene_ID","Module"]
    d["Gene_ID"] = d["Gene_ID"].map(gene_id)
    d["Module"] = d["Module"].map(clean)
    d = d.dropna(subset=["Gene_ID"]).reset_index(drop=True)
    if d.empty:
        raise ValueError("Gene library contains no valid gene records")
    if d["Gene_ID"].duplicated().any():
        duplicates = d.loc[d["Gene_ID"].duplicated(keep=False), "Gene_ID"].unique().tolist()
        raise ValueError(f"Gene library contains duplicate Gene_ID values: {duplicates[:10]}")
    required_modules = {"ETC", "PS-LH", "Carbon", "N_recycling", "AA", "TOR_SnRK1"}
    observed_modules = set(d["Module"])
    if observed_modules != required_modules:
        missing = sorted(required_modules - observed_modules)
        extra = sorted(observed_modules - required_modules)
        raise ValueError(f"Module labels do not match the analysis framework; missing={missing}, extra={extra}")
    return d

class FastaReader:
    def __init__(self, fasta, fai):
        check_file(fasta,"reference FASTA"); check_file(fai,"reference FASTA index")
        self.fasta, self.index = fasta, {}
        with fai.open() as f:
            for line in f:
                z=line.rstrip("\n").split("\t")
                if len(z)>=5:
                    self.index[norm_chr(z[0])] = (int(z[1]),int(z[2]),int(z[3]),int(z[4]))
        self.h=None
    def __enter__(self):
        self.h=self.fasta.open("rb"); return self
    def __exit__(self,*args):
        if self.h: self.h.close()
    def base(self,chrom,pos):
        rec=self.index.get(norm_chr(chrom))
        if rec is None: return None,"MISSING_CONTIG"
        length,offset,lb,lw=rec
        if pos<1 or pos>length: return None,"OUT_OF_RANGE"
        p0=pos-1; self.h.seek(offset+(p0//lb)*lw+(p0%lb))
        b=self.h.read(1)
        return (b.decode().upper(),"PASS") if b else (None,"FASTA_READ_ERROR")

def attrs(s):
    out={}
    for t in s.split(";"):
        if "=" in t:
            k,v=t.split("=",1); out[k.strip()]=v.strip()
    return out

def parse_gff3(gene_df):
    targets=set(gene_df.Gene_ID)
    tx_to_gene={}
    regions={}
    cds=defaultdict(list)
    with GFF3.open(encoding="utf-8") as f:
        for line in f:
            if not line.strip() or line.startswith("#"): continue
            z=line.rstrip("\n").split("\t")
            if len(z)!=9: continue
            chrom,source,feature,start,end,score,strand,phase,at=z
            a=attrs(at); feature=feature.lower()
            st,en=int(start),int(end)
            if feature=="gene":
                g=gene_id(a.get("ID","")+";"+a.get("Name","")+";"+at)
                if g in targets:
                    regions[g]={"Gene_ID":g,"Module":MODULE_MAP[g],"CHROM":norm_chr(chrom),
                                "GFF_CHROM":chrom,"Start":st,"End":en,"Strand":strand}
            elif feature in {"mrna","transcript"}:
                tid=a.get("ID",""); g=gene_id(a.get("Parent","")) or gene_id(at)
                if tid and g in targets: tx_to_gene[tid]=g
            elif feature=="cds":
                for tid in a.get("Parent","").split(","):
                    g=tx_to_gene.get(tid) or gene_id(at)
                    if g in targets:
                        cds[norm_chr(chrom)].append((st,en,g,tid,strand,phase))
    missing=targets-set(regions)
    if missing: raise ValueError(f"{len(missing)} genes lack GFF3 gene records: {sorted(missing)[:20]}")
    for c in cds: cds[c].sort(key=lambda x:(x[0],x[1],x[2],x[3]))
    return regions,cds,tx_to_gene

def invert_gt(gt):
    sep="|" if "|" in gt else "/"
    out=[]
    for a in gt.split(sep):
        if a==".": out.append(".")
        elif a=="0": out.append("1")
        elif a=="1": out.append("0")
        else: raise ValueError(f"Unexpected allele index after REF/ALT swap: {gt}")
    return sep.join(out)
def get_gt(sample, fmt):
    keys=fmt.split(":"); vals=sample.split(":")
    return dict(zip(keys,vals)).get("GT",".")

def build_cds_index(cds):
    index = {}
    for chrom, intervals in cds.items():
        starts = [x[0] for x in intervals]
        prefix_max_end = []
        running = 0
        for x in intervals:
            running = max(running, x[1])
            prefix_max_end.append(running)
        index[chrom] = (intervals, starts, prefix_max_end)
    return index

def overlapping(index,chrom,pos):
    item = index.get(norm_chr(chrom))
    if item is None:
        return []
    intervals, starts, prefix_max_end = item
    i = bisect_right(starts,pos)-1
    hits = []
    while i >= 0 and prefix_max_end[i] >= pos:
        x = intervals[i]
        if x[0] <= pos <= x[1]:
            hits.append(x)
        i -= 1
    return hits

def extract_cds_vcf(gene_df, cds, fasta):
    samples=[]; gv=defaultdict(list); audit=[]; seen=set(); counts=Counter()
    cds_index = build_cds_index(cds)
    with gzip.open(RAW_VCF,"rt",encoding="utf-8") as f:
        for line in f:
            if line.startswith("##"): continue
            if line.startswith("#CHROM"):
                h=line.rstrip("\n").split("\t"); samples=h[9:]
                if not samples: raise ValueError("VCF header contains no samples")
                if len(set(samples))!=len(samples): raise ValueError("Duplicate VCF sample IDs")
                continue
            if not line or line.startswith("#"): continue
            z=line.rstrip("\n").split("\t")
            if len(z)<10: continue
            chrom,pos_s,vid,ref,alt=z[:5]; pos=int(pos_s)
            hits=overlapping(cds_index,chrom,pos)
            if not hits: continue
            counts["CDS_OVERLAP_RECORDS"]+=1
            if len(ref)!=1 or len(alt)!=1 or ref not in DNA or alt not in DNA or alt==ref:
                counts["EXCLUDED_NON_BIALLELIC_SNP"]+=1
                audit.append({"CHROM":norm_chr(chrom),"POS":pos,"ID":vid,"REF":ref,"ALT":alt,
                              "Status":"EXCLUDED_NON_BIALLELIC_SNP"})
                continue
            ref_base,bs=fasta.base(chrom,pos); swap=False; ru,au=ref,alt
            if bs=="PASS" and ref==ref_base: status="REF_MATCHES_REFERENCE"
            elif bs=="PASS" and alt==ref_base:
                status="ALT_MATCHES_REFERENCE_SWAP"; ru,au=alt,ref; swap=True
            else: status="REF_MISMATCH_UNRESOLVED" if bs=="PASS" else bs
            if status not in {"REF_MATCHES_REFERENCE","ALT_MATCHES_REFERENCE_SWAP"}:
                counts[status]+=1
                audit.append({"CHROM":norm_chr(chrom),"POS":pos,"ID":vid,"REF":ref,"ALT":alt,
                              "Reference_base":ref_base,"Status":status})
                continue
            fmt=z[8]; gts=[get_gt(x,fmt) for x in z[9:]]
            if swap: gts=[invert_gt(x) for x in gts]
            if len(gts)!=len(samples): raise ValueError(f"GT count mismatch {chrom}:{pos}")
            called=sum(x not in MISSING_GT and "." not in x for x in gts)
            cr=called/len(samples)
            if cr<MIN_CALL_RATE: continue
            for st,en,g,tid,strand,phase in hits:
                key=(g,norm_chr(chrom),pos,ru,au)
                if key in seen: continue
                seen.add(key)
                gv[g].append({"Gene_ID":g,"Module":MODULE_MAP[g],"CHROM":norm_chr(chrom),
                              "POS":pos,"ID":vid,"REF":ru,"ALT":au,
                              "Variant_key":f"{norm_chr(chrom)}_{pos}_{ru}_{au}",
                              "Transcript_ID":tid,"Strand":strand,"CDS_phase":phase,
                              "Reference_REF_status":status,"REF_ALT_swapped":int(swap),
                              "Call_rate":cr,"GT":gts})
            counts[status]+=1
            audit.append({"CHROM":norm_chr(chrom),"POS":pos,"ID":vid,"REF_original":ref,
                          "ALT_original":alt,"REF_normalized":ru,"ALT_normalized":au,
                          "Reference_base":ref_base,"Status":status,"REF_ALT_swapped":int(swap),
                          "Call_rate":cr,"Mapped_genes":";".join(sorted({x[2] for x in hits}))})
    if not samples: raise ValueError("VCF header not found or sample count is zero")
    return samples,gv,pd.DataFrame(audit),counts


# ======================== HAPLOTYPES AND PHENOTYPES ==========================
def build_haplotypes(samples, gene_variants, gene_df):
    order=[]; pat=[]; freq=[]; hm=pd.DataFrame({"Sample":samples})
    for g in gene_df.Gene_ID:
        vv=gene_variants.get(g,[])
        if not vv: continue
        # Do not reorder variants by genomic coordinate: retain VCF-native order.
        for i,v in enumerate(vv,1):
            v["Variant_order"]=i
            order.append({k:v.get(k,"") for k in [
                "Gene_ID","Module","Variant_order","Variant_key","CHROM","POS",
                "REF","ALT","Transcript_ID","Reference_REF_status","Call_rate"]})
        patterns=["|".join(v["GT"][i] for v in vv) for i in range(len(samples))]
        complete=[all(x not in MISSING_GT and "." not in x for x in p.split("|"))
                  for p in patterns]
        cnt=Counter(p for p,ok in zip(patterns,complete) if ok)
        p2h={}; hi=1
        for pattern,n in cnt.items():
            if n/len(samples)>=COMMON_FREQ: p2h[pattern]=f"Hap{hi}"; hi+=1
            else: p2h[pattern]="Rare"
        labels=[p2h[p] if ok else "U" for p,ok in zip(patterns,complete)]
        hm[g]=labels
        for hap,n in Counter(labels).items():
            freq.append({"Gene_ID":g,"Module":MODULE_MAP[g],"Haplotype":hap,
                         "Sample_number":n,"Frequency":n/len(samples),
                         "Variant_number":len(vv),
                         "N_exact_patterns_collapsed":sum(v==hap for v in p2h.values())})
        for s,pattern,hap,ok in zip(samples,patterns,labels,complete):
            pat.append({"Sample":s,"Gene_ID":g,"Variant_pattern":pattern,
                        "Haplotype":hap,"N_variants":len(vv),
                        "Genotype_complete":int(ok)})
    return hm,pd.DataFrame(order),pd.DataFrame(pat),pd.DataFrame(freq)

def phenotype_merge(hm):
    ph=read_table(PHENOTYPE_FILE,"phenotype file")
    au=read_table(SAMPLE_AUDIT_FILE,"sample ID audit")
    if "VCF_ID" not in ph: raise ValueError("Phenotype table lacks VCF_ID")
    if not {"VCF_ID","Normalized_ID","Status"}.issubset(au.columns):
        raise ValueError("Sample audit must contain VCF_ID, Normalized_ID, Status")
    au=au[au.Status.str.upper().str.strip()=="MATCHED"].copy()
    au["VCF_ID"]=au.VCF_ID.map(clean); au["Normalized_ID"]=au.Normalized_ID.map(clean)
    if au.VCF_ID.duplicated().any(): raise ValueError("Duplicate VCF_ID in matched sample audit")
    idmap=dict(zip(au.VCF_ID,au.Normalized_ID))
    h=hm.copy(); h["Original_Sample"]=h.Sample; h["Normalized_ID"]=h.Sample.map(idmap)
    h=h.dropna(subset=["Normalized_ID"])
    ph=ph.copy(); ph["VCF_ID"]=ph.VCF_ID.map(clean); ph["Normalized_ID"]=ph.VCF_ID.map(idmap)
    ph=ph.dropna(subset=["Normalized_ID"])
    merged=h.merge(ph,on="Normalized_ID",how="inner")
    if merged.empty: raise ValueError("No genotype/phenotype sample overlap")
    trait_cols=[]
    for c in ph.columns:
        if c in META_COLS or c in {"VCF_ID","Normalized_ID"}: continue
        x=pd.to_numeric(merged[c],errors="coerce")
        if x.notna().sum()>=20:
            merged[c]=x; trait_cols.append(c)
    if not trait_cols: raise ValueError("No numeric phenotype traits detected")
    log("Phenotype panel matched:",merged.Normalized_ID.nunique(),
        "| numeric traits:",len(trait_cols))
    return merged,trait_cols

def phenotype_haplotype_frequencies(merged,gene_df):
    rows=[]
    for g in gene_df.Gene_ID:
        if g not in merged.columns:
            continue
        x=merged[["Normalized_ID",g]].drop_duplicates("Normalized_ID")
        x=x[x[g].notna()]
        counts=x[g].value_counts()
        denom=x.Normalized_ID.nunique()
        for hap,n in counts.items():
            rows.append({"Gene_ID":g,"Module":MODULE_MAP[g],"Haplotype":hap,
                         "Sample_number":int(n),
                         "Frequency":float(n/denom) if denom else np.nan,
                         "N_accessions_with_genotype":int(denom)})
    return pd.DataFrame(rows)

def association_analysis(merged,traits,gene_df):
    records=[]; informative=[]
    for gi,g in enumerate([x for x in gene_df.Gene_ID if x in merged.columns],1):
        if gi%25==0: log("ANOVA:",gi,"genes")
        tmp=merged[[g]+traits].copy()
        tmp[g]=tmp[g].astype(str)
        tmp.loc[tmp[g].isin(["","nan","None"]),g]=np.nan
        counts=tmp[g].value_counts()
        common=[h for h,n in counts.items() if h not in {"Rare","U"} and n>=MIN_HAP_N]
        informative.append({"Gene_ID":g,"Common_haplotypes_n20":len(common),
                            "Informative":int(len(common)>=2)})
        if len(common)<2: continue
        for trait in traits:
            sub=tmp[[g,trait]].copy()
            sub[trait]=pd.to_numeric(sub[trait],errors="coerce")
            sub=sub.dropna(subset=[g,trait]); sub=sub[sub[g].isin(common)]
            cc=sub[g].value_counts()
            valid=[h for h in common if cc.get(h,0)>=ANOVA_MIN_N]
            groups=[sub.loc[sub[g]==h,trait].astype(float).values for h in valid]
            if len(groups)<2: continue
            try: _,p=f_oneway(*groups)
            except Exception: continue
            if not np.isfinite(p): continue
            means=sub.groupby(g)[trait].mean()
            major=sub[g].value_counts().idxmax()
            major_mean=float(means[major])
            for h in valid:
                if h not in means.index: continue
                records.append({"Gene_ID":g,"Module":MODULE_MAP[g],"Haplotype":h,
                    "Trait":trait,"Sample_number":int(cc[h]),"Mean":float(means[h]),
                    "Major_haplotype":major,"Major_mean":major_mean,
                    "Effect_vs_major":float(means[h]-major_mean),"ANOVA_P":float(p)})
    a=pd.DataFrame(records)
    if a.empty: raise ValueError("No haplotype-trait ANOVA records")
    # GLOBAL BH correction across all gene-haplotype-trait rows.
    a["FDR"]=multipletests(a.ANOVA_P.astype(float),method="fdr_bh")[1]
    sig=a[a.FDR<=FDR_CUTOFF].copy()
    sig["Trait_score"]=np.nan
    if not sig.empty:
        sig["Trait_score"]=sig.groupby("Trait").Effect_vs_major.transform(
            lambda x:x/(x.abs().max()+1e-9))
    pos=sig[sig.Effect_vs_major>0].copy()
    neg=sig[sig.Effect_vs_major<0].copy()
    if pos.empty: raise ValueError("No positive significant haplotype associations")
    fav = (
        pos.groupby(["Gene_ID", "Haplotype"], as_index=False)
        .agg(
            Positive_trait_number=("Trait", "nunique"),
            Favorable_traits=("Trait", lambda x: ";".join(sorted(set(map(str, x))))),
            Elite_score=("Trait_score", "sum"),
            Mean_effect=("Effect_vs_major", "mean"),
            Best_FDR=("FDR", "min"),
            Sample_number=("Sample_number", "max"),
        )
    )
    if fav.empty:
        raise ValueError("No favorable Gene-Hap definitions after OR-union filtering.")
    return a,pos,neg,fav,pd.DataFrame(informative)

def build_status(hm,pattern_map,fav,gene_df):
    fset=defaultdict(set)
    for r in fav.itertuples(index=False): fset[r.Gene_ID].add(r.Haplotype)
    pidx=pattern_map.set_index(["Sample","Gene_ID"])
    status=pd.DataFrame({"Sample":hm.Sample})
    binary=pd.DataFrame({"Sample":hm.Sample})
    gene_qc=[]
    for g in gene_df.Gene_ID:
        if g not in hm.columns:
            status[g]="NO_QC"; binary[g]=np.nan
            gene_qc.append({"Gene_ID":g,"N_variants":0,"N_favorable_haplotypes":0,"Status":"NO_QC"})
            continue
        vals=[]
        for s,h in zip(hm.Sample,hm[g]):
            rec=pidx.loc[(s,g)]
            if int(rec.Genotype_complete)!=1: vals.append("U")
            elif h in fset[g]: vals.append("F")
            else: vals.append("N")
        status[g]=vals
        binary[g]=[1 if x=="F" else 0 if x=="N" else np.nan for x in vals]
        gene_qc.append({"Gene_ID":g,
            "N_variants":int(pattern_map.loc[pattern_map.Gene_ID==g,"N_variants"].max()),
            "N_favorable_haplotypes":len(fset[g]),"Status":"PASS"})
    return status,binary,pd.DataFrame(gene_qc)

# ================================ TGAP ========================================
def score_pair(a,b,modules):
    fa=a=="F"; fb=b=="F"; na=a=="N"; nb=b=="N"
    shared=fa&fb; comp=(fa&nb)|(na&fb); union=fa|fb
    noqc=(a=="NO_QC")|(b=="NO_QC")
    joint=(fa|na)&(fb|nb)
    n_genes = len(a)
    q=union.sum()/n_genes if n_genes else np.nan
    g=comp.sum()/n_genes if n_genes else np.nan
    d=comp.sum()/(shared.sum()+comp.sum()) if shared.sum()+comp.sum() else 0.0
    assess=joint.sum()/(n_genes-noqc.sum()) if n_genes-noqc.sum() else np.nan
    r={"Parent1_load":int(fa.sum()),"Parent2_load":int(fb.sum()),
       "Shared_favorable_loci":int(shared.sum()),
       "Parent1_specific_favorable":int((fa&nb).sum()),
       "Parent2_specific_favorable":int((na&fb).sum()),
       "Complementary_loci":int(comp.sum()),
       "Maximum_novel_gain":int(min((fa&nb).sum(),(na&fb).sum())),
       "All_union_favorable":int(union.sum()),"Union_fraction":q,
       "TGAP_quality_score_Q":q,"TGAP_gain_score_G":g,"TGAP_diversity_score_D":d,
       "TGAP_performance_score":WQ*q+WG*g+WD*d,
       "N_jointly_evaluable_F_or_N":int(joint.sum()),
       "N_unresolved_relationships":int(((a=="U")|(b=="U")).sum()),
       "N_no_QC_relationships":int(noqc.sum()),"TGAP_assessability_score":assess}
    module_union = {}
    for m in dict.fromkeys(modules):
        ix=np.array([x==m for x in modules])
        module_union[m] = int(union[ix].sum())
        r[f"{m}_favorable_gene_count"] = module_union[m]
        r[f"{m}_target_coverage"] = float(union[ix].sum()/ix.sum())
    photo_total = module_union.get("ETC", 0) + module_union.get("PS-LH", 0) + module_union.get("Carbon", 0)
    r["Photosynthetic_total_favorable_gene_count"] = photo_total
    r["ETC_protein_allocation_ratio"] = module_union.get("ETC", 0)/photo_total if photo_total else 0.0
    r["PS-LH_protein_allocation_ratio"] = module_union.get("PS-LH", 0)/photo_total if photo_total else 0.0
    r["Carbon_fixation_allocation_ratio"] = module_union.get("Carbon", 0)/photo_total if photo_total else 0.0
    r["N_recycling_capacity_score"] = r["N_recycling_target_coverage"]
    r["AA_remobilization_capacity_score"] = r["AA_target_coverage"]
    return r

def all_crosses(status,gene_df):
    samples=status.Sample.tolist()
    arr=status[gene_df.Gene_ID].to_numpy(dtype=object)
    mods=[MODULE_MAP[g] for g in gene_df.Gene_ID]
    total=len(samples)*(len(samples)+1)//2
    log("Generating",total,"unordered crosses (including self-crosses)")
    rows=[]
    for i in range(len(samples)):
        if (i+1)%40==0: log("Cross progress",i+1,"/",len(samples))
        for j in range(i,len(samples)):
            r=score_pair(arr[i],arr[j],mods)
            r.update({"Hybrid":f"{samples[i]}×{samples[j]}",
                      "Parent1":samples[i],"Parent2":samples[j],
                      "Is_self_cross":int(i==j)})
            rows.append(r)
    d=pd.DataFrame(rows)
    if len(d)!=total: raise RuntimeError("Cross count mismatch")
    d=d.sort_values(["TGAP_performance_score","TGAP_assessability_score",
                     "All_union_favorable","Complementary_loci"],
                    ascending=[False,False,False,False],kind="mergesort").reset_index(drop=True)
    d.insert(0,"TGAP_rank",np.arange(1,len(d)+1))
    return d


# ============================== MARKER SEARCH ================================
def marker_search(order, pattern_map, frequencies, favorable, gene_df):
    """
    Search exact 1-, 2-, then 3-marker combinations. Each common favorable
    haplotype must be distinguishable from every other common haplotype.
    A locus is informative only if both haplotype consensus genotypes are
    called and differ. Genes with >80 informative loci are explicitly audited
    as not searched to prevent an unbounded combinatorial run.
    """
    fav=defaultdict(set)
    for r in favorable.itertuples(index=False): fav[r.Gene_ID].add(r.Haplotype)
    selected=[]; audits=[]
    for g in gene_df.Gene_ID:
        oo=order[order.Gene_ID==g].sort_values("Variant_order")
        pp=pattern_map[pattern_map.Gene_ID==g]
        ff=frequencies[frequencies.Gene_ID==g]
        common=set(ff.loc[(ff.Frequency>=COMMON_FREQ)&(~ff.Haplotype.isin(["Rare","U"])),"Haplotype"])
        fhaps=fav[g]&common; refs=common-fhaps
        if oo.empty:
            audits.append({"Gene_ID":g,"Status":"NO_QC"}); continue
        if not fhaps or not refs:
            audits.append({"Gene_ID":g,"Status":"NO_FAVORABLE_OR_NO_COMMON_REFERENCE",
                           "N_favorable_common":len(fhaps),"N_reference_common":len(refs)})
            continue
        nv=len(oo)
        hgt={}
        for hap,sub in pp[pp.Haplotype.isin(common)].groupby("Haplotype"):
            parsed=[str(x).split("|") for x in sub.Variant_pattern]
            if any(len(x)!=nv for x in parsed): continue
            mat=np.asarray(parsed,dtype=object)
            hgt[hap]=[
                next(iter(set(mat[:,k]))) if len(set(mat[:,k]))==1 else None
                for k in range(nv)
            ]
        pairs=[(a,b) for a in sorted(fhaps) for b in sorted(refs)]
        candidates=set()
        for a,b in pairs:
            if a not in hgt or b not in hgt: continue
            for k,(x,y) in enumerate(zip(hgt[a],hgt[b])):
                if x is not None and y is not None and x not in MISSING_GT and y not in MISSING_GT and x!=y:
                    candidates.add(k)
        cand=sorted(candidates)
        if len(cand)>80:
            audits.append({"Gene_ID":g,"Status":"NOT_SEARCHED_TOO_MANY_CANDIDATES",
                           "N_candidate_informative_variants":len(cand)})
            continue
        best=None; best_n=-1
        for k in (1,2,3):
            for combo in itertools.combinations(cand,k):
                resolved=0
                for a,b in pairs:
                    if a not in hgt or b not in hgt: continue
                    if any(hgt[a][ix] is not None and hgt[b][ix] is not None
                           and hgt[a][ix] not in MISSING_GT and hgt[b][ix] not in MISSING_GT
                           and hgt[a][ix]!=hgt[b][ix] for ix in combo):
                        resolved+=1
                if resolved>best_n: best_n=resolved
                if resolved==len(pairs):
                    best=combo; break
            if best is not None: break
        if best is None:
            audits.append({"Gene_ID":g,"Status":"PARTIAL_OR_NOT_DISCRIMINATIVE",
                           "N_pairs":len(pairs),"Best_resolved_pairs":best_n,
                           "N_candidate_informative_variants":len(cand)})
            continue
        for ix in best:
            v=oo.iloc[ix]
            selected.append({"Gene_ID":g,"Module":MODULE_MAP[g],
                "Marker_set_size":len(best),"Variant_order":int(v.Variant_order),
                "Chr":v.CHROM,"POS":v.POS,"REF":v.REF,"ALT":v.ALT,
                "Variant_key":v.Variant_key,
                "Favorable_haplotypes":";".join(sorted(fhaps)),
                "Reference_common_haplotypes":";".join(sorted(refs)),
                "Discriminated_pair_number":len(pairs),
                "Panel_call_rate":float(v.Call_rate),
                "Status":"FULLY_DISCRIMINATIVE_MINIMUM_1_TO_3"})
        audits.append({"Gene_ID":g,"Status":"FULLY_DISCRIMINATIVE_MINIMUM_1_TO_3",
                       "Selected_variant_number":len(best),"N_pairs":len(pairs)})
    return pd.DataFrame(selected),pd.DataFrame(audits)

# ================================= MAIN =======================================
def main():
    global GENE_DF, MODULE_MAP
    start=datetime.now()
    for p,label in [(GENE_LIBRARY,"gene library"),(GFF3,"reference GFF3"),
                    (REFERENCE_FASTA,"reference FASTA"),(REFERENCE_FAI,"reference FASTA index"),
                    (RAW_VCF,"genotype VCF"),(PHENOTYPE_FILE,"phenotype file"),
                    (SAMPLE_AUDIT_FILE,"sample ID audit")]:
        check_file(p,label)
    if OUT.exists() and any(OUT.iterdir()):
        raise FileExistsError(f"Output directory not empty; archive it first: {OUT}")
    OUT.mkdir(parents=True,exist_ok=True)

    log("="*96)
    log("TGAP ANALYSIS | COMPLETE WORKFLOW")
    log("Input-defined genes | all CDS | genotype panel and matched phenotype panel")
    log("Output:",OUT)
    log("="*96)

    # 1. Fixed gene library.
    GENE_DF=load_gene_library()
    MODULE_MAP=dict(zip(GENE_DF.Gene_ID,GENE_DF.Module))
    write(GENE_DF,"01_gene_library_validated.tsv")

    # 2. Gene/transcript/CDS mapping.
    log("[2/12] GFF3 gene and all-CDS mapping")
    regions,cds,txmap=parse_gff3(GENE_DF)
    write(pd.DataFrame(regions.values()),"02_gene_regions.tsv")
    write(pd.DataFrame([{"Transcript_ID":t,"Gene_ID":g} for t,g in txmap.items()]),
          "03_transcript_gene_map.tsv")
    cds_rows=[]
    for chrom,items in cds.items():
        for x in items:
            cds_rows.append({"CHROM":chrom,"Start":x[0],"End":x[1],
                             "Gene_ID":x[2],"Transcript_ID":x[3],
                             "Strand":x[4],"Phase":x[5]})
    write(pd.DataFrame(cds_rows),"04_all_CDS_intervals.tsv")

    # 3–4. Raw VCF CDS extraction and reference-base normalization.
    log("[3–4/12] VCF extraction and reference REF/ALT audit")
    with FastaReader(REFERENCE_FASTA,REFERENCE_FAI) as fasta:
        samples,gvar,vaudit,vcf_counts=extract_cds_vcf(GENE_DF,cds,fasta)
    write(vaudit,"05_reference_allele_and_variant_QC_audit.tsv")
    vrows=[]; grows=[]
    for g in GENE_DF.Gene_ID:
        vv=gvar.get(g,[])
        grows.append({"Gene_ID":g,"Module":MODULE_MAP[g],
                      "N_CDS_variants":len(vv),"Has_CDS_variant":int(bool(vv))})
        for v in vv:
            vrows.append({k:v.get(k,"") for k in [
                "Gene_ID","Module","CHROM","POS","ID","REF","ALT","Variant_key",
                "Transcript_ID","Strand","CDS_phase","Reference_REF_status",
                "REF_ALT_swapped","Call_rate"]})
    variants=pd.DataFrame(vrows); gene_counts=pd.DataFrame(grows)
    write(variants,"06_gene_level_all_CDS_variants.tsv")
    write(gene_counts,"07_gene_variant_counts.tsv")
    log("VCF audit counters:",dict(vcf_counts))
    log("Gene-level variant assignments:",len(variants),
        "| unique variant keys:",variants.Variant_key.nunique() if len(variants) else 0)

    # 5–6. Exact GT patterns and haplotypes.
    log("[5–6/12] Exact GT patterns and gene haplotypes")
    hm,order,pmap,freq=build_haplotypes(samples,gvar,GENE_DF)
    write(order,"08_functional_variant_order.tsv")
    write(hm,"09_functional_haplotype_matrix.tsv")
    write(pmap,"10_sample_gene_exact_GT_pattern_map.tsv")
    write(freq,"11_gene_haplotype_frequencies.tsv")

    # 7. Phenotype association.
    log("[7/12] Phenotype alignment and one-way ANOVA")
    merged,traits=phenotype_merge(hm)
    write(merged,"12_haplotype_phenotype_matrix.tsv")
    freq_matched=phenotype_haplotype_frequencies(merged,GENE_DF)
    write(freq_matched,"12B_gene_haplotype_frequencies_matched.tsv")
    assoc,pos,neg,fav,assoc_qc=association_analysis(merged,traits,GENE_DF)
    write(assoc,"13_haplotype_trait_association_global_BH_FDR.tsv")
    write(pos,"14_significant_positive_haplotype_trait_records.tsv")
    write(neg,"15_significant_negative_tradeoff_records.tsv")
    write(fav,"16_favorable_haplotype_OR_union.tsv")
    write(assoc_qc,"17_gene_association_QC.tsv")

    # 8–9. Functional allele matrices.
    log("[8–9/12] Functional allele matrices")
    status,binary,gqc=build_status(hm,pmap,fav,GENE_DF)
    write(status,"18_functional_allele_status_FNU.tsv")
    write(binary,"19_binary_functional_allele_matrix.tsv")
    write(gqc,"20_gene_functional_allele_QC.tsv")

    # 10–11. All unordered combinations including self-crosses.
    log("[10–11/12] TGAP scoring")
    crosses=all_crosses(status,GENE_DF)
    write(crosses,"21_all_TGAP_crosses.tsv")
    write(crosses.head(100),"22_TGAP_top100_crosses.tsv")

    # 12. Minimum 1–3 diagnostic marker search.
    log("[12/12] Functional marker selection")
    markers,marker_qc=marker_search(order,pmap,freq,fav,GENE_DF)
    write(markers,"23_minimum_1_to_3_functional_markers.tsv")
    write(marker_qc,"24_marker_selection_gene_audit.tsv")

    # Final QC.
    matched=merged.Normalized_ID.nunique()
    expected_cross=len(samples)*(len(samples)+1)//2
    qc=[
      ("Target_gene_count",len(GENE_DF),"input-defined","PASS"),
      ("VCF_sample_count",len(samples),"observed","INFO"),
      ("Gene_regions",len(regions),len(GENE_DF),"PASS" if len(regions)==len(GENE_DF) else "FAIL"),
      ("CDS_variant_assignments",len(variants),"reported","INFO"),
      ("Unique_variant_keys",variants.Variant_key.nunique() if len(variants) else 0,"reported","INFO"),
      ("Genes_with_CDS_variants",int((gene_counts.N_CDS_variants>0).sum()),"reported","INFO"),
      ("Phenotype_accessions",matched,"observed","INFO"),
      ("Numeric_traits",len(traits),"reported","INFO"),
      ("Association_rows",len(assoc),"reported","INFO"),
      ("Positive_significant_rows",len(pos),"reported","INFO"),
      ("Favorable_gene_haplotypes",len(fav),"reported","INFO"),
      ("FNU_rows",len(status),len(samples),"PASS" if len(status)==len(samples) else "FAIL"),
      ("FNU_gene_columns",len(status.columns)-1,len(GENE_DF),"PASS" if len(status.columns)-1==len(GENE_DF) else "FAIL"),
      ("Unordered_crosses_including_self",len(crosses),expected_cross,
       "PASS" if len(crosses)==expected_cross else "FAIL"),
      ("Marker_rows",len(markers),"reported","INFO"),
    ]
    qcdf=pd.DataFrame(qc,columns=["Check","Observed","Expected","Status"])
    write(qcdf,"25_TGAP_final_QC.tsv")
    elapsed=(datetime.now()-start).total_seconds()
    summary=[
      "TGAP analysis pipeline","="*80,
      f"Start: {start.isoformat(timespec='seconds')}",
      f"End: {datetime.now().isoformat(timespec='seconds')}",
      f"Elapsed_seconds: {elapsed:.1f}","",
      f"Genes: {len(GENE_DF)}",
      f"Modules: {GENE_DF.Module.value_counts().to_dict()}",
      f"Genotype_panel_samples: {len(samples)}",
      f"Gene_level_CDS_variant_assignments: {len(variants)}",
      f"Unique_variant_keys: {variants.Variant_key.nunique() if len(variants) else 0}",
      f"Matched_phenotype_accessions: {matched}",
      f"Numeric_traits: {len(traits)}",
      f"Association_rows: {len(assoc)}",
      f"Significant_positive_rows: {len(pos)}",
      f"Significant_negative_tradeoff_rows: {len(neg)}",
      f"Favorable_Gene_Hap_definitions: {len(fav)}",
      f"FNU_matrix_shape: {status.shape}",
      f"Unordered_crosses: {len(crosses)}",
      f"Marker_rows: {len(markers)}","",
      "Rules: input-defined gene library and modules; all CDS; biallelic SNPs;",
      "reference-base normalization with GT inversion on allele swap; VCF-native variant order;",
      "common haplotype threshold 5%; ANOVA min hap N=20 and group N=10;",
      "global BH-FDR; positive significant multi-trait OR union;",
      "negative effects retained as trade-offs; F/N/U/NO_QC distinct;",
      "Formula B = 0.60Q + 0.25G + 0.15D.",
      "Cautions: ANOVA does not correct for population structure/kinship; genes",
      "with many informative variants may be flagged as not searched",
      "because of >80 informative variants need a dedicated exact search.",
      f"Output: {OUT}"
    ]
    summary_path=OUT/"00_TGAP_run_summary.txt"
    if summary_path.exists(): raise FileExistsError(summary_path)
    summary_path.write_text("\\n".join(summary)+"\\n",encoding="utf-8")
    log("="*96); log("TGAP PIPELINE FINISHED"); log("Output:",OUT)
    log("Elapsed seconds:",round(elapsed,1)); log("="*96)

if __name__=="__main__":
    try:
        configure_runtime()
        main()
    except Exception as e:
        log("FATAL ERROR:",repr(e)); traceback.print_exc(); sys.exit(1)
