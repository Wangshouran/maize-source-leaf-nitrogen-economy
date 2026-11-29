#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Configurable maize PlantCRE workflow."""

import argparse
import csv
import gzip
import heapq
import itertools
import json
import math
import os
import re
import shutil
import subprocess
from pathlib import Path
from urllib.parse import unquote

import numpy as np

BASES = "ACGT"
B2I = {b: i for i, b in enumerate(BASES)}
EYE = np.eye(4, dtype=np.float32)
RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def log(*x):
    print(*x, flush=True)


def norm_id(x):
    x = unquote(str(x)).strip()
    for p in ("transcript:", "gene:", "rna:", "mRNA:"):
        if x.startswith(p):
            x = x[len(p):]
    return x


def attrs(text):
    d = {}
    for item in text.strip().split(";"):
        if not item:
            continue
        if "=" in item:
            k, v = item.split("=", 1)
        elif " " in item:
            k, v = item.split(" ", 1)
            v = v.strip('"')
        else:
            continue
        d[k.strip()] = unquote(v.strip())
    return d


def read_tsv(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, rows, fields=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def fasta_records(path):
    name, seq, out = None, [], []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(seq).upper()))
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line)
    if name is not None:
        out.append((name, "".join(seq).upper()))
    return out


def read_fasta(path):
    rec = fasta_records(path)
    if len(rec) != 1:
        raise ValueError(f"Expected one FASTA record in {path}, found {len(rec)}")
    return rec[0][1]


def write_fasta(path, name, seq):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        f.write(f">{name}\n")
        for i in range(0, len(seq), 60):
            f.write(seq[i:i+60] + "\n")


def load_cfg(path):
    p = Path(path).resolve()
    c = json.loads(p.read_text())
    c["_dir"] = p.parent
    for k in ("reference_genome", "gff3", "cdna_fasta", "motif_database",
              "plantcre_model", "quant_manifest", "work_dir",
              "gene_manifest", "hotspots_file"):
        v = Path(c[k])
        c[k] = str(v if v.is_absolute() else p.parent / v)
    genes = read_tsv(c["gene_manifest"])
    required = {"gene_name", "gene_id", "transcript_id"}
    if genes and not required.issubset(genes[0]):
        raise ValueError(f"Gene manifest must contain columns: {sorted(required)}")
    c["genes"] = genes
    return c


def parse_gff(gff):
    tx = {}
    accepted = {"mrna", "transcript", "rna", "primary_transcript"}
    with open(gff) as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            z = line.rstrip("\n").split("\t")
            if len(z) != 9 or z[2].lower() not in accepted:
                continue
            a = attrs(z[8])
            tid0 = a.get("ID") or a.get("transcript_id") or a.get("Name")
            if not tid0:
                continue
            tid = norm_id(tid0)
            parent = a.get("Parent", "").split(",")[0]
            gid = norm_id(a.get("gene_id") or parent)
            tx[tid] = {
                "gene_id": gid, "seqid": z[0], "start": int(z[3]),
                "end": int(z[4]), "strand": z[6]
            }
    if not tx:
        raise RuntimeError(f"No transcript features parsed from {gff}")
    return tx


def stage_select(c):
    log("[1] Salmon TPM -> major transcript selection")
    tx = parse_gff(c["gff3"])
    manifest = read_tsv(c["quant_manifest"])
    expected_samples = c.get("expected_samples")
    if expected_samples not in (None, "", 0) and len(manifest) != int(expected_samples):
        raise ValueError(f"Expected {expected_samples} samples; found {len(manifest)}")
    samples = [r["sample_id"] for r in manifest]
    if not c["genes"]:
        raise ValueError("Gene manifest is empty. Add gene_name, gene_id and transcript_id rows before running.")
    candidate = {g["gene_id"]: g["gene_name"] for g in c["genes"]}
    tids_by_gene = {
        gid: sorted(t for t, r in tx.items() if r["gene_id"] == gid)
        for gid in candidate
    }
    for gid, tids in tids_by_gene.items():
        if not tids:
            raise RuntimeError(f"No GFF3 transcripts found for {gid}")

    tpm = {s: {} for s in samples}
    for r in manifest:
        p = Path(r["quant_sf"])
        if not p.is_file():
            raise FileNotFoundError(p)
        with open(p) as f:
            rd = csv.DictReader(f, delimiter="\t")
            for x in rd:
                tid = norm_id(x["Name"])
                if tid in tx and tx[tid]["gene_id"] in candidate:
                    tpm[r["sample_id"]][tid] = float(x["TPM"])

    selected, audit, gene_matrix = [], [], []
    for gid, gname in candidate.items():
        tids = tids_by_gene[gid]
        means = {t: sum(tpm[s].get(t, 0.0) for s in samples)/len(samples) for t in tids}
        best = sorted(tids, key=lambda t: (-means[t], t))[0]
        expected_tid = next((g.get("transcript_id", "").strip() for g in c["genes"] if g["gene_id"] == gid), "")
        if expected_tid and best != expected_tid:
            raise RuntimeError(
                f"{gname}: TPM-based major transcript is {best}, "
                f"but the recorded transcript is {expected_tid}. "
                "Check the six quant.sf files and GFF3 annotation before proceeding."
            )
        selected.append({
            "Gene_Name": gname, "Gene_ID": gid, "Major_Transcript_ID": best,
            "Mean_Transcript_TPM": f"{means[best]:.10g}"
        })
        for t in tids:
            row = {
                "Gene_Name": gname, "Gene_ID": gid, "Transcript_ID": t,
                "Mean_TPM": f"{means[t]:.10g}", "Selected": int(t == best)
            }
            row.update({s: f"{tpm[s].get(t,0.0):.10g}" for s in samples})
            audit.append(row)
        gr = {"Gene_ID": gid, "Gene_Name": gname}
        for s in samples:
            gr[s] = f"{max(tpm[s].get(t,0.0) for t in tids):.10g}"
        gene_matrix.append(gr)

    out = Path(c["work_dir"])
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(out/"major_transcripts.tsv", selected)
    write_tsv(out/"transcript_TPM_audit.tsv", audit)
    write_tsv(out/"gene_max_TPM_matrix.tsv", gene_matrix)
    log("Selected", len(selected), "major transcripts")


def revcomp(s):
    return s.translate(RC)[::-1].upper()


def fai_lengths(genome):
    fai = Path(str(genome)+".fai")
    if not fai.exists():
        subprocess.run(["samtools", "faidx", str(genome)], check=True)
    return {x.split("\t")[0]: int(x.split("\t")[1]) for x in fai.read_text().splitlines()}


def contig_key(x):
    return re.sub(r"^(chr|chromosome)", "", x, flags=re.I).lower()


def resolve_contig(seqid, lengths):
    if seqid in lengths:
        return seqid
    hits = [x for x in lengths if contig_key(x) == contig_key(seqid)]
    if len(hits) != 1:
        raise ValueError(f"Cannot uniquely resolve contig {seqid}: {hits}")
    return hits[0]


def fetch(genome, chrom, start, end, chrom_len):
    if start < 1 or end > chrom_len or end < start:
        raise ValueError(f"Out-of-range {chrom}:{start}-{end} (length {chrom_len})")
    p = subprocess.run(
        ["samtools", "faidx", str(genome), f"{chrom}:{start}-{end}"],
        check=True, capture_output=True, text=True
    )
    seq = "".join(x.strip() for x in p.stdout.splitlines() if x and not x.startswith(">")).upper()
    if len(seq) != end-start+1:
        raise RuntimeError(f"FASTA fetch length error at {chrom}:{start}-{end}")
    return seq


def stage_extract(c):
    log("[2] Extracting 2-kb promoters and 3-kb model inputs")
    genome = Path(c["reference_genome"])
    lengths = fai_lengths(genome)
    tx = parse_gff(c["gff3"])
    selected = read_tsv(Path(c["work_dir"])/"major_transcripts.tsv")
    seqroot = Path(c["work_dir"])/"sequences"
    manifest = []

    for r in selected:
        gene, tid = r["Gene_Name"], r["Major_Transcript_ID"]
        if tid not in tx:
            raise KeyError(f"Transcript not found in GFF3: {tid}")
        rec = tx[tid]
        chrom = resolve_contig(rec["seqid"], lengths)
        clen, strand = lengths[chrom], rec["strand"]
        s, e = rec["start"], rec["end"]

        if strand == "+":
            tss, tts = s, e
            a = fetch(genome, chrom, tss-2000, tss-1, clen)
            b = fetch(genome, chrom, tss, tss+299, clen)
            d = fetch(genome, chrom, tts-500, tts-1, clen)
            # The original extraction includes the TTS coordinate in segment 4.
            f = fetch(genome, chrom, tts, tts+199, clen)
            exs, exe = max(1, tss-2500), tss-2001
            extra = fetch(genome, chrom, exs, exe, clen) if exs <= exe else ""
        elif strand == "-":
            tss, tts = e, s
            a = revcomp(fetch(genome, chrom, tss+1, tss+2000, clen))
            b = revcomp(fetch(genome, chrom, tss-299, tss, clen))
            d = revcomp(fetch(genome, chrom, tts+1, tts+500, clen))
            f = revcomp(fetch(genome, chrom, tts-199, tts, clen))
            exs, exe = tss+2001, min(clen, tss+2500)
            extra = revcomp(fetch(genome, chrom, exs, exe, clen)) if exs <= exe else ""
        else:
            raise ValueError(f"Invalid strand {strand} for {tid}")

        promoter, model_input = a, a+b+d+f
        if [len(a),len(b),len(d),len(f)] != [2000,300,500,200] or len(model_input) != 3000:
            raise RuntimeError(f"{gene}: segment/model length mismatch")
        if set(model_input) - set("ACGT"):
            raise ValueError(f"{gene}: non-ACGT model input")

        out = seqroot/gene
        header = f"{gene}|{tid}|strand={strand}|TSS={tss}|TTS={tts}"
        write_fasta(out/"promoter_2kb.fa", header+"|promoter", promoter)
        write_fasta(out/"WT_3kb.fa", header+"|PlantCRE_3kb", model_input)
        write_fasta(out/"extra_upstream.fa", header+"|real_upstream", extra)

        manifest.append({
            "Gene":gene,"Gene_ID":r["Gene_ID"],"Transcript_ID":tid,
            "Chromosome":chrom,"Strand":strand,"TSS":tss,"TTS":tts,
            "Promoter_length":len(promoter),"Model_input_length":len(model_input),
            "Segment_lengths":"2000;300;500;200","Extra_upstream_length":len(extra),
            "N_count":model_input.count("N")
        })
        log(gene, chrom, strand, "TSS", tss, "TTS", tts, "extra", len(extra))
    write_tsv(Path(c["work_dir"])/"sequence_manifest.tsv", manifest)


def stage_fimo(c):
    log("[3] FIMO promoter motif scanning")
    motif = Path(c["motif_database"])
    if not motif.is_file():
        raise FileNotFoundError(motif)
    if shutil.which("fimo") is None:
        raise RuntimeError("FIMO is not in PATH")
    root = Path(c["work_dir"])/"FIMO"
    root.mkdir(parents=True, exist_ok=True)
    for g in c["genes"]:
        name = g["gene_name"]
        promoter = Path(c["work_dir"])/"sequences"/name/"promoter_2kb.fa"
        out = root/name
        if out.exists() and any(out.iterdir()):
            raise FileExistsError(f"FIMO output exists: {out}; use a fresh work_dir")
        subprocess.run([
            "fimo","--oc",str(out),"--thresh","1e-4","--verbosity","1",
            str(motif),str(promoter)
        ],check=True)
        log(name, "FIMO:", out/"fimo.tsv")


def onehot(seq):
    x = np.zeros((len(seq),4),dtype=np.float32)
    for i,b in enumerate(seq):
        if b not in B2I:
            raise ValueError(f"Invalid base {b} at {i+1}")
        x[i,B2I[b]] = 1
    return x


def load_model(path):
    os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL","2")
    import tensorflow as tf
    class GELU(tf.keras.layers.Layer):
        def call(self,x):
            return tf.keras.activations.sigmoid(tf.constant(1.702)*x)*x
    model = tf.keras.models.load_model(
        str(path), custom_objects={"GELU":GELU}, compile=False
    )
    if tuple(model.input_shape[1:]) != (3000,4) or int(model.output_shape[-1]) != 1:
        raise ValueError(f"Unexpected model shape: {model.input_shape}, {model.output_shape}")
    return model


def predict(model,x):
    return np.asarray(model(x,training=False)).reshape(-1)


def digits_to_sequences(ids,L):
    ids=np.asarray(ids,dtype=np.uint64)
    d=np.zeros((len(ids),L),dtype=np.uint8)
    tmp=ids.copy()
    for j in range(L-1,-1,-1):
        d[:,j]=tmp%4
        tmp//=4
    return ["".join(BASES[z] for z in row) for row in d]


def staged_variants(wt,max_k):
    yield wt
    for k in range(1,max_k+1):
        for pos in itertools.combinations(range(len(wt)),k):
            alts=[[b for b in BASES if b!=wt[i]] for i in pos]
            for repl in itertools.product(*alts):
                x=list(wt)
                for i,b in zip(pos,repl):
                    x[i]=b
                yield "".join(x)


def mutation_text(wt,mut,start):
    changes=[f"{start+i}:{a}>{b}" for i,(a,b) in enumerate(zip(wt,mut)) if a!=b]
    return "WT" if not changes else ";".join(changes)


def keep_smallest(h,item,n):
    d,seq,k,score=item
    ent=(-d,seq,k,score)
    if len(h)<n: heapq.heappush(h,ent)
    elif d < -h[0][0]: heapq.heapreplace(h,ent)


def postprocess(chunks,wt,start,out,topn,bestn):
    down,up,by={},[],{}
    dh,uh=[],[]
    for p in chunks:
        with gzip.open(p,"rt") as f:
            for r in csv.DictReader(f,delimiter="\t"):
                seq=r["Region_sequence"]; k=int(r["Mutation_count"])
                score=float(r["Score"]); delta=float(r["Delta_score"])
                keep_smallest(dh,(delta,seq,k,score),topn)
                if len(uh)<topn: heapq.heappush(uh,(delta,seq,k,score))
                elif delta>uh[0][0]: heapq.heapreplace(uh,(delta,seq,k,score))
                keep_smallest(by.setdefault(k,[]),(delta,seq,k,score),bestn)
    down=sorted([(-x[0],x[1],x[2],x[3]) for x in dh],key=lambda z:z[0])
    up=sorted(uh,key=lambda z:z[0],reverse=True)
    def ranked(path,items):
        rows=[]
        for i,(d,s,k,sc) in enumerate(items,1):
            rows.append({"Rank":i,"Region_sequence":s,"Mutation_count":k,
                         "Mutation":mutation_text(wt,s,start),"Score":f"{sc:.10f}",
                         "Delta_score":f"{d:+.10f}"})
        write_tsv(path,rows,["Rank","Region_sequence","Mutation_count","Mutation","Score","Delta_score"])
    ranked(out/"top_down_substitutions.tsv",down)
    ranked(out/"top_up_substitutions.tsv",up)
    rows=[]
    for k,h in sorted(by.items()):
        vals=sorted([(-x[0],x[1],x[2],x[3]) for x in h],key=lambda z:z[0])
        for rank,(d,s,mc,sc) in enumerate(vals,1):
            rows.append({"Mutation_count":mc,"Within_count_rank":rank,
                         "Region_sequence":s,"Mutation":mutation_text(wt,s,start),
                         "Score":f"{sc:.10f}","Delta_score":f"{d:+.10f}"})
    write_tsv(out/"best_down_by_mutation_count.tsv",rows,
              ["Mutation_count","Within_count_rank","Region_sequence","Mutation","Score","Delta_score"])
    with open(out/"top_down_substitutions.fa","w") as f:
        for i,(d,s,k,sc) in enumerate(down,1):
            f.write(f">rank={i}|mutation_count={k}|delta={d:.10g}|{mutation_text(wt,s,start)}\n{s}\n")


def scan_chunk(model,wt_one,wt_region,start0,end0,variants,ids,wt_score,path,batch):
    tmp=Path(str(path)+".tmp")
    with gzip.open(tmp,"wt",newline="") as f:
        w=csv.writer(f,delimiter="\t")
        w.writerow(["State_ID","Region_sequence","Mutation_count","Score","Delta_score"])
        for off in range(0,len(variants),batch):
            vs=variants[off:off+batch]
            x=np.repeat(wt_one[None,:,:],len(vs),axis=0)
            d=np.asarray([[B2I[b] for b in s] for s in vs],dtype=np.uint8)
            x[:,start0:end0,:]=EYE[d]
            scores=predict(model,x)
            for sid,s,sc in zip(ids[off:off+batch],vs,scores):
                k=sum(a!=b for a,b in zip(wt_region,s))
                sc=float(sc)
                w.writerow([sid,s,k,f"{sc:.10f}",f"{sc-wt_score:+.10f}"])
    os.replace(tmp,path)


def scan_deletions(model,wt,extra,wt_score,start,end,out,batch):
    L=end-start+1
    if len(extra)<L: return "SKIPPED_NO_REAL_UPSTREAM"
    promoter,rest=wt[:2000],wt[2000:]
    mutants=[]; meta=[]
    for dl in range(1,L+1):
        for off in range(L-dl+1):
            ds=start+off; de=ds+dl-1; s=ds-1; e=s+dl
            deleted=wt[s:e]; added=extra[-dl:]
            newprom=added+promoter[:s]+promoter[e:]
            mutant=newprom+rest
            if len(newprom)!=2000 or len(mutant)!=3000:
                raise RuntimeError("Deletion changed model input length")
            mutants.append(mutant)
            meta.append((ds,de,dl,deleted,added))
    rows=[]
    for off in range(0,len(mutants),batch):
        x=np.stack([onehot(s) for s in mutants[off:off+batch]])
        scores=predict(model,x)
        for m,sc in zip(meta[off:off+batch],scores):
            rows.append((*m,float(sc),float(sc)-wt_score))
    rows.sort(key=lambda z:z[5])
    outrows=[]
    for rank,r in enumerate(rows,1):
        outrows.append(dict(zip(
            ["Rank","Deletion_start","Deletion_end","Deletion_length","Deleted_sequence",
             "Added_upstream_sequence","Score","Delta_score"],
            [rank,*r[:5],f"{r[5]:.10f}",f"{r[6]:+.10f}"]
        )))
    write_tsv(out/"all_contiguous_deletions.tsv",outrows)
    return f"COMPLETED_{len(rows)}"


def stage_scan(c,genes=None,test_limit=None):
    log("[4] PlantCRE scans")
    model=load_model(c["plantcre_model"])
    work=Path(c["work_dir"])
    hs=read_tsv(c["hotspots_file"])
    if not hs:
        raise ValueError("Hotspot template is empty. Add hotspot rows before running the scan stage.")
    genes=set(genes or [])
    outroot=work/("PlantCRE_predictions_TEST" if test_limit else "PlantCRE_predictions")
    outroot.mkdir(parents=True,exist_ok=True)
    manifest=[]
    batch=int(c.get("batch_size",256)); chunk=int(c.get("chunk_size",65536))
    topn=int(c.get("top_n",100)); bestn=int(c.get("best_per_mutation_count",20))
    for g in c["genes"]:
        gene=g["gene_name"]
        if genes and gene not in genes: continue
        wt=read_fasta(work/"sequences"/gene/"WT_3kb.fa")
        if len(wt)!=3000: raise ValueError(f"{gene}: WT sequence not 3000 bp")
        wt_one=onehot(wt); wt_score=float(predict(model,wt_one[None,:,:])[0])
        for h in [x for x in hs if x["Gene"]==gene]:
            start,end=int(h["Start"]),int(h["End"]); expected=h["WT_sequence"]
            region=wt[start-1:end]
            if region!=expected: raise ValueError(f"{gene}/{h['Hotspot']} WT hotspot mismatch: {region}")
            if start<1 or end>2000: raise ValueError("Hotspot outside 2-kb promoter")
            out=outroot/gene/f"{start:04d}_{end:04d}_{h['Hotspot']}"
            out.mkdir(parents=True,exist_ok=True)
            L=len(region); mode=h["Mode"].lower()
            if mode=="full":
                full=4**L; total=min(full,test_limit) if test_limit else full
                def getv(a,b):
                    ids=list(range(a,b))
                    return digits_to_sequences(np.arange(a,b,dtype=np.uint64),L),ids
            elif mode=="staged":
                maxk=int(h["Max_mutations"])
                full=sum(math.comb(L,k)*3**k for k in range(maxk+1))
                variants=list(staged_variants(region,maxk))
                total=min(len(variants),test_limit) if test_limit else len(variants)
                def getv(a,b): return variants[a:b],list(range(a,b))
            else: raise ValueError(f"Unknown mode: {mode}")
            chunks=[]
            for a in range(0,total,chunk):
                b=min(a+chunk,total)
                p=out/"substitution_chunks"/f"chunk_{a:09d}_{b-1:09d}.tsv.gz"
                p.parent.mkdir(parents=True,exist_ok=True)
                if p.exists() and p.stat().st_size>0:
                    try:
                        with gzip.open(p,"rt") as f: next(f)
                        chunks.append(p); continue
                    except Exception: p.unlink()
                vs,ids=getv(a,b)
                scan_chunk(model,wt_one,region,start-1,end,vs,ids,wt_score,p,batch)
                chunks.append(p)
                log(gene,h["Hotspot"],f"{b:,}/{total:,}")
            postprocess(chunks,region,start,out,topn,bestn)
            deletion="DISABLED"
            if h["Deletion_scan"].strip().lower() in {"1","true","yes"}:
                extra=read_fasta(work/"sequences"/gene/"extra_upstream.fa")
                deletion=scan_deletions(model,wt,extra,wt_score,start,end,out,batch)
            manifest.append({
                "Gene":gene,"Gene_ID":g["gene_id"],"Hotspot":h["Hotspot"],
                "Start":start,"End":end,"WT_region":expected,"Mode":mode,
                "Max_mutations":h["Max_mutations"],"Full_substitution_space":full,
                "Substitution_states_scanned":total,"WT_score":f"{wt_score:.10f}",
                "Deletion_status":deletion,"Result_dir":str(out)
            })
            log(gene,h["Hotspot"],"finished; deletion:",deletion)
    write_tsv(outroot/"hotspot_manifest.tsv",manifest)


def stage_summarize(c,test=False):
    log("[5] Summarizing candidate variants and score-scaled TPM")
    work=Path(c["work_dir"])
    root=work/("PlantCRE_predictions_TEST" if test else "PlantCRE_predictions")
    manifest=read_tsv(root/"hotspot_manifest.tsv")
    exp=read_tsv(work/"gene_max_TPM_matrix.tsv")
    baseline={}
    for r in exp:
        vals=[float(v) for k,v in r.items() if k not in {"Gene_ID","Gene_Name"}]
        baseline[r["Gene_ID"]]=sum(vals)/len(vals) if vals else 0.0
    rows=[]
    for m in manifest:
        wt=float(m["WT_score"]); mean=baseline[m["Gene_ID"]]
        p=Path(m["Result_dir"])/"best_down_by_mutation_count.tsv"
        if not p.exists(): continue
        for r in read_tsv(p):
            score=float(r["Score"]); delta=float(r["Delta_score"])
            ratio=score/wt if wt else float("nan")
            pred=mean*ratio if math.isfinite(ratio) else float("nan")
            expr=((pred-mean)/mean*100) if mean and math.isfinite(pred) else float("nan")
            rows.append({
                "Gene":m["Gene"],"Gene_ID":m["Gene_ID"],"CRE":m["Hotspot"],
                "Hotspot_start":m["Start"],"Hotspot_end":m["End"],"WT_region":m["WT_region"],
                "Mutation_count":r["Mutation_count"],"Within_count_rank":r["Within_count_rank"],
                "Position_mutation":r["Mutation"],"WT_score":f"{wt:.10f}",
                "Mutant_score":f"{score:.10f}","Delta_score":f"{delta:+.10f}",
                "Relative_change_percent":f"{delta/wt*100:.8f}" if wt else "NA",
                "CRE_relative_activity":f"{ratio:.10f}" if math.isfinite(ratio) else "NA",
                "mean_TPM":f"{mean:.10g}",
                "Predicted_TPM":f"{pred:.10g}" if math.isfinite(pred) else "NA",
                "Expression_change_percent":f"{expr:.8f}" if math.isfinite(expr) else "NA"
            })
    out=work/("PlantCRE_summary_TEST" if test else "PlantCRE_summary")
    cols=list(rows[0]) if rows else []
    write_tsv(out/"PlantCRE_all_mutation_effects.tsv",rows,cols)
    single=[r for r in rows if int(r["Mutation_count"])==1 and int(r["Within_count_rank"])==1]
    multi=[r for r in rows if int(r["Mutation_count"])>1 and int(r["Within_count_rank"])==1]
    write_tsv(out/"PlantCRE_single_nucleotide_design.tsv",single,cols)
    write_tsv(out/"PlantCRE_multiplex_design.tsv",multi,cols)
    log("Candidate rows:",len(rows),"single:",len(single),"multiplex:",len(multi))


def main():
    p=argparse.ArgumentParser()
    p.add_argument("stage",choices=["select","extract","fimo","scan","summarize","all"])
    p.add_argument("--config",default="config.json")
    p.add_argument("--genes",nargs="*")
    p.add_argument("--test-limit",type=int)
    a=p.parse_args(); c=load_cfg(a.config)
    if a.stage in ("select","all"): stage_select(c)
    if a.stage in ("extract","all"): stage_extract(c)
    if a.stage in ("fimo","all"): stage_fimo(c)
    if a.stage in ("scan","all"): stage_scan(c,a.genes,a.test_limit)
    if a.stage in ("summarize","all"): stage_summarize(c,bool(a.test_limit))


if __name__=="__main__":
    main()
