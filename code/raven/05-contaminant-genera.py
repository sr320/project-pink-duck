# Gate A follow-up (raven): how much of the Kraken2 bacterial signal is common reagent-contaminant genera?
#   python3 -I code/raven/05-contaminant-genera.py   # reads gate-a/*/kraken.report
import sys,os,re
G="/home/shared/16TB_HDD_01/sr320/pink-duck/gate-a"
CON=set("Delftia Cupriavidus Phyllobacterium Ralstonia Stenotrophomonas Cutibacterium Variovorax Acidovorax Comamonas Pseudomonas Acinetobacter Corynebacterium Cloacibacterium Sphingomonas Bradyrhizobium Methylobacterium Burkholderia Pelomonas Herbaspirillum Brevundimonas Caldimonas Staphylococcus Streptococcus Escherichia Mesorhizobium Paraburkholderia Achromobacter Bosea Caulobacter Micrococcus Hydrogenophaga".split())
print("sample bact delftia del+cupr listed_contam above_genus other_genera top_other")
for s in sorted(os.listdir(G)):
    f=f"{G}/{s}/kraken.report"
    if not os.path.exists(f): continue
    anc=[];b=0;g={}
    for l in open(f):
        p=l.rstrip("\n").split("\t"); d=(len(p[5])-len(p[5].lstrip()))//2
        anc=anc[:d]+[p[4]]
        if p[4]=="2": b=int(p[1])
        if "2" in anc and p[3]=="G": g[p[5].strip()]=int(p[1])
    con=sum(v for k,v in g.items() if k in CON); tot=sum(g.values())
    oth=sorted(((v,k) for k,v in g.items() if k not in CON),reverse=True)[:6]
    print(s,b,g.get("Delftia",0),g.get("Delftia",0)+g.get("Cupriavidus",0),con,b-tot,tot-con,", ".join(f"{k} {v}" for v,k in oth))
