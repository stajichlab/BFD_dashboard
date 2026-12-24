import sys, statistics
D = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53"
cocc = [l.split("\t")[0] for l in open(f"{D}/ony30/taxa_codeml.tsv") if "\tCoccidioides\t" in l][0]
for og in sys.argv[1:]:
    L = {}
    for l in open(f"{D}/screen/og/{og}.prot.fa"):
        if l[0] == ">": k = l[1:].strip(); L[k] = 0
        else: L[k] += len(l.strip())
    o = [v for k, v in L.items() if not k.startswith(cocc)]; c = [v for k, v in L.items() if k.startswith(cocc)]
    print(og, "Coccidioides length", c, "others median", statistics.median(o), "min", min(o), "max", max(o), "n", len(o))
