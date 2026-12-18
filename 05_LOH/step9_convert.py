import sys

d = {}
d1 = {}

for i in open(sys.argv[1]):
    if i[0] !="#":
        gene=i.split(":")[-1].strip().split("\t")
        if gene[0][0:2] == "Mh":
            Mh = gene[0]
            Other = gene[1]
        else:
            Mh = gene[1]
            Other = gene[0]
        if Mh not in d.setdefault(Other, []):
            d[Other].append(Mh)
        if Other not in d1.setdefault(Mh, []):
            d1[Mh].append(Other)

for j in d.keys():
    if len(d[j]) == 1: ##
        if len(d1[d[j][0]]) == 2:
            print(j+"\t"+d[j][0]+"\t"+"\t".join(d1[d[j][0]]))
