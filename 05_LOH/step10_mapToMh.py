import sys

list1 = sys.argv[1]
list2 = sys.argv[2]

collgene = []
for i in open(list1):
    a = i.strip().split("\t")
    collgene.append(a[-1])  ### 2x gene

Mh = {}
bed = {}

for i in open("Mh_t2t.bed"):
    a = i.strip().split("\t")
    bed[a[3]] = "\t".join(a[0:4])
annod = {}    
for i in open(list2):
    a = i.strip().split("\t")
    Mh[a[0]]=a[1] ### 0123 0,1,2,3 
    if a[0] == a[3]:
        anno = a[2]
    if a[0] == a[2]:
        anno = a[3] 
    annod[a[0]] = anno


for j in collgene:
    if j in Mh:
        print(j+"\t"+bed[Mh[j]]+"\t"+annod[j])


###

