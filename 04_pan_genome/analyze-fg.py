"""python analyze.py INPUT_DIRECTORY [OUTPUT_DIRECTORY]"""
import sys,csv
from pathlib import Path
from collections import Counter
import numpy as np
p=Path(sys.argv[1]); o=Path(sys.argv[2] if len(sys.argv)>2 else 'results')
o.mkdir(exist_ok=True,parents=True)
def one(pattern):
    files=list(p.glob(pattern))
    if len(files)!=1: raise ValueError(f'Expected one {pattern}, found {files}')
    return files[0]
def read(pattern):
    with one(pattern).open(encoding='utf-8-sig') as f:
        yield from csv.reader(f,delimiter='\t')
def save(name,header,rows):
    with (o/(name+'.tsv')).open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(header);w.writerows(rows)
eff,go=[set(one(k).read_text().split()) for k in ('*.efflist','all.GO.genes.txt')]
counts=read('MCL_Orthogroups.GeneCount.tsv')
head=next(counts); names=head[1:-1]; n=len(names)
assert n==len(set(names))==18 and head[-1]=='Total'
stats=np.zeros((3,n,3),dtype=int)
assigned=[];single=np.zeros(n,dtype=int);seen=set();ogs=set()
cats=['Core','Accessory','Isolate-specific']
for orphan,pattern in enumerate(['MCL_Orthogroups.tsv','MCL_Orthogroups_UnassignedGenes*.tsv']):
    table=read(pattern);assert next(table)==head[:-1]
    for row in table:
        assert len(row)==n+1 and row[0] not in ogs
        ogs.add(row[0])
        genes=[[g.strip() for g in cell.split(',')] if cell else [] for cell in row[1:]]
        v=np.array(list(map(len,genes))); k=np.count_nonzero(v)
        assert k>0
        if orphan:
            assert v.sum()==1
            single+=v
        else:
            c=next(counts)
            assert c[0]==row[0] and list(map(int,c[1:]))==[*v,v.sum()]
            assigned.append(v)
        cat=0 if k==n else 2 if k==1 else 1
        for i,ids in enumerate(genes):
            for g in ids:
                if not g or g in seen: raise ValueError('Duplicate/empty ID '+g)
                seen.add(g)
                stats[cat,i,0]+=1
                stats[cat,i,1]+=g in eff
                stats[cat,i,2]+=g in go
assert next(counts,None) is None
for label,ids in [('efflist',eff),('GO',go)]:
    print(label,len(ids), 'unmatched',len(ids-seen))
    save('unmatched_'+label,['ID'],([g] for g in sorted(ids-seen)))
a=np.array(assigned); present=(a>0).astype(int); shared=present.T@present
den=present.sum(0)+single
eq=np.array([[np.sum((x==y)&(x>0)) for y in a.T] for x in a.T])
rows=[]
for i,s in enumerate(names):
    for j,t in enumerate(names):
        if i!=j:rows.append([s,t,den[i],shared[i,j],eq[i,j],shared[i,j]/den[i],eq[i,j]/shared[i,j]])
save('pairs',['Reference','Query','Reference_OGs','Shared','Equal_copy','F','G'],rows)
for key,m in [('F',shared/den[:,None]),('G',eq/shared)]:
    np.fill_diagonal(m,1)
    save(key,['Reference']+names,([s,*r] for s,r in zip(names,m)))
    print(key,min(r[-2 if key=='F' else -1] for r in rows),max(r[-2 if key=='F' else -1] for r in rows))
k=present.sum(1)
num=[sum(k==n),sum((k>1)&(k<n)),sum(k==1)+sum(single)]
print('OGs',num,'singletons added',sum(single))
save('isolates',['ID','Genes','Core','Accessory','Specific','Unassigned','OGs_incl_singletons','Efflist_hits','GO_hits'],
     ([s,stats[:,i,0].sum(),*stats[:,i,0],single[i],den[i],*stats[:,i,1:].sum(0)] for i,s in enumerate(names)))
def summary(x):
    for cat,(total,e,g) in zip(cats+['Total'],[*x,x.sum(0)]):
        yield [cat,total,e,round(100*e/total,2),g,round(100*g/total,2)]
h=['Class','Genes','Matched_efflist','Matched_efflist_pct','GO_genes','GO_pct']
save('S10_audit',['Class','OGs']+h[1:],([r[0],b,*r[1:]] for b,r in zip(num+[sum(num)],summary(stats.sum(1)))))
save('by_isolate',['ID']+h,([s,*r] for i,s in enumerate(names) for r in summary(stats[:,i])))
# Sensitivity check only: retain the original 18-genome classification.
mask=stats[:,:,1].sum(0)>0
save('eff_covered_only',h,summary(stats[:,mask,:].sum(1)))
