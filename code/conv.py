import openpyxl,sys,os
src,dst=sys.argv[1:3]
for i in [f'SP{k}' for k in range(1,10)]+[f'LP{k}' for k in range(10,19)]:
    wb=openpyxl.load_workbook(f'{src}/{i}.xlsx',data_only=True)
    g=lambda s:[list(r) for r in wb[s].iter_rows(values_only=True)]
    tab=lambda s:[[x for x in r[1:] if x is not None] for r in g(s)[1:] if r[0] is not None]
    lst=lambda s:[x for x in g(s)[-1] if x is not None]
    p=tab('pc_nm');r=lst('pc_t');w=tab('w_nf');v=tab('v_mt');la=tab('landa_mt');sg=tab('sigma_mt');al=lst('tc_f');pb=lst('ac_p')
    N,M,F,T,S=len(p),len(p[0]),len(w[0]),len(r),len(pb);K=round(N/S)
    print(i,N,M,F,T,S,'r_t',r,'alpha',al,'pbar',pb,len(v),len(v[0]))
    with open(f'{dst}/{i}.txt','w') as o:
        o.write(f'{F} {S} {N} {M} {T}\n'+' '.join(str(min(n//K,S-1)) for n in range(N))+'\n')
        for a in p: o.write(' '.join(repr(round(x*t,6)) for x in a for t in r)+'\n')
        for a in w: o.write(' '.join(map(str,a))+'\n')
        for q in (v,la,sg):
            for a in q: o.write(' '.join(map(str,a))+'\n')
        o.write(f"{lst('toi')[0]} {lst('phi')[0]} {lst('sig')[0]}\n"+' '.join(map(str,al))+'\n'+' '.join(map(str,pb))+'\n')
