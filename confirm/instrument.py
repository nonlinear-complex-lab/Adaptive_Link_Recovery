"""Apply a review-time eligibility filter to the unaltered network integrator."""
from pathlib import Path
s=Path('../net/graph.cpp').read_text().replace('N=64, M=64','N=64, M=67').replace('long long pairs=N*N,total=0;', 'long long pairs=N*N,total=0;int coin=0;int eligible[2]{},issued[2]{};')
s=s.replace('nrev++;send[i]=fabs(x[i])<.5*h?1:-1;', '''nrev++;
         // An analyst's diagnostic at review only. No change to neighbors, records or later tests.
         assert(!active[i]);bool seen[N]{};seen[G.a[i]]=true;
         for(int k=0;k<N;++k){
            bool changed=false;
            for(int j=0;j<m;++j)if(active[j]&&seen[G.a[j]]!=seen[G.b[j]]){
               seen[G.a[j]]=seen[G.b[j]]=true;changed=true;
            }
            if(!changed)break;
         }
         bool detour=seen[G.b[i]];
         // In this graph an edge has exactly one alternate simple path, or none on bridges.
         bool alt=i<64;
         if(alt)for(int j=i/16*16;j<i/16*16+16;++j)if(j!=i&&!active[j])alt=false;
         assert(alt==detour);
         bool raw=fabs(x[i])<.5*h;
         if(raw)++eligible[detour];
         bool allowed=(H==1)||(H==2&&!detour)||(H==3&&detour);
         if(H==4&&raw){assert(coin<width);allowed=(D[coin++]<183);}
         send[i]=(raw&&allowed)?1:-1;
         if(send[i]==1)++issued[detour];
         if(allowed)assert((send[i]==1)==raw);
         else assert(send[i]==-1);
''')
s=s.replace('total=0;cut=nrev=nacc=ncap=0;', '''for(int j=0;j<2;++j){*output++=eligible[j];*output++=issued[j];eligible[j]=issued[j]=0;}
     total=0;cut=nrev=nacc=ncap=0;''')
assert 'detour' in s and 'output++=eligible' in s
Path('graph.cpp').write_text(s)
Path('integrate.py').write_text(Path('../net/integrate.py').read_text().replace('(10,5)','(10,9)'))

s=Path("integrate.py").read_text()
s=s.replace('lengths=np.zeros(100000,np.int32)','''if H==4:
        assert lam==1
        width=100000
        deadlines=np.random.default_rng([10000231,seed]).integers(0,1023,size=width,dtype=np.int32)
    lengths=np.zeros(100000,np.int32)''')
Path('integrate.py').write_text(s)
