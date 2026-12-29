"""Add local rules and an observer of every review. The dynamics are inherited from ../net/graph.cpp."""
from pathlib import Path
s=Path('../net/graph.cpp').read_text()
s=s.replace('N=64, M=64','N=NN, M=MM')
s=s.replace('long long pairs=N*N,total=0;', 'long long pairs=N*N,total=0;int nev=0;double* writer=output+50;')
s=s.replace('auto torque=[=](double x){return sn(x)*(1.+kernel*dc(x));};','auto torque=[=](double x){return sn(x);};')
s=s.replace('nrev++;send[i]=fabs(x[i])<.5*h?1:-1;', '''nrev++;
         // Analyst uses reachability for labels and for comparator O only.
         assert(!active[i]);bool seen[N]{};seen[G.a[i]]=true;
         for(int k=0;k<N;++k){
            bool changed=false;
            for(int j=0;j<m;++j)if(active[j]&&seen[G.a[j]]!=seen[G.b[j]]){
               seen[G.a[j]]=seen[G.b[j]]=true;changed=true;
            }
            if(!changed)break;
         }
         bool sep=!seen[G.b[i]];
         // Independent check for the cycle chains and bypass. D gives start and length of cycle, zero on bridges.
         int first=D[2*i],len=D[2*i+1];bool alt=(len>0);
         for(int j=first;j<first+len;++j)if(j!=i&&!active[j])alt=false;
         if(len==-1){alt=true;for(int j=0;j<m;++j)if((j<42||j==63)&&j!=i&&!active[j])alt=false;}
         assert(alt!=sep);
         // Current angular velocity difference across a missing link, from the endpoint equations.
         double vrel=dw[i];
         for(int k=0;k<G.d[i];++k){
            int j=G.adj[i][k];
            int r=(G.b[i]==G.a[j])+(G.a[i]==G.b[j])-(G.a[i]==G.a[j])-(G.b[i]==G.b[j]);
            vrel+=r*b[j];
         }
         double ax=fabs(x[i]),av=fabs(vrel);
         bool raw=ax<.5*h;
         bool accept=(H==1)||(H==2&&sep)||(H==3&&av>kernel)||(H==4&&ax>kernel)
                ||(H==5&&D[2*m+nev])||(H==6&&ax<kernel);
         send[i]=(raw&&accept)?1:-1;
         assert(nev<width);
         double *e=writer+nev*9;
         e[0]=t;e[1]=i;e[2]=x[i];e[3]=vrel;e[4]=sep;e[5]=raw;e[6]=(send[i]==1);e[7]=t-born[i];e[8]=pairs;nev++;
''')
s=s.replace('return p;\n}', 'return nev;\n}')
assert 'vrel' in s and 'return nev;' in s
Path('graph.cpp').write_text(s)
