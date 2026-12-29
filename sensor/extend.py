from pathlib import Path
s=Path('graph.cpp').read_text()
s=s.replace('int nev=0;', 'int nev=0;vec v40{},v160{};')
s=s.replace('if(review[i]==t){','''if(review[i]!=never && review[i]>t){
         for(int l:{100,400})if(review[i]-l>t)due=min(due,review[i]-l);
       }
       if(review[i]==t || review[i]-t==100 || review[i]-t==400){''')
s=s.replace('nrev++;','')
s=s.replace('double ax=fabs(x[i]),av=fabs(vrel);','''if(review[i]-t==100){v40[i]=vrel;continue;}
         if(review[i]-t==400){v160[i]=vrel;continue;}
         ++nrev;
         double ax=fabs(x[i]),av=fabs(vrel);
         bool l40=(t-born[i]>=100),l160=(t-born[i]>=400);''')
s=s.replace('||(H==6&&ax<kernel);','''||(H==6&&ax<kernel)
          ||(H==7&&ax*av>kernel)
          ||(H==8&&av>kernel&&l40&&fabs(vrel-v40[i])<=.5*av)
          ||(H==9&&av>kernel&&l160&&fabs(vrel-v160[i])<=.5*av);''')
s=s.replace('writer+nev*9','writer+nev*11').replace('e[8]=pairs;nev++;','e[8]=pairs;e[9]=l40?v40[i]:0.;e[10]=l160?v160[i]:0.;nev++;')
Path('graph.cpp').write_text(s)
s=Path('run.py').read_text().split("if __name__")[0]
s=s.replace("CDLL('./s","CDLL('./e").replace("9*width","11*width").replace("9*k].reshape(k,9)","11*k].reshape(k,11)").replace("age pairs'", "age pairs v40 v160'")
s+="""
pol.update(phase=(4,.09),product=(7,.09*np.pi/36000),lag40=(8,1e-5),lag160=(9,1e-5))
if __name__=='__main__':
 for opt in sys.argv[1:]:
    if opt=='extra':batch(opt,setup('four',930000,192,'phase product lag40 lag160'))
    elif opt=='audit_lag':batch(opt,setup('four',871000,96,'O'))
    else:raise ValueError(opt)
"""
Path("extended.py").write_text(s)
