from pathlib import Path
s=Path('graph.cpp').read_text()
s=s.replace('vec v40{},v160{};', 'vec v40{},v160{};ivec extra{};')
s=s.replace('          ||(H==7&&ax*av>kernel)','''          ||(H>=10&&H<20&&av>1.e-5&&l40&&fabs(vrel-v40[i])<=kernel*av)
          ||(H==7&&ax*av>kernel)''')
s=s.replace('writer+nev*11','writer+nev*12').replace('e[10]=l160?v160[i]:0.;nev++;','''e[10]=l160?v160[i]:0.;e[11]=extra[i];nev++;
         if((H==11||H==12)&&raw&&!accept&&extra[i]<(H==11?10:3)){
           extra[i]++;v40[i]=vrel;review[i]=t+100;due=min(due,t+100);
         }''').replace('cut++;born[i]=t+1;','cut++;born[i]=t+1;extra[i]=0;')
# When the 40-step look-back point is reached for an original review, capture the speed.
# For a repeat, store the speed of the previous review itself.
s=s.replace('for(int l:{100,400})','for(int l:{100})').replace(' || review[i]-t==400','').replace('e[10]=l160?v160[i]:0.;','e[10]=0.;')
Path('graph.cpp').write_text(s)
s=Path('extended.py').read_text().split('pol.update(')[0]
s=s.replace("CDLL('./e","CDLL('./p").replace("11*width","12*width").replace("11*k].reshape(k,11)","12*k].reshape(k,12)").replace("age pairs v40 v160'", "age pairs v40 unused repeat'")
s+="""
pol.update(one=(10,.1),tight=(10,.02),wait=(11,.1),strict=(11,.02),short=(12,.1))
if __name__=='__main__':
 for opt in sys.argv[1:]:
    if opt=='pilot':batch(opt,setup('four',871000,96,'one tight wait strict short'))
    else:raise ValueError(opt)
"""
Path("persistent.py").write_text(s)
