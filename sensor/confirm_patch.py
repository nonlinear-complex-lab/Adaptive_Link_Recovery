from pathlib import Path
s=Path('graph.cpp').read_text().replace('H>=10&&H<20','H>=10&&H<20').replace('||(H==5&&D[2*m+nev])','||(H==20&&D[2*m+4*nev+extra[i]])||(H==5&&D[2*m+nev])').replace('(H==11||H==12)','(H==11||H==12||H==20)')
Path('graph.cpp').write_text(s)
s=Path('persistent.py').read_text().split('if __name__')[0].replace("CDLL('./p","CDLL('./c").replace('2*m+width','2*m+4*width').replace(' if code==5:', ''' if code==20:
    rng=np.random.default_rng([83456,label])
    D0[2*m:]=(rng.random((width,4))<np.array([331/2047,44/1709,36/1662,45/1622])).ravel()
 if code==5:''')
s+="""
pol.update(yoked=(20,0))
if __name__=='__main__':
 for opt in sys.argv[1:]:
    if opt=='final':batch(opt,setup('four',940000,512,'C H O S one short yoked'))
    elif opt=='general':
        jobs=[]
        for g,k in [('three',931000),('bypass',932000),('path',933000),('long',935000),('eight',936000)]:jobs+=setup(g,k,64,'one short')
        batch(opt,jobs)
    else:raise ValueError(opt)
"""
Path('confirmed.py').write_text(s)
