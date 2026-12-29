# qjoin.py SEGDIR SIXDIR ENDDIR : joins chunks whose light part and all segments are there
import sys,os,struct,time,re
sd,od,ed=[x.rstrip('/')+'/' for x in sys.argv[1:4]];n=0;wait=[];L=set(os.listdir(sd))
for g in range(935):
    j='%03d.job'%g
    if j not in L or '%03d.light'%g not in L: continue
    f=od+'c%03d.pk'%g
    if os.path.exists(f) and os.path.getsize(f)>0: continue
    b=open(sd+j,'rb').read();J=struct.unpack('<%dI'%(len(b)//4),b);J=[J[i:i+3] for i in range(0,len(J),3)]
    assert [x[0] for x in J]==list(range(g*1000,min(934778,g*1000+1000),50)),(g,J)
    for k,s,ns in J: assert ns==(0 if s<=131072 else -(-s//131072)),(k,s,ns)
    need=['%06d_%02d.s'%(k,m) for k,s,ns in J for m in range(ns)]
    miss=[x for x in need if x not in L]
    if miss: wait.append((g,len(miss),len(need)));continue
    big={k for k,s,ns in J if ns};o=open(sd+'%03d.light'%g,'rb').read();assert len(o)%12==0
    for i in range(0,len(o),12): c=struct.unpack_from('<I',o,i)[0];assert g*1000<=c<g*1000+1000 and c//50*50 not in big
    for x in need:
        t=open(sd+x,'rb').read();assert len(t)%12==0
        for i in range(0,len(t),12): assert struct.unpack_from('<I',t,i)[0]//50*50==int(x[:6]),x
        o+=t
    r=[o[i:i+12] for i in range(0,len(o),12)];assert len(set(r))==len(r)
    open(f+'.j','wb').write(o);os.rename(f+'.j',f);time.sleep(1);assert os.path.getsize(f)==len(o)
    e=ed+'c%03d.end'%g
    if os.path.exists(e) and open(e,'rb').read()==b'PENDING\n': os.remove(e)
    n+=1;print('joined',g,len(r),'big',len(big))
print('joined now',n,'waiting for segments',wait)
