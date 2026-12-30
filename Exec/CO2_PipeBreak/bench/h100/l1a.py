# Wall attribution of GPU time by kernel group from an nsys sqlite (each busy instant split among running kernels),
# plus host launch/sync API totals. Usage: l1a.py nsys.sqlite
import sqlite3,sys,collections
db=sqlite3.connect(sys.argv[1]);c=db.cursor()
rows=c.execute("""select k.start,k.end,s.value,k.correlationId from CUPTI_ACTIVITY_KIND_KERNEL k join StringIds s on k.demangledName=s.id""").fetchall()
def grp(n):
  if 'CellConservativeLinear::interp' in n or 'PsCellConsLinear::interp' in n or 'mf_cell_cons_lin_interp' in n: return 'cc_interp'
  if 'CFInterp' in n or 'Quartic' in n: return 'cf_quartic'
  if 'relax' in n: return 'relaxation'
  if 'PS_umeth' in n: return 'PS_umeth'
  return 'other'
ev=[]
for i,r in enumerate(rows): ev.append((r[0],1,i)); ev.append((r[1],-1,i))
ev.sort(key=lambda e:(e[0],e[1]))
run=set(); last=None; share=collections.Counter(); excl=collections.Counter(); summ=collections.Counter(); busy=0
for t,typ,i in ev:
  if last is not None and run and t>last:
    dt=t-last; busy+=dt
    gs=[grp(rows[j][2]) for j in run]
    for g in gs: share[g]+=dt/len(gs)
    if len(set(gs))==1: excl[gs[0]]+=dt
  if typ==1: run.add(i)
  else: run.discard(i)
  last=t
for r in rows: summ[grp(r[2])]+=r[1]-r[0]
span=max(r[1] for r in rows)-min(r[0] for r in rows)
tot=sum(summ.values())
print('span ms %.0f  GPU busy (any kernel) ms %.0f  summed durations ms %.0f'%(span/1e6,busy/1e6,tot/1e6))
print('%-12s %9s %7s %9s %7s %9s'%('group','sum ms','sum%','share ms','share%','alone ms'))
for g in ('cc_interp','cf_quartic','relaxation','PS_umeth','other'):
  print('%-12s %9.1f %6.1f%% %9.1f %6.1f%% %9.1f'%(g,summ[g]/1e6,100*summ[g]/tot,share[g]/1e6,100*share[g]/busy,excl[g]/1e6))
# host API cost of interp launches
ids={r[3] for r in rows if grp(r[2])=='cc_interp'}
rt=c.execute("select r.start,r.end,r.correlationId,s.value from CUPTI_ACTIVITY_KIND_RUNTIME r join StringIds s on r.nameId=s.id").fetchall()
lt=[(e-s) for s,e,cid,n in rt if cid in ids]
print('cc_interp launches %d, host launch API ms %.1f (%.1f us each)'%(len(lt),sum(lt)/1e6,sum(lt)/len(lt)/1e3 if lt else 0))
api=collections.Counter(); cnt=collections.Counter()
for s,e,cid,n in rt: api[n.split('_v')[0]]+=e-s; cnt[n.split('_v')[0]]+=1
print('runtime API top:',', '.join('%s %d calls %.0f ms'%(n,cnt[n],api[n]/1e6) for n,_ in api.most_common(6)))
