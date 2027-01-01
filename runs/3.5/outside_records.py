# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.


import sys,re,csv,pymupdf
pymupdf.TOOLS.mupdf_display_errors(False)
def n(x): return re.sub(r'\s+','',x.replace('\u2212','-').replace('\u2013','-').replace('\ufb01','fi').replace('\ufb02','fl')).replace('-','')
def say(p,head,qs):
    t=n(' '.join(x.get_text() for x in pymupdf.open(p)).replace('\0','')); print(head)
    for q in qs: print('  ','FOUND    ' if n(q) in t else 'NOT FOUND',q)
say(sys.argv[1],'arXiv:2612.15947, page 2',['the latest calibration was 0.2-1.3 h old on the IBM devices'])
say(sys.argv[2],'arXiv:2612.43852, page 13, fez qubit 23',['wrongly 24 % of the time at zero depth (calibration data: 0.6 %)','a control qubit on the same device read 0.998'])
say(sys.argv[3],'arXiv:2612.06168, pages 7 and 8, fez qubit 72',['asymmetry is -0.286 in the previous snapshot and +0.080 in the one in force; its observed bias is -0.214 in both jobs','is another candidate, which we have not tested','predicts the bias of the other 134 qubits'])
seen={}
for r in csv.DictReader(open(sys.argv[4])):
    if r['backend_name'].startswith('ibm'): seen[(r['submit_time_utc'][:10],r['backend_name'])]=float(r['hours_since_calibration'])
print('Age of the IBM record at each submission, hours, from the posted table')
for k in sorted(seen): print('  ',k[0],k[1],'%.2f'%seen[k])
print('   days (UTC):',len({k[0] for k in seen}),' youngest %.2f, oldest %.2f hours'%(min(seen.values()),max(seen.values())))
