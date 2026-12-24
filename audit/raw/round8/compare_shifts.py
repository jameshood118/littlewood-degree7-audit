from pathlib import Path
pairs=[('++-+++++',5),('++-+++++',7),('+++---++',5),('+-+-++-+',7),('+-+-++-+',11),('+---+-++',5),('+---+-++',11),('+-+-+---',7),('+-+-+---',11),('+-+-+---',13),('+-+-+---',5)]
def vals(path):
    return [l for l in path.read_text().splitlines() if l.startswith('QC ROOTS') or (l.startswith('LIFTS') and 'level 5 ' in l)]
for s,p in pairs:
    a=vals(Path(f'qc_{s}_p{p}.log'));b=vals(Path(f'qc_{s}_p{p}_shift.log'))
    assert a and b and a==b,(s,p,len(a),len(b))
    print('SHIFT MATCH',s,p,len(a),'root/coefficient records')
