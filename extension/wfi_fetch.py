import subprocess,json,re
from pathlib import Path
for r in json.loads(Path('wfi.json').read_text()):
    k=r['dp_id']
    assert re.fullmatch(r'WFI\.2014-[0-9T:.-]+',k)
    p=Path(k+'.fits')
    if p.exists():continue
    print(k,flush=True)
    data=subprocess.check_output(['curl','-fsSL','--max-time','180','--max-filesize','160000000','https://dataportal.eso.org/dataPortal/file/'+k])
    print(len(data),data[:18],flush=True)
    if data[:2]==bytes([31,139]):
        import gzip
        data=gzip.decompress(data)
    if data[:2]==bytes([31,157]):data=subprocess.check_output(["uncompress","-c"],input=data)
    if not data.startswith(b"SIMPLE") or len(data)%2880:Path("wfi-pilot.raw").write_bytes(data)
    assert data.startswith(b'SIMPLE') and len(data)%2880==0
    p.write_bytes(data)
