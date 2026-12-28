from pathlib import Path
import os,zipfile,io,sys,subprocess
V=Path(os.environ['V'])
size=59477326151
url='https://zenodo.org/api/records/10535719/files/MAGE.v1.0.data.zip/content'
def get(a,b,path):
    if path.exists() and path.stat().st_size==b-a: return
    subprocess.run(['curl','-fsSL','--retry','3','--retry-all-errors','--max-time','210','--max-filesize',str(b-a),'-r',f'{a}-{b-1}','-D',str(path.with_suffix('.headers')),'-o',str(path),url],check=True)
    assert f'content-range: bytes {a}-{b-1}/{size}' in path.with_suffix('.headers').read_text().lower() and path.stat().st_size==b-a
get(size-1048576,size,V/'tail.bin')
class Offset(io.BytesIO):
    def __init__(self,path,offset):
        super().__init__(path.read_bytes())
        self.offset=offset
    def tell(self):
        return super().tell()+self.offset
    def seek(self,offset,whence=0):
        return super().seek(offset-(self.offset if whence==0 else 0),whence)+self.offset
z=zipfile.ZipFile(Offset(V/'tail.bin',size-1048576))
if len(sys.argv)==1:
    for j,i in enumerate(z.filelist):print(j,i.filename,i.compress_size,i.file_size,i.header_offset)
for pair in sys.argv[1:]:
    j,name=pair.split('=')
    i=z.filelist[int(j)]
    print(i.filename,i.file_size,flush=True)
    assert i.file_size<500000000 and i.compress_size<300000000
    a=i.header_offset
    path=V/(name+'.part')
    get(a,a+1024+i.compress_size,path)
    z.fp=Offset(path,a)
    data=z.read(i)
    assert len(data)==i.file_size
    (V/name).write_bytes(data)
