# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/

import ast,math,json,sys
from collections import defaultdict
from itertools import product
from pathlib import Path
from struct import iter_unpack,unpack_from
base=Path("production/anatomy-wave64/card-four-chamber-heart-r2")
def read_def(n,p):return next(x for x in ast.parse((base/p).read_text(encoding="utf8")).body if isinstance(x,ast.FunctionDef) and x.name==n)
def install(fn):exec(compile(ast.fix_missing_locations(ast.Module(body=[fn],type_ignores=[])),"<independent read-only>","exec"),globals())
install(read_def("decode_geometry","author.py"));install(read_def("section_contours","author.py"));fn=read_def("surface_pair_screen","plane-study.py");fn.args.args=[ast.arg(arg="path")]
fn.body=ast.parse("points,faces=decode_geometry(path)").body+fn.body[4:-2]+ast.parse("return dict(triangles=len(faces),pairs=candidate_pairs,crossings=len(results),examples=results[:2])").body
install(fn)


from functools import lru_cache
from itertools import product
from struct import unpack_from,pack,unpack
def renderer_graph(field):
 raw=field.read_bytes()
 version,encoding,count=unpack_from("<HBxI",raw,4)
 assert raw[:4]==b"SDFB" and version in (2,3) and encoding==1
 origin=unpack_from("<3f",raw,12)
 bases=unpack_from("<3f",raw,24)
 scale=unpack_from("<f",raw,36)[0]
 stride=(len(raw)-64)//count
 bricks={}
 for start in range(64,len(raw),stride):
  x,y,z,level=unpack_from("<IIIB",raw,start)
  bricks[level,x,y,z]=start
 top=max(k[0] for k in bricks)
 size=[(n*8-1)*2**top+1 for n in unpack_from("<3I",raw,40)]
 spacing=[d/2**top for d in bases]
 @lru_cache(maxsize=300000)
 def distance(p,level):
  x,y,z=p
  key=level,x//8,y//8,z//8
  if key in bricks:
   offset=bricks[key]
   i=x%8+8*(y%8)+64*(z%8)
   val=unpack_from("<h",raw,offset+64+2*i)[0]
   if val: return unpack("<f",pack("<f",val*scale))[0]
   occupied=raw[offset+1088+i//8]&(1<<(i%8))
   return (-1 if occupied else 1)*scale/4
  if level==0:return 32767*scale
  lower=[v//2 for v in p]
  if all(v%2==0 for v in p):return distance(tuple(lower),level-1)
  def parent(corner):
   return tuple(o+(v%2)*d for o,v,d in zip(lower,p,corner))
  total=0.
  for k in range(8):
   corner=tuple((k>>axis)&1 for axis in range(3))
   total+=distance(parent(corner),level-1)
  return total/8
 def sdf(p):
  val=distance(p,top)
  return val if val else scale/4
 def cell(p):
  return tuple(max(0,min(n-1,round((w-o)/d))) for w,o,d,n in zip(p,origin,spacing,size))
 def metres(p):
  return tuple(o+i*d for i,o,d in zip(p,origin,spacing))
 steps=[tuple(s*v for v in edge) for edge in product((0,1),repeat=3) if any(edge) for s in (-1,1)]
 return sdf,cell,metres,steps,size,spacing,top

from pathlib import Path
from hashlib import sha256
from math import dist
import collections,math,itertools,ast,struct,json,sys
base=Path(r'C:/github/synth/production/anatomy-wave73/sense-bilateral-visual-chiasm-r3')
audit=Path('production/anatomy-wave71/dental-arches-pulp-r3/audit.py')
for name in ('dot','cross','sub','interp','f32','aperture_report'):
 f=next(x for x in ast.parse(audit.read_text(encoding='utf-8')).body if isinstance(x,ast.FunctionDef) and x.name==name)
 if name=='aperture_report':
  code=ast.unparse(f).replace('out.append(dict(triangles=len(tris)', 'out.append(dict(nativeTriangles=tris,triangles=len(tris)')
  code=code.replace("neg_count = 0", "neg_count = 0; tissue = []").replace("neg_count += len(triangulate(poly, False))","polys = triangulate(poly, False); neg_count += len(polys); tissue.extend(polys)").replace("return dict(plane=plane,", "return dict(tissueGeometry=tissue,plane=plane,")
  exec(code)
 else: install(f)
CORNERS=((0,0,0),(1,0,0),(0,1,0),(1,1,0),(0,0,1),(1,0,1),(0,1,1),(1,1,1))
TETS=((0,1,3,7),(0,3,2,7),(0,2,6,7),(0,6,4,7),(0,4,5,7),(0,5,1,7))
def contains(point,loop):
 x,z=point; state=False
 for (u,v),(a,b) in zip(loop,loop[1:]+loop[:1]):
  if (v>z)!=(b>z) and x<(a-u)*(z-v)/(b-v)+u:state=not state
 return state
class Values:
 def __init__(self,n,sdf):self.n=n;self.sdf=sdf
 def __getitem__(self,i):
  n=self.n; z,r=divmod(i,n*n);y,x=divmod(r,n);return self.sdf((x,y,z))


source=Path(sys.argv[1]); field=Path(sys.argv[2]); pl=list(map(float,sys.argv[3:7]))
m=decode_geometry(source)
sd,cell,w,steps,size,sp,_=renderer_graph(field); assert len(set(size))==1
v=(size[0],w((0,0,0)),w(tuple(x-1 for x in size)),Values(size[0],sd))
all_contours=section_contours(m,pl,retain_points=True)
contours=[x for x in all_contours if x["enclosedPositiveContour"]]
a=aperture_report(v,pl)
def contains_centroid(t,g):
    return contains([sum(k[j] for k in t[:3])/3 for j in g["axes"]],g["points"])
def vertex_in_lumen(t):
    depth=sum(contains_centroid(t,g) for g in all_contours)
    return depth>0 and depth%2==0
report=[]
for x in a["apertures"]:
    matches=[t for t in x["nativeTriangles"] if vertex_in_lumen(t)]
    report.append(dict(triangles=x["triangles"],exactContourCentroids=len(matches),
        exactCentroidAreaMm2=sum(t[3] for t in matches)*1e6,nativeAreaMm2=x["areaMm2"],centreMm=x["centroidMm"]))
out=dict(leafSha256=sha256(source.read_bytes()).hexdigest(),fieldSha256=sha256(field.read_bytes()).hexdigest(),
    plane=pl,grid=size,closedNativeContourAreasMm2=[g["areaM2"]*1e6 for g in contours],
    rawTissueTriangles=a["tissueTriangles"],rawLumenTriangles=a["lumenTriangles"],connectedPositiveCapGroups=report)
if len(sys.argv)>7 and sys.argv[7]!="-":
    excision=section_contours(decode_geometry(Path(sys.argv[7])),pl,retain_points=True)
    excision=[g for g in excision if g["enclosedPositiveContour"]]
    accepted=[t for t in a["tissueGeometry"] if any(contains_centroid(t,g) for g in excision)]
    out.update(intactExcisionRegionTrueTissueTriangles=len(accepted),
        intactExcisionRegionTissueAreaMm2=sum(t[3] for t in accepted)*1e6)
if len(sys.argv)>10:
    seed=tuple(float(v) for v in sys.argv[8:11])
    center=cell(seed)
    # Allow the containing lattice cell to choose its closest positive corner.
    nearby=[tuple(p+q for p,q in zip(center,offset)) for offset in CORNERS]
    positive=[p for p in nearby if sd(p)>0]
    if positive:
        start=min(positive,key=lambda q:dist(seed,w(q)))
        seen={start}
        pending=collections.deque(seen)
        exterior=None
        while pending and exterior is None:
            p=pending.popleft()
            if any(v in (0,size[i]-1) for i,v in enumerate(p)):
                exterior=p
                break
            for step in steps:
                q=tuple(v+k for v,k in zip(p,step))
                if q in seen or any(v<0 or v>=size[i] for i,v in enumerate(q)) or sd(q)<=0:
                    continue
                seen.add(q)
                pending.append(q)
        out["signedSeedComponent"]=dict(physicalSeedM=seed,chosenGridNode=start,
            chosenNodeSignM=sd(start),visitedPositiveNodes=len(seen),reachedGridExterior=exterior is not None,
            firstGridExteriorCoordinateM=w(exterior) if exterior is not None else None)
    else:
        out["signedSeedComponent"]=dict(physicalSeedM=seed,positiveGridAnchorFound=False)
print(json.dumps(out),flush=True)
