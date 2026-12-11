# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Cold replay of scored native sections, embedded phases and rigid address witnesses."""
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
from itertools import product
from math import dist,cos,sin,floor
from pathlib import Path
from struct import unpack_from
import json,subprocess,sys
from geometry import (HERE,PROD,ROOT_IRI,ASSET,SLUG,EXACT,PLANES,LUMEN,CAVITIES,LAYERS,PICK_NAMES,
                      RETINA_Z,COCHLEA_X,atlas,load,paths,old,rig_entries,media,cut,media_limits)
from semantics import FINAL,filesystem_path

CUTS=HERE/"native-release-cuts-apposed"/"export"
PROOFS=HERE/"apposed-evidence"
CAP=HERE/"native_cap_replay.py"
SEEDS={"media":(.046,.0045,0.),"vestibuli":(.046,.0185,0.),"tympani":(.046,-.0155,0.),
       "tunnel":(.046,-.004,0.),"periaxonal":(-.0478,.0575,-.0085),
       "capillary":(-.051,.043,.027),"dissection":(0.,-.0122,-.054)}
EXPECTED={"media":0,"tympani":1,"periaxonal":2}

def read(path): return filesystem_path(path).read_text(encoding="utf-8-sig")

def bidirectional_distance(source,target):
    step=6e-6
    def max_nearest(a,b):
        def cell(p):return tuple(floor(v/step) for v in p)
        bins=defaultdict(list)
        for point in b:
            bins[cell(point)].append(point)
        offsets=list(product((-1,0,1),repeat=3))
        values=[]
        for p in a:
            at=cell(p)
            neighbors=[q for n in offsets for q in bins[tuple(u+v for u,v in zip(at,n))]]
            values.append(min((dist(p,q) for q in neighbors),default=float("inf")))
        return max(values)
    return max_nearest(source,target),max_nearest(target,source)

def cap(key):
    leaf,field=paths(key)
    desc=CUTS/"sections"/(PICK_NAMES[key]+".json")
    d=json.loads(read(desc))
    exact=old.cut_contours(old.mesh_surface(leaf),PLANES[key],include_tissue=True)
    extra=[paths("dissection")[0]] if key=="intact" else ["-",*SEEDS[key]]
    args=[sys.executable,"-B",CAP,leaf,field,*PLANES[key],*extra]
    replay=json.loads(subprocess.run([str(x) for x in args],cwd=PROD.parent,capture_output=True,
        text=True,encoding="utf8",check=True).stdout)
    if replay["rawLumenTriangles"]!=d["lumen_triangles"] or replay["rawTissueTriangles"]!=d["cut_wall_triangles"] or d["source_sha256"]!=atlas.sha(leaf):
        raise ValueError(f"Native raw cut and registered field differ for {key}")
    if old.section_bytes(leaf,24)!=field.read_bytes():
        raise ValueError(f"Native field external bytes diverge from embedded section for {key}")
    if key=="intact":
        if d["lumen_triangles"] or replay["intactExcisionRegionTrueTissueTriangles"]<200:
            raise ValueError("The native retinal interface must contain intact tissue")
        genuine=0
    else:
        group=replay["connectedPositiveCapGroups"]
        if len(group)!=1 or group[0]["exactContourCentroids"]<350:
            raise ValueError(f"Target {key} lacks an isolated verified aperture {replay}")
        genuine=group[0]["exactContourCentroids"]
        if [p["iri"] for p in d["pick_groups"] if p["surface_region"]==2]!=[LUMEN[key]]:
            raise ValueError(f"Wrong target field IRI for {key}")
    payload=dict(key=key,apertureIri=LUMEN[key],source=atlas.pin(leaf),field=atlas.pin(field),
         nativeCut=atlas.pin(desc),exactCrossSection=exact,signedCentroidReadback=replay)
    proof=PROOFS/(key+"-exact-native-cap-proof.json")
    atlas.save(proof,payload)
    return dict(mode="enclosed",member="outputs/sections/"+desc.name,sourceSha256=atlas.sha(leaf),
        genuineLumenTriangles=genuine,excludedBoundaryTriangles=d["lumen_triangles"]-genuine,
        offTargetComponents=0,boundaryComparison=replay["connectedPositiveCapGroups"],artifacts=[atlas.pin(proof)]),payload

def material_ranges(source):
    body=source.read_bytes()
    table,n=unpack_from("<II",body,56)
    sections={}
    for k in range(table,table+n*24,24):
        offset,length=unpack_from("<II",body,k+4)
        sections[body[k]]=body[offset:offset+length]
    mat=next(v for v in sections.values() if v[:4]==b"MAT4")
    nm,nr,stride,record=unpack_from("<IIII",mat,8)
    result={}
    for k in range(24+nm*stride,len(mat),record):
        start,length,material,semantic=unpack_from("<IIQQ",mat,k)
        result[semantic]=dict(firstTriangle=start//3,triangleCount=length//3,
            firstIndex=start,indexCount=length,semanticHash=f"{semantic:016x}",materialId=material)
    if len(result)!=nr or record!=24: raise ValueError("Unresolved material range")
    return result,sections

def registration():
    primary=filesystem_path(FINAL)
    coordinates,triangles=atlas.decode_geometry(primary)
    ranges,sections=material_ranges(primary)
    order=["intact-retinal-matrix","cochlear-wall",
        "vestibuli-luminal-interface","tympani-luminal-interface","tunnel-luminal-interface",
        "basilar-membrane","reissner-membrane","stria-vascularis",
        "inner-hair-cell-row","outer-hair-cell-row-1","outer-hair-cell-row-2","outer-hair-cell-row-3",
        "tectorial-membrane","myelinated-axon-with-node","first-internodal-cleft-wall",
        "second-internodal-cleft-wall","brain-capillary-wall","endothelial-blood-interface",
        *(k+"-inner-boundary" for k in LAYERS[:9]),"foveolar-cone-segments","parafoveal-cone-segments",
        "parafoveal-rod-segments","parafoveal-bipolar-cell-witnesses","parafoveal-ganglion-cell-witnesses",
        "endothelial-tight-junction-comparator","capillary-basement-membrane","astrocytic-endfeet"]
    assert len(order)==len(ranges)
    actual_ranges=sorted(ranges.values(),key=lambda value:value["firstTriangle"])
    material_registration=dict(zip(order,actual_ranges))
    def region(iri):
        item=material_registration[iri]
        a=item["firstTriangle"]
        return item,triangles[a:a+item["triangleCount"]]
    def points(faces):
        return [coordinates[i] for i in {j for t in faces for j in t}]
    def footprint(faces):
        pp=points(faces)
        return [tuple(f(p[k] for p in pp) for k in range(3)) for f in (min,max)]
    def fit(faces,source):
        sample,triangle=atlas.decode_geometry(source)
        if len(faces)!=len(triangle):
            raise ValueError(f"Surface face counts differ {source}: {len(faces)} vs {len(triangle)}")
        pp=points(faces)
        lhs,rhs=bidirectional_distance(sample,pp)
        if max(lhs,rhs)>.000006: raise ValueError(f"Source geometry changed at {source}: {lhs}, {rhs}")
        return dict(wholeToLocalMaxM=rhs,localToWholeMaxM=lhs,wholeRegion=footprint(faces))
    retinal_row,retinal_surface=region("intact-retinal-matrix")
    retinal_fit=fit(retinal_surface,paths("intact")[0])
    intact_pts,_=atlas.decode_geometry(paths("intact")[0])
    dissection_points,_=atlas.decode_geometry(paths("dissection")[0])
    d1,_=bidirectional_distance(intact_pts,dissection_points)
    if d1>.000006: raise ValueError("Retinal dissection changed the original shell")
    membrane_index={}
    for name,test in (
        ("reissner-membrane",lambda x,y: (-.007<x<.013 and y*1000>sum(media_limits(x*1000))/2)),
        ("basilar-membrane",lambda x,y: (-.009<x<.015 and y*1000<sum(media_limits(x*1000))/2)),
        ("stria-vascularis",lambda x,y: (.0155<x<.0202 and .003<y<.012)),
        ):
        media_row,media_faces=region(name)
        indices=[]
        for n,face in enumerate(media_faces):
            center=tuple(sum(coordinates[v][i] for v in face)/3 for i in range(3))
            x,y,z=center
            if abs(z)<.004 and test(x-COCHLEA_X*.001,y):
                indices.append(n+media_row["firstTriangle"])
        if not indices: raise ValueError(f"Missing native material footpoint {name}")
        membrane_index[name]=indices
    phase={}
    for i,name in enumerate(LAYERS[:9]):
        item,faces=region(name+"-inner-boundary")
        ring_pts=points(faces)
        prop=min(((x/.042)**2+((z-RETINA_Z*.001)/.030)**2)**.5 for x,_,z in ring_pts)
        if 4<=i<=8 and prop<.184: raise ValueError("An inner lamina crossed the central displaced foveola")
        phase[name]=dict(**item,displayBoundsM=footprint(faces),nearestFovealNormalizedRadius=prop)
    cells={}
    for name in ("foveolar-cone-segments","parafoveal-cone-segments","parafoveal-rod-segments",
                 "parafoveal-bipolar-cell-witnesses","parafoveal-ganglion-cell-witnesses",
                 "inner-hair-cell-row","outer-hair-cell-row-1","outer-hair-cell-row-2","outer-hair-cell-row-3",
                 "tectorial-membrane","endothelial-tight-junction-comparator","capillary-basement-membrane","astrocytic-endfeet"):
        item,faces=region(name)
        cells[name]=dict(**item,nativeBoundsM=footprint(faces))
        if "hair-cell-row" in name:
            minimum={}
            for x,y,z in points(faces):
                key=round(z/.00237)
                floor,_=media_limits(x*1000-COCHLEA_X,z*1000)
                minimum[key]=min(minimum.get(key,float("inf")),y*1000-floor)
            cells[name]["minFootingToBasilarSurfaceDisplayMm"]=min(minimum.values())
            if abs(cells[name]["minFootingToBasilarSurfaceDisplayMm"])>.006:
                raise ValueError(f"Basal contact is displaced from the native floor: {name}")
            cells[name]["supportTissue"]="Each indexed epithelial cell-row mesh includes a basal stalk. Its footprint apposes the same planar basilar tissue surface in the native cavity wall."
    # The physical shell stays watertight. Indexed phase sheets have intentional open rims
    # and retain no solid/fluid ownership in the independent bulk SDFB.
    gross=HERE/"native-gross-apposed/export/native-gross.10d"
    physical=atlas.inspect_leaf(gross)
    if any(physical[k] for k in ("boundaryEdges","nonmanifoldEdges","unbalancedEdges","degenerateFaces")):
        raise ValueError("A physical wall surface is damaged")
    crossing=load("neuro_native_crossings",PROD/"anatomy-wave74/dev-term-placenta-cord-r3/crossings.py")
    actual=crossing.surface_pair_screen(coordinates,triangles,report_limit=1000)
    floor_range=material_registration["basilar-membrane"]
    basal_ranges=[material_registration[name] for name in (
        "inner-hair-cell-row","outer-hair-cell-row-1","outer-hair-cell-row-2","outer-hair-cell-row-3")]
    def within(face,region):
        return region["firstTriangle"]<=face<region["firstTriangle"]+region["triangleCount"]
    def contact(pair):
        for i,j in (pair,pair[::-1]):
            if not within(i,floor_range) or not any(within(j,r) for r in basal_ranges):
                continue
            outer=[coordinates[v][1] for v in triangles[i]]
            inner=[coordinates[v][1] for v in triangles[j]]
            if max(outer)==min(outer)==min(inner) and abs(min(inner)-.0013)<.000003:
                return True
        return False
    contacts=[v for v in actual["firstCrossings"] if contact(v["triangles"])]
    actual["plannedBasilarExactPlanarContacts"]=len(contacts)
    actual["properPenetrationsAwayFromPlannedFaceContact"]=actual["crossingPairs"]-len(contacts)
    actual["plannedSameQuantizedPlaneM"]=contacts[0]["triangleVertices"][0][0][1] if contacts else None
    actual["firstCrossings"]=[v for v in actual["firstCrossings"] if not contact(v["triangles"])][:10]
    if actual["properPenetrationsAwayFromPlannedFaceContact"]:
        raise ValueError(f"Native whole has proper penetrations: {actual}")
    rig=sections[16]
    slots={}
    for n,entry in enumerate(rig_entries()):
        i=32+n*64
        key,parent=unpack_from("<QH",rig,i)
        if key!=atlas.q_hash(entry["iri"]) or parent!=entry.get("parent",65535):
            raise ValueError(f"Wrong SKL2 identity/parent at {n}")
        slots[entry["iri"]]=dict(jointIndex=n,parentIndex=None if parent==65535 else parent,
                             nativeLimitRad=unpack_from("<ffff",rig,i+16))
    motions=[]
    for k,anchor,length in (("basilar-membrane",(.031,.001,0.),.028),("tectorial-membrane",(.045,.006,0.),.013)):
        allowed=slots[ROOT_IRI+k]["nativeLimitRad"][0]
        for requested in (-.14,0.,.14):
            applied=max(-allowed,min(allowed,requested))
            moved=(anchor[0]+length*cos(applied),anchor[1]+length*sin(applied),anchor[2])
            if abs(dist(anchor,moved)-length)>1e-12:
                raise ValueError("Display pivot altered the invariant lever length")
            motions.append(dict(joint=k,pivotMetres=anchor,requestedRadians=requested,appliedRadians=applied,
                            endpointMetres=moved,leverLengthMetres=length))
    report=PROOFS/"native-material-phase-and-motion-registration.json"
    atlas.save(report,dict(primary=atlas.pin(primary),physicalWallSource=atlas.pin(gross),physicalTopology=physical,
        exactOrderedNativeMaterialRanges=material_registration,
        wholeProperCrossingScreen=actual,nativePhases=phase,retinalShellFit=retinal_fit,
        originalShellUnchangedInDissectionMaxMetres=d1,scoringPhase="Boundary 1 is the exact authored RPE-to-segment coordinate surface.",
        registeredCochlearMembraneAndStriaTriangles=membrane_index,anatomicalCellAndBarrierRanges=cells,skl2=slots,
        activeTeachingRigProbe=motions,unactuatedScope="The display rig provides constrained landmark-relative motion. It has no mass, viscoelastic modulus, fluid pressure or clinical inference."))
    return report

def verify():
    cut(filesystem_path(FINAL),CUTS.parent.name)
    with ThreadPoolExecutor(max_workers=5) as pool:
        handled=dict(zip(PLANES,pool.map(cap,PLANES)))
    registration_path=registration()
    reviews={}
    for key,i in EXPECTED.items():
        target,readback=handled[key]
        target["artifacts"].append(atlas.pin(registration_path))
        if key=="tympani":
            target["artifacts"].extend(handled["tunnel"][0]["artifacts"])
        if key=="periaxonal":
            for other in ("intact","dissection","capillary"):
                target["artifacts"].extend(handled[other][0]["artifacts"])
        reviews[CAVITIES[i]]=target
    proof=PROOFS/"target-reviews.json"
    atlas.save(proof,dict(targetReviews=reviews,physicallySeparateChartSubregionReplays={
        key:dict(leafSha=record[1]["source"]["sha256"],trueCount=record[0]["genuineLumenTriangles"],
            physicalComponent=record[1]["signedCentroidReadback"].get("signedSeedComponent"))
        for key,record in handled.items()}, retinalInterfaceScope="Apposed retinal matrix remains occupied in the primary. The same-coordinate absent-tissue chart is teaching dissection only."))
    return handled

if __name__=="__main__":
    verify()
