# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native display-only open inspections registered to the authored section coordinates."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from geometry import (HERE,ROOT_IRI,LAYERS,atlas,ring_loft,retina_block,neuroretinal_cells,
    cochlea_rows,cochlear_boundary_materials,CAVITY_PROFILES,nerve_render,capillary_rings,bbb_interfaces)

PAL=((.56,.22,.24,1.),(.83,.62,.35,1.),(.83,.68,.84,1.),(.46,.30,.62,1.),
    (.67,.41,.68,1.),(.45,.23,.54,1.),(.66,.49,.76,1.),(.79,.54,.70,1.),(.71,.59,.84,1.),(.79,.72,.91,1.))
AIR=(.36,.68,.77,1.)
BONE=(.78,.67,.45,1.)

def clip(rows,name,source,coordinate,normal,cap=False):
    rows.append(atlas.invoke(name,"manifold.bisect_plane",
        "{mesh:"+source+",plane_origin:"+atlas.vibe_data(coordinate)+",plane_normal:"+atlas.vibe_data(normal)+
        ",fill_cap:"+str(cap).lower()+",clear_inner:false,clear_outer:true}"))
    return name

def preview(which):
    rows=atlas.HEADER.copy()
    parts=[]
    if which=="retina":
        for i,(name,color) in enumerate(zip(LAYERS,PAL)):
            key=f"retinal_phase_{i}"
            profiles=retina_block(i,i+1,inner=.244 if i in (5,6,7,8) else .009)
            # Separate the duplicate render skins by 18 µm only in this display optic.
            # The full native atlas has single shared phase surfaces.
            sheets=[[(x,y+(-.000009 if k<len(profiles)/2 else .000009),z) for x,y,z in ring]
                    for k,ring in enumerate(profiles)]
            ring_loft(rows,key,sheets,closed=i in (5,6,7,8))
            parts.append((key,name,color))
        for (mesh,label),color in zip(neuroretinal_cells(rows),(PAL[1],PAL[1],PAL[0],PAL[6],PAL[7])):
            parts.append((mesh,label,color))
        at,normal=(.00073,0.,0.),(1.,0.,0.)
    elif which=="corti":
        cochlea_rows(rows,CAVITY_PROFILES)
        cochlear_boundary_materials(rows)
        parts=[
            ("cochlea_boundary","cochlear-wall",BONE),
            ("basilar_surface","basilar-membrane",(.85,.77,.61,1.)),
            ("reissner_surface","reissner-membrane",(.68,.82,.92,1.)),
            ("stria_surface","stria-vascularis",(.77,.33,.40,1.)),
            ("vestibuli_inward","scala-vestibuli-perilymph",AIR),
            ("tympani_inward","scala-tympani-perilymph",AIR),
            ("tunnel_inward","tunnel-of-corti-cortilymph",(.81,.68,.89,1.)),
            ("inner_hair_cell_row.mesh","inner-hair-cell-row",(.98,.51,.24,1.)),
            *((f"outer_hair_cell_row_{i}.mesh",f"outer-hair-cell-row-{i}",(.96,.53+.09*i,.43,1.)) for i in (1,2,3)),
            ("tectorial_membrane","tectorial-membrane",(.90,.75,.38,1.))]
        at,normal=(0.,0.,.00047),(0.,0.,1.)
    elif which=="bbb-node":
        nerve_render(rows)
        ring_loft(rows,"endothelium_outer",capillary_rings(7.4))
        ring_loft(rows,"blood_inward",capillary_rings(4.4,14.5),inward=True)
        astro=bbb_interfaces(rows)
        parts=[
            ("axon","myelinated-axon-with-node",(.56,.66,.82,1.)),
            ("anter_empty","periaxonal-internodal-cleft",(.80,.71,.43,1.)),
            ("poster_empty","posterior-periaxonal-cleft",(.80,.71,.43,1.)),
            ("endothelium_outer","brain-capillary-wall",(.65,.41,.49,1.)),
            ("blood_inward","brain-capillary-blood-lumen",(.80,.32,.39,1.)),
            ("endothelial_junction_boundary","endothelial-tight-junction-comparator",(.45,.26,.45,1.)),
            ("capillary_basement_boundary","capillary-basement-membrane",(.86,.59,.61,1.)),
            (astro,"astrocytic-endfeet",(.53,.72,.83,1.))]
        at,normal=(0.,0.,-.00853),(0.,0.,1.)
    else:
        raise ValueError(which)
    parts=[(clip(rows,f"cut_{i}",source,(0.,0.,.02747) if which=="bbb-node" and i>=3 else at,normal),name,color)
           for i,(source,name,color) in enumerate(parts)]
    prefix="{title:"+atlas.sq(which+" native opened inspection")+",parts:["
    data=",".join("{key:"+atlas.sq(key)+",mesh:"+key+",semantic_id:"+atlas.sq(ROOT_IRI+iri)+
                  ",color:"+atlas.vibe_data(color)+',shading:"smooth"}' for key,iri,color in parts)
    rows.append(atlas.invoke("opened","manifold.sweep_assembly_profile",prefix+data+"]}"))
    folder=HERE/("inspection-phase-"+which)
    source=folder/"export"/(which+"-native-open-inspection.10d")
    atlas.execute_vibe(folder,atlas.source(rows,{source.name:"opened.container_10d"}),"opened.hmc")
    if not (folder/"preview").exists():
        atlas.native(["preview","--asset",source,"--out",folder/"preview"],folder/"preview.log")
    return which,dict(registeredPlane=dict(originMetres=at,normal=normal),
        extraBarrierPlane=dict(originMetres=(0.,0.,.02747),normal=normal) if which=="bbb-node" else None,
        duplicatedRetinalRenderSurfaceSeparationMetres=.000018 if which=="retina" else None,nativeOpenSection=atlas.pin(source),
        nativeAuthoring=atlas.pin(folder/"source.vibe"),renderReceipt=atlas.pin(folder/"preview/review-receipt.json"),
        views={k:atlas.pin(folder/"preview"/(k+"-view-assumed.png")) for k in ("front","side","three-quarter")})

if __name__=="__main__":
    with ThreadPoolExecutor(max_workers=3) as pool:
        inspected=dict(pool.map(preview,("retina","corti","bbb-node")))
    atlas.save(HERE/"apposed-native-inspection-views.json",dict(charts=inspected,
        scope="Layer-coloured sectional optics use the same chart coordinates. Canonical signed occupancy and exact selector counts are reported separately."))
