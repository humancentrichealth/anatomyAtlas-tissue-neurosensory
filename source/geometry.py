# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Wave 82 native histological display charts, adapted from Wave 59 golden B and Wave 66."""
from concurrent.futures import ThreadPoolExecutor
from importlib.util import module_from_spec, spec_from_file_location
from math import cos, exp, pi, sin
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
PROD=HERE.parents[1]
WORK=Path("C:/github/anatomy/working/medical-atlas")
GOLD=PROD/"anatomy-wave59/dig-enteric-wall-r2/author.py"
PREVIOUS=PROD/"anatomy-wave66/tissue-neurosensory-retina-r2/author.py"
JOB="TISSUE-NEUROSENSORY"
PRODUCER="w82-p8-tissue-neurosensory-retina-corti"
SLUG="adult-retinal-foveal-ten-layer-column-cochlear-organ-of-corti-scala-media-tectorial-hair-cells-and-blood-brain-barrier-myelinated-node-of-ranvier-skl2"
ASSET="urn:qualia:anatomy:medical-atlas:tissue:adult-reference:"+SLUG+":r3"
ROOT_IRI=ASSET+"#"
FRAGMENTS=("cochlear-scala-media-endolymphatic-duct-lumen",
           "inner-tunnel-of-corti-and-scala-tympani-perilymph-lumen",
           "subretinal-and-periaxonal-neurovascular-cleft")
CAVITIES=tuple(ROOT_IRI+x for x in FRAGMENTS)
WALL=ROOT_IRI+"intact-neurosensory-specimen-wall"
NEUTRAL=ROOT_IRI+"unassigned-multi-specimen-section-control"
EXACT={
 "coronal-organ-of-corti-three-scalae-and-tunnel":(0.,0.,1.,0.),
 "sagittal-ten-layer-retinal-foveal-column":(1.,0.,0.,0.),
 "transverse-node-of-ranvier-and-bbb-capillary":(0.,1.,0.,-.043),
}
LUMEN={
 "media":CAVITIES[0], "tympani":CAVITIES[1],
 "vestibuli":ROOT_IRI+"scala-vestibuli-perilymph", "tunnel":ROOT_IRI+"tunnel-of-corti-cortilymph",
 "periaxonal":CAVITIES[2],
 "dissection":ROOT_IRI+"registered-retina-rpe-teaching-separation",
 "intact":NEUTRAL, "capillary":ROOT_IRI+"brain-capillary-blood-lumen",
}
PLANES={
 **{k:(0.,0.,1.,0.) for k in ("media","tympani","vestibuli","tunnel")},
 "intact":(1.,0.,0.,0.),"dissection":(1.,0.,0.,0.),
 "periaxonal":(0.,1.,0.,-.0575),"capillary":(0.,1.,0.,-.043),
}
PICK_NAMES={
 "media":"coronal-scala-media-endolymph",
 "tympani":"coronal-scala-tympani-perilymph",
 "vestibuli":"coronal-scala-vestibuli-perilymph",
 "tunnel":"coronal-tunnel-of-corti-cortilymph",
 "intact":"sagittal-intact-apposed-retinal-filling",
 "dissection":"sagittal-retina-rpe-teaching-separation",
 "periaxonal":"transverse-internodal-periaxonal-cleft",
 "capillary":"transverse-bbb-endothelial-capillary-blood",
}

def load(name,path):
    spec=spec_from_file_location(name,path)
    module=module_from_spec(spec)
    sys.modules[name]=module
    spec.loader.exec_module(module)
    return module

gold=load("golden_histology_b",GOLD)
old=load("prior_wave66_retina_axon",PREVIOUS)
atlas=load("native_histology_pipeline",PROD/"anatomy-wave74/dev-term-placenta-cord-r3/author.py")
cut_api=load("native_cut_util",PROD/"anatomy-wave68/found-ledger-ids-r2/author.py")
atlas.HERE,atlas.SLUG,atlas.ASSET=HERE,SLUG,ASSET
atlas.MEMBER="outputs/"+SLUG+".10d"
atlas.WALL,atlas.NEUTRAL=WALL,NEUTRAL

LAYERS=old.LAYERS
# The foveolar column has elongated cone segments and tapered thin Müller-derived
# surfaces. The displaced inner laminae have zero thickness in the central zone.
THICKNESS=(1.55,4.40,.46,3.92,3.10,3.25,2.85,2.08,1.47,.62)
RETINA_Z=-54.
COCHLEA_X=46.
CAPILLARY=(-51.,43.,27.)
REVISION="-apposed"
TYPED={"primary","tympani","periaxonal"}
DETAIL="histology"
old.AXON=(-.055,.043,-.009)

def retinal_boundary(i,r,a):
    base=-15.5+2.9*r*r+0.25*r*r*cos(2*a)
    prominence=exp(-(r/.32)**2)
    displacement=max(0.,min(1.,(r-.19)/.36))
    displacement=displacement**2*(3-2*displacement)
    shoulder=exp(-((r-.46)/.24)**2)
    factors=(1,1+.48*prominence,1,1+.20*prominence,.29+.71*displacement+.25*shoulder,
             displacement*(1+.19*shoulder),displacement,displacement,displacement,1)
    return base+sum(t*f for t,f in zip(THICKNESS[:i],factors[:i]))

def modeled_ring(radius,height,n=64):
    return [(((42.*radius)*(1+.015*cos(3*a))*sin(a))*.001,
             height(radius,a)*.001,
             (RETINA_Z+(30.*radius)*(1+.018*sin(2*a))*cos(a))*.001)
            for a in (2*pi*i/n for i in range(n))]

def retina_block(a,b,inner=.008,edge=.96,strip=False):
    radii=[inner+(edge-inner)*i/14 for i in range(15)]
    lo=lambda r,t:retinal_boundary(a,r,t)
    hi=lambda r,t:retinal_boundary(b,r,t)
    upper=[modeled_ring(r,hi) for r in radii]
    lower=[modeled_ring(r,lo) for r in reversed(radii)]
    return upper+lower if not strip else [lower[0],upper[-1]]

def retina_dissection():
    radii=[.008+.78*i/15 for i in range(16)]
    def hi(r,a):
        return retinal_boundary(1,r,a)+2.9-.68*(r/.79)**5
    def lo(r,a):
        return retinal_boundary(1,r,a)
    return [modeled_ring(r,hi) for r in radii]+[modeled_ring(r,lo) for r in radii[::-1]]

def ring_loft(rows,name,rings,inward=False,caps=True,closed=False,reverse=False):
    if inward != reverse:
        rings=[r[::-1] for r in rings]
    if closed:
        rows.extend(old.annular_mesh(name,rings))
    else:
        rows.append(old.loft_invoke(name,old.vibe_sections(rings),interpolation="linear",caps=caps,samples=2))
    return name

def cochlear_rings(profile,depth,zshift=0.,samples=56):
    stations=((-1.,.81),(-.89,.94),(-.64,.995),(-.30,1.024),(0.,1.),
              (.30,.985),(.64,1.014),(.89,.955),(1.,.82))
    x0,y0=profile(0.)
    points=[profile(2*pi*k/samples) for k in range(samples)]
    xc=sum(x for x,_ in points)/samples
    yc=1.30 if profile is media else sum(y for _,y in points)/samples
    return [[((COCHLEA_X+xc+(x-xc)*factor)*.001,
              (yc+(y-yc)*factor)*.001,(zshift+depth*z)*.001) for x,y in points] for z,factor in stations]

def outer(a):
    vertical=37.5 if sin(a)>=0 else 34.
    return 34.*cos(a)*(1.+.045*cos(3*a)),vertical*sin(a)*(1.+.07*cos(2*a+.4))

def media(a):
    x=2.4+17.8*cos(a)
    lower=1.0+.43*cos((x-2)*.19)
    upper=9.1+.39*(x-2.4)
    mid=(lower+upper)*.5
    s=sin(a)
    y=(mid+(upper-lower)*.5*s*(1+.11*cos(a)) if s>=0 else
       1.30+(mid-1.30)*max(0.,1.+s/.61)**2)
    return x,y

def upper_scala(a):
    x=-1.+22.5*cos(a)
    lower=15.0+.24*(x+1)
    upper=20.8+.06*x
    return x,(lower+upper)*.5+(upper-lower)*.5*sin(a)

def lower_scala(a):
    x=-1.+22.*cos(a)
    cap=8.1+.017*x*x
    return x,-15.5+cap*sin(a)*(1+.055*cos(a))

def corti_tunnel(a):
    x=.3+4.7*cos(a)
    lower=-6.25
    upper=-1.52+.29*cos(a)-.35*cos(2*a)
    return x,(lower+upper)*.5+(upper-lower)*.5*sin(a)

def media_limits(x,z=0.):
    rings=cochlear_rings(media,11.)
    lo,hi=next((p,q) for p,q in zip(rings,rings[1:]) if p[0][2]*1000<=z<=q[0][2]*1000)
    t=(z-lo[0][2]*1000)/((hi[0][2]-lo[0][2])*1000)
    a0=[(1000*(u[0]+t*(v[0]-u[0]))-COCHLEA_X,1000*(u[1]+t*(v[1]-u[1]))) for u,v in zip(lo,hi)]
    heights=[]
    for (x0,y0),(x1,y1) in zip(a0,a0[1:]+a0[:1]):
        if min(x0,x1)<=x<=max(x0,x1) and x0!=x1:
            heights.append(y0+(y1-y0)*(x-x0)/(x1-x0))
    return min(heights),max(heights)

def vertical_cell(x,y,z,scale=1.):
    stations=((0.,.39),(.13,.49),(.31,.50),(.38,.86),(.52,.98),(.75,.88),(1.,.58),
              (1.05,.45),(1.17,.27),(1.31,.155))
    return [[((COCHLEA_X+x+.24*t+scale*radius*cos(a))*.001,(y+scale*3.12*t)*.001,
              (z+scale*radius*.78*sin(a))*.001)
              for a in (2*pi*i/16 for i in range(16))] for t,radius in stations]

def tectorial_profile():
    def plane(a):
        x=6.1+7.25*cos(a)
        return x,8.3+.265*(x-6.1)+.29*sin(a)
    return cochlear_rings(plane,5.5,samples=40)

def cochlear_epithelium(rows):
    structures=[]
    for i,x in enumerate((-2.85,2.0,5.25,8.5)):
        parts=[]
        for k,z in enumerate((-7.15,-4.75,-2.38,0.,2.37,4.74,7.12)):
            scale=.94 if i==0 else .74
            lower,_=media_limits(x,z)
            name=f"hair_{i+1}_{k+1}"
            ring_loft(rows,name,vertical_cell(x,lower,z,scale))
            parts.append(name)
        label="inner_hair_cell_row" if i==0 else f"outer_hair_cell_row_{i}"
        structures.append(atlas.combine(rows,label,parts))
    ring_loft(rows,"tectorial_membrane",tectorial_profile(),reverse=True)
    return [*structures,"tectorial_membrane"]

def nerve_render(rows,occupancy="both"):
    rows.append(old.loft_invoke("axon",old.vibe_sections(old.nerve_wall()),interpolation="linear"))
    if occupancy=="none":
        return "axon"
    anterior,posterior=old.periaxonal_cutter()
    rows.extend(old.annular_mesh("anter_empty",anterior[::-1]))
    if occupancy=="anterior":
        return atlas.combine(rows,"node_register",["axon","anter_empty"])
    rows.extend(old.annular_mesh("poster_empty",posterior[::-1]))
    return atlas.combine(rows,"node_register",["axon","anter_empty","poster_empty"])

def capillary_rings(radius,extent=17.,n=56):
    x,y,z=CAPILLARY
    return [[((x+.8*sin(t)+radius*(1+.045*cos(3*a+t))*cos(a))*.001,
              (y+t*extent)*.001,
              (z-.45*sin(t)+radius*.89*(1+.065*cos(2*a))*sin(a))*.001)
            for a in (2*pi*i/n for i in range(n))] for t in (-1,-.88,-.6,-.3,0.,.3,.6,.88,1.)]

def retinal_rows(rows,intact=True):
    ring_loft(rows,"retina",retina_block(0,10))
    if intact:
        return "retina"
    ring_loft(rows,"dissected",retina_dissection(),inward=True)
    return atlas.combine(rows,"separated_retina",["retina","dissected"])

def laminar_sheets(rows):
    parts=[]
    for i in range(1,10):
        start=.195 if 5<=i<=9 else .008
        rings=[modeled_ring(start+(.946-start)*j/17,lambda r,a:retinal_boundary(i,r,a)) for j in range(18)]
        key=f"lamina_{i}"
        ring_loft(rows,key,rings,caps=False)
        parts.append((key,LAYERS[i-1]+"-inner-boundary"))
    return parts

def cell_profile(r,a,layer,radius,shape):
    x=.042*r*(1+.015*cos(3*a))*sin(a)
    z=(RETINA_Z+30.*r*(1+.018*sin(2*a))*cos(a))*.001
    lower=retinal_boundary(layer,r,a)
    upper=retinal_boundary(layer+1,r,a)
    margin=.32 if layer==1 else .40
    return [[(x+radius*q*cos(t)*.001,(lower+margin+(upper-lower-2*margin)*s)*.001,
              z+radius*.87*q*sin(t)*.001) for t in (2*pi*i/14 for i in range(14))] for s,q in shape]

def neuroretinal_cells(rows):
    population=[
        ("foveolar-cone-segments",1,.095,12,.44,((0.,.44),(.18,.53),(.65,.86),(1.,1.))),
        ("parafoveal-cone-segments",1,.42,12,.52,((0.,.41),(.18,.52),(.65,.82),(1.,1.))),
        ("parafoveal-rod-segments",1,.57,28,.45,((0.,.78),(.18,.91),(.7,1.),(1.,.84))),
        ("parafoveal-bipolar-cell-witnesses",5,.62,15,.62,((0.,.42),(.22,.73),(.56,1.),(1.,.46))),
        ("parafoveal-ganglion-cell-witnesses",7,.66,16,.74,((0.,.46),(.27,.94),(.67,1.),(1.,.58))),
    ]
    out=[]
    for i,(label,layer,r,count,radius,shape) in enumerate(population):
        pieces=[]
        for k in range(count):
            name=f"retinal_cell_{i}_{k}"
            orientation=2*pi*(k+.38*i)/count
            ring_loft(rows,name,cell_profile(r,orientation,layer,radius,shape))
            pieces.append(name)
        out.append((atlas.combine(rows,f"retinal_population_{i}",pieces),label))
    return out

def bbb_interfaces(rows):
    # Distinct phase boundaries just outside the endothelial inner blood wall.
    # Native occupancy uses the continuous physical wall from 4.4 to 7.4 mm.
    ring_loft(rows,"endothelial_junction_boundary",capillary_rings(5.08,13.9),caps=False)
    ring_loft(rows,"capillary_basement_boundary",capillary_rings(5.8,13.6),caps=False)
    parts=[]
    x,y,z=CAPILLARY
    for k in range(7):
        azimuth=-1.4+.47*k
        name=f"astrocytic_terminal_{k}"
        rings=[]
        for phase,r in ((-.95,.38),(-.61,.65),(0.,1.),(.61,.67),(.93,.39)):
            station=4.15*(k-3)+1.65*phase
            f=station/17.
            ring=[]
            for a in (2*pi*i/18 for i in range(18)):
                angle=azimuth+.112*r*sin(a)
                radial=6.57+.20*r*cos(a)
                dx=radial*(1.+.045*cos(3*angle+f))*cos(angle)
                dz=radial*.89*(1.+.065*cos(2*angle))*sin(angle)
                ring.append(((x+.8*sin(f)+dx)*.001,(y+station)*.001,(z-.45*sin(f)+dz)*.001))
            rings.append(ring)
        ring_loft(rows,name,rings)
        parts.append(name)
    return atlas.combine(rows,"astrocytic_endfoot_registrations",parts)

def indexed_primary(rows):
    colours=((.56,.22,.24,1.),(.69,.37,.58,1.),(.83,.68,.84,1.),(.46,.30,.62,1.),
             (.67,.41,.68,1.),(.45,.23,.54,1.),(.66,.49,.76,1.),(.79,.54,.70,1.),(.71,.59,.84,1.))
    pieces=[("retina","intact-retinal-matrix",(.73,.47,.63,1.)),
        ("cochlea_boundary","cochlear-wall",(.72,.63,.44,1.)),
        *((k+"_inward",k+"-luminal-interface",(.67,.82,.88,1.)) for k in CAVITY_PROFILES if k!="media"),
        ("basilar_surface","basilar-membrane",(.83,.72,.56,1.)),
        ("reissner_surface","reissner-membrane",(.76,.80,.94,1.)),
        ("stria_surface","stria-vascularis",(.75,.31,.37,1.)),
        ("inner_hair_cell_row.mesh","inner-hair-cell-row",(.90,.52,.27,1.)),
        *((f"outer_hair_cell_row_{k}.mesh",f"outer-hair-cell-row-{k}",(.92,.57+.08*k,.40,1.)) for k in range(1,4)),
        ("tectorial_membrane","tectorial-membrane",(.86,.76,.38,1.)),
        ("axon","myelinated-axon-with-node",(.59,.65,.77,1.)),
        ("anter_empty","first-internodal-cleft-wall",(.85,.74,.45,1.)),
        ("poster_empty","second-internodal-cleft-wall",(.85,.74,.45,1.)),
        ("endothelium_outer","brain-capillary-wall",(.62,.30,.37,1.)),
        ("blood_inward","endothelial-blood-interface",(.72,.22,.29,1.))]
    pieces.extend((name,iri,colour) for (name,iri),colour in zip(laminar_sheets(rows),colours))
    cell_colours=((.85,.65,.38,1.),(.90,.73,.50,1.),(.74,.65,.43,1.),(.60,.75,.88,1.),(.74,.61,.84,1.))
    pieces.extend((name,iri,c) for (name,iri),c in zip(neuroretinal_cells(rows),cell_colours))
    astro=bbb_interfaces(rows)
    pieces.extend([("endothelial_junction_boundary","endothelial-tight-junction-comparator",(.75,.25,.27,1.)),
                   ("capillary_basement_boundary","capillary-basement-membrane",(.85,.58,.49,1.)),
                   (astro,"astrocytic-endfeet",(.61,.67,.84,1.))])
    data=",".join("{key:"+atlas.sq(name)+",mesh:"+name+",semantic_id:"+atlas.sq(ROOT_IRI+iri)+
                  ",color:"+atlas.vibe_data(colour)+',shading:"smooth"}' for name,iri,colour in pieces)
    rows.append(atlas.invoke("native_layers","manifold.sweep_assembly_profile",
        '{title:"Apposed retinal phase boundaries and independent cochlear and CNS charts",parts:['+data+']}'))

def cochlear_boundary_materials(rows):
    y=(0.,1.,0.)
    x=(1.,0.,0.)
    def trim(name,source,at,normal,positive):
        rows.append(atlas.invoke(name,"manifold.bisect_plane",
            "{mesh:"+source+",plane_origin:"+atlas.vibe_data(at)+",plane_normal:"+atlas.vibe_data(normal)+
            ",fill_cap:false,clear_outer:"+str(not positive).lower()+",clear_inner:"+str(positive).lower()+"}"))
    trim("basilar_surface","media_inward",(0.,.0024,0.),y,False)
    trim("superior_media","media_inward",(0.,.0024,0.),y,True)
    trim("reissner_surface","superior_media",(.0618,0.,0.),x,False)
    trim("stria_surface","superior_media",(.0618,0.,0.),x,True)

CAVITY_PROFILES={"media":(media,11.),"vestibuli":(upper_scala,11.2),
                 "tympani":(lower_scala,11.2),"tunnel":(corti_tunnel,10.5)}

def cochlea_rows(rows,keys):
    ring_loft(rows,"cochlea_boundary",cochlear_rings(outer,15.),reverse=True)
    parts=["cochlea_boundary"]
    for key in keys:
        profile,depth=CAVITY_PROFILES[key]
        ring_loft(rows,key+"_inward",cochlear_rings(profile,depth),reverse=True,inward=True)
        parts.append(key+"_inward")
    if "media" in keys:
        parts.extend(cochlear_epithelium(rows))
    return atlas.combine(rows,"cochlea",parts)

def rig_entries():
    entries=[(ASSET,None,[0.,0.,0.,0.]),
        (ROOT_IRI+"retinal-display-chart",0,[0.,0.,0.,0.]),(ROOT_IRI+"cochlear-display-chart",0,[0.,0.,0.,0.]),
        (ROOT_IRI+"neurovascular-display-chart",0,[0.,0.,0.,0.]),
        (ROOT_IRI+"basilar-membrane",2,[.075,.052,-.020,.020]),
        (ROOT_IRI+"tectorial-membrane",4,[.038,.023,-.012,.012]),
        (CAVITIES[0],2,[0.,0.,0.,0.]),(CAVITIES[1],2,[0.,0.,0.,0.]),(CAVITIES[2],0,[0.,0.,0.,0.])]
    parents=(6,7,2,7,8,8,1,3)
    for parent,key in zip(parents,LUMEN):
        if key!="intact" and LUMEN[key] not in CAVITIES:
            entries.append((LUMEN[key],parent,[0.,0.,0.,0.]))
    entries.extend(((ROOT_IRI+"scala-tympani-perilymph",7,[0.,0.,0.,0.]),
                    (ROOT_IRI+"periaxonal-internodal-extracellular-cleft",8,[0.,0.,0.,0.])))
    return [dict(iri=iri,swing_twist_rad=v,**({} if p is None else {"parent":p})) for iri,p,v in entries]

def groups(rows,which):
    if which in ("primary","gross"):
        retina=retinal_rows(rows)
        cochlea=cochlea_rows(rows,CAVITY_PROFILES)
        neuron=nerve_render(rows)
        ring_loft(rows,"endothelium_outer",capillary_rings(7.4))
        ring_loft(rows,"blood_inward",capillary_rings(4.4,14.5),inward=True)
        return atlas.combine(rows,"specimens",[retina,cochlea,neuron,"endothelium_outer","blood_inward"])
    if which in CAVITY_PROFILES:
        operand=cochlea_rows(rows,[which])
        if which!="tunnel":
            return operand
        # The crop planes stay outside the exact inward tunnel boundary.
        # All retained lumen surfaces are unchanged and the new faces close tissue only.
        for n,(at,normal) in enumerate((((.035,0.,0.),(-1.,0.,0.)),((.057,0.,0.),(1.,0.,0.)),
                                       ((0.,-.012,0.),(0.,-1.,0.)),((0.,.003,0.),(0.,1.,0.)))):
            name=f"registered_tunnel_window_{n}"
            rows.append(atlas.invoke(name,"manifold.bisect_plane",
                "{mesh:"+operand+",plane_origin:"+atlas.vibe_data(at)+",plane_normal:"+atlas.vibe_data(normal)+
                ",clear_outer:true,clear_inner:false,fill_cap:true}"))
            operand=name
        return operand
    if which in ("intact","dissection"):
        return retinal_rows(rows,intact=which=="intact")
    if which=="periaxonal":
        return nerve_render(rows,"anterior")
    if which=="capillary":
        ring_loft(rows,"endothelium_outer",capillary_rings(7.4))
        ring_loft(rows,"blood_inward",capillary_rings(4.4,14.5),inward=True)
        return atlas.combine(rows,"bbb",["endothelium_outer","blood_inward"])
    raise ValueError(which)

def paths(which):
    name=SLUG if which=="primary" else which+"-section-source"
    suffix="-"+DETAIL if which=="primary" else "-registered-window" if which=="tunnel" else "-typed" if which in TYPED else ""
    p=HERE/("native-"+which+REVISION+suffix)/"export"
    return p/(name+".10d"),p/((SLUG if which=="primary" else which)+".sdfb")

def stage(which):
    rows=atlas.HEADER.copy()
    mesh=groups(rows,which)
    if which=="gross":
        rows.append(atlas.invoke("gross_asset","manifold.compile_10d",'{mesh:'+mesh+',entity_iri:'+atlas.sq(ASSET)+'}'))
        files={"native-gross.10d":"gross_asset"}
    elif which=="primary":
        cochlear_boundary_materials(rows)
        indexed_primary(rows)
        rows.append(atlas.invoke("primary","manifold.seal_sdf_brick_10d",
            '{mesh:'+mesh+',base_10d:native_layers.container_10d,wall_iri:'+atlas.sq(WALL)+
            ',lumen_iri:'+atlas.sq(NEUTRAL)+',resolution:56,padding:0.003,narrow_band_voxels:4.0}'))
        rows.append(atlas.invoke("rigged","kinetics.compile_skl2_rig","{source:primary.asset,joints:"+atlas.vibe_data(rig_entries())+"}"))
        files={SLUG+".10d":"rigged.container_10d",SLUG+".sdfb":"primary.field"}
    else:
        refine={
            "media":[[.025,-.004,-.003],[.073,.019,.003]],
            "tympani":[[.020,-.027,-.004],[.071,-.004,.004]],
            "vestibuli":[[.020,.010,-.004],[.072,.024,.004]],
            "tunnel":[[.039,-.008,-.003],[.054,-.0002,.003]],
            "dissection":[[-.004,-.017,-.084],[.004,-.005,-.022]],
            "intact":[[-.004,-.018,-.086],[.004,-.004,-.022]],
        }.get(which)
        files=atlas.seal_mesh(rows,mesh,which,LUMEN[which],48,refine=refine,entity=ROOT_IRI+which+"-section-source")
    suffix="-"+DETAIL if which=="primary" else "-registered-window" if which=="tunnel" else "-typed" if which in TYPED else ""
    return atlas.execute_vibe(HERE/("native-"+which+REVISION+suffix),atlas.source(rows,files),which+".hmc")

def cut(primary,name="native-cuts"):
    selectors=[*(("controls",k,primary,v) for k,v in EXACT.items()),
               *(("sections",PICK_NAMES[k],paths(k)[0],v) for k,v in PLANES.items())]
    rows=atlas.HEADER.copy()
    outputs={}
    sources={}
    for i,(prefix,title,path,abcd) in enumerate(selectors):
        alias=sources.setdefault(path,"registered-"+str(len(sources))+".10d")
        cut_api.cut(rows,"cut_"+str(i),atlas.sq(alias),abcd)
        outputs[prefix+"/"+title+".json"]="cut_"+str(i)+".descriptor"
    bank=[(alias,"10d",p) for p,alias in sources.items()]
    return atlas.execute_vibe(HERE/name,atlas.source(rows,outputs,[(k,t) for k,t,p in bank]),"cuts.hmc",bank)

if __name__=="__main__":
    names=sys.argv[1:] or ["gross","primary",*LUMEN]
    with ThreadPoolExecutor(max_workers=4) as pool:
        for result in pool.map(stage,names):
            print(result,flush=True)
