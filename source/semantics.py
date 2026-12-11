# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Local reproduction of Wave 59 golden B semantic sealing in the Wave 80 production schema."""
import json,sys
from pathlib import Path
from geometry import HERE,PROD,WORK,ROOT_IRI,SLUG,ASSET,atlas,paths,CAVITIES,LAYERS,LUMEN,rig_entries

ANATOMY=WORK.parents[1]
sys.path[:0]=[str(WORK/"production-wave-78-dispatch"),
              str(ANATOMY/"master/production/medical-atlas")]
from index_field_author import add_index_dictionary
from release_indexes import native_components
from stage_wave78 import filesystem_path
from q42_sparql import run_sparql

NS="https://schema.qualiadb.org/medical-atlas#"
DCT="http://purl.org/dc/terms/"
TYPE="http://www.w3.org/1999/02/22-rdf-syntax-ns#type"
LABEL="http://www.w3.org/2000/01/rdf-schema#label"
FMA="http://purl.org/sig/ont/fma/fma"
OBO="http://purl.obolibrary.org/obo/"
FMA_FILE=Path("C:/github/ontology/biomedical/FMA/fma.q42")
UBERON_FILE=Path("C:/github/ontology/biomedical/uberon/uberon.q42")
RUN=HERE/"canonical-apposed"
FINAL=HERE/"native-typed-apposed"/(SLUG+".10d")
SCOPE="Three physically separate teaching preparations demonstrate parafoveal lamination and foveolar displacement, the cochlear organ of Corti and three scalae, and a myelinated node with a separately registered brain-capillary barrier chart."
OPEN=[
 "These native sections use enlarged, independent display charts with different biological scale factors. Histological proportions, individual cell counts and clinical site registration remain open.",
 "The cochlear tunnel contains modeled cortilymph. Scala vestibuli and scala tympani contain modeled perilymph. Scala media contains modeled endolymph. Finite local field checks do not adjudicate longitudinal or helicotrema communications.",
 "The periaxonal field is distinct from the apposed retinal photoreceptor matrix and the blood lumen. The retinal teaching separation is a same-coordinate subtraction in occupied tissue, not an in-vivo open space.",
 "Joint ranges exercise a relative basilar and tectorial kinematic demonstration. Human acoustic response, transport across the blood-brain barrier and physiological flow remain open.",
]
REFERENCES=[
 ("retinal-display-chart",FMA+"58301","Retina"),("retinal-display-chart",OBO+"UBERON_0000966","retina"),
 ("foveola",FMA+"58658","Fovea centralis"),("foveola",OBO+"UBERON_0001786","fovea centralis"),
 ("retinal-pigment-epithelium",FMA+"58627","Pigmented layer of retina"),
 ("retinal-pigment-epithelium",OBO+"UBERON_0001782","pigmented layer of retina"),
 ("photoreceptor-segments",FMA+"58680","Photoreceptor layer of retina"),
 ("photoreceptor-segments",OBO+"UBERON_0001787","photoreceptor layer of retina"),
 ("cochlear-display-chart",OBO+"UBERON_0001844","cochlea"),
 ("cochlear-scala-media-endolymphatic-duct-lumen",OBO+"UBERON_0002295","scala media"),
 ("scala-tympani-perilymph",OBO+"UBERON_0001864","scala tympani"),
 ("scala-vestibuli-perilymph",OBO+"UBERON_0001863","scala vestibuli"),
 ("brain-capillary-wall",OBO+"UBERON_0000120","blood brain barrier"),
 ("myelinated-axon-with-node",FMA+"67368","Node of Ranvier"),
]
PROVENANCE=(
 ("https://pmc.ncbi.nlm.nih.gov/articles/3509500/","Hendrickson et al. Human foveal histology across development and maturation"),
 ("https://pmc.ncbi.nlm.nih.gov/articles/PMC6191620/","Human cochlear cell positions demonstrated by synchrotron phase contrast imaging"),
 ("https://pmc.ncbi.nlm.nih.gov/articles/PMC9820872/","Human cochlear hook region visualized by OCT and histological section"),
 ("https://pubmed.ncbi.nlm.nih.gov/6534973/","Comparative ultrastructural study of nodal and internodal permeability"),
)

def digest_graph():
    coded=set()
    typed=set()
    def edge(s,p,o):
        typed.add((s,p,o))
        coded.add((f"<{s}>",f"<{p}>",f"<{o}>"))
    def lit(s,p,o):
        coded.add((f"<{s}>",f"<{p}>",json.dumps(o,ensure_ascii=False)))
    def link(s,p,o):
        edge(s,NS+p,o)
    def attr(s,p,o):
        lit(s,NS+p,o)
    edge(ASSET,TYPE,NS+"NeurosensoryMicroAtlas")
    edge(ASSET,DCT+"license",atlas.RIGHTS["licenseUrl"])
    lit(ASSET,DCT+"creator","Timothy Charles Holborn")
    lit(ASSET,DCT+"rights",atlas.RIGHTS["copyright"])
    attr(ASSET,"scope",SCOPE)
    for text in OPEN:
        attr(ASSET,"openScope",text)
    for title in ("retinal-display-chart","cochlear-display-chart","neurovascular-display-chart"):
        link(ASSET,"hasDisplaySpecimen",ROOT_IRI+title)
    for name in CAVITIES:
        link(ASSET,"registeredCavity",name)
        edge(name,TYPE,NS+"SectionTargetGroup")
    areas={"media":(CAVITIES[0],"endolymphatic-fluid","cochlear-display-chart"),
        "tympani":(ROOT_IRI+"scala-tympani-perilymph","perilymphatic-fluid","cochlear-display-chart"),
        "vestibuli":(LUMEN["vestibuli"],"perilymphatic-fluid","cochlear-display-chart"),
        "tunnel":(LUMEN["tunnel"],"cortilymph-distinct-teaching-compartment","cochlear-display-chart"),
        "periaxonal":(ROOT_IRI+"periaxonal-internodal-extracellular-cleft","extracellular-periaxonal-cleft","neurovascular-display-chart"),
        "capillary":(LUMEN["capillary"],"blood","neurovascular-display-chart"),
        "dissection":(LUMEN["dissection"],"artificial-teaching-excision-from-occupied-matrix","retinal-display-chart"),
        "intact":(ROOT_IRI+"apposed-retinal-matrix","occupied-extracellular-matrix","retinal-display-chart")}
    for key,(node,medium,specimen) in areas.items():
        link(node,"registeredWithin",ROOT_IRI+specimen)
        edge(node,TYPE,NS+"NativeHistologicalRegion")
        attr(node,"compartmentOccupancy",medium)
        local,field=paths(key)
        attr(node,"registeredNativeLeafSha256",atlas.sha(local))
        attr(node,"registeredSignedFieldSha256",atlas.sha(field))
        if LUMEN[key] in CAVITIES:
            link(node,"nativeSelectedPickIri",LUMEN[key])
    for k in ("tympani","tunnel"):
        link(CAVITIES[1],"hasSeparatePhysicalSubregion",areas[k][0])
    for k in ("periaxonal","intact","dissection"):
        link(CAVITIES[2],"hasSeparatePhysicalSubregion",areas[k][0])
    for key in ("basilar-membrane","tectorial-membrane","reissner-membrane","stria-vascularis",
                "inner-hair-cell-row","outer-hair-cell-row-1","outer-hair-cell-row-2","outer-hair-cell-row-3"):
        link(ROOT_IRI+key,"registeredWithin",ROOT_IRI+"cochlear-display-chart")
    for key in ("brain-capillary-wall","brain-capillary-endothelium","endothelial-tight-junction-comparator",
                "capillary-basement-membrane","astrocytic-endfeet","myelinated-axon-with-node"):
        link(ROOT_IRI+key,"registeredWithin",ROOT_IRI+"neurovascular-display-chart")
    for n,key in enumerate(LAYERS):
        leaf=ROOT_IRI+key
        link(ROOT_IRI+"retinal-display-chart","hasRadialPhase",leaf)
        attr(leaf,"ordinalOuterToInner",str(n))
        if n<9:
            link(leaf,"boundedByNativeMaterialInterface",ROOT_IRI+key+"-inner-boundary")
        if 5<=n<=8:
            attr(leaf,"centralOccupancy","displaced-from-foveola")
    attr(ROOT_IRI+"foveola","photoreceptorPattern","central-cones-and-no-rods")
    link(ROOT_IRI+"foveola","sourceStructure",ROOT_IRI+"retinal-display-chart")
    for j,row in enumerate(rig_entries()):
        attr(row["iri"],"skl2Slot",str(j))
    refs=[]
    for key,term,label in REFERENCES:
        f=FMA_FILE if term.startswith(FMA) else UBERON_FILE
        q=f"SELECT ?label WHERE {{ <{term}> <{LABEL}> ?label }}"
        reported=[r["?label"] for r in run_sparql(f,q,10)["bindings"]]
        if not any(x.casefold().removesuffix("@en")==label.casefold() for x in reported):
            raise ValueError(f"Unverified label {key}: {reported}")
        node=ROOT_IRI+key
        relation=NS+"anatomicalReference"
        edge(node,relation,term)
        refs.append(dict(subject=node,predicate=relation,object=term,label=label,readback=reported,vault=atlas.pin(f),query=q))
    for uri,title in PROVENANCE:
        edge(ASSET,DCT+"source",uri)
        lit(uri,LABEL,title)
    n3=atlas.NOTICE+"\n".join(" ".join(row)+" ." for row in sorted(coded))+"\n"
    return n3,typed,refs

def install():
    RUN.mkdir(exist_ok=True)
    FINAL.parent.mkdir(exist_ok=True)
    source,facts,refs=digest_graph()
    atlas.write_doc(RUN,"element.n3",source)
    atlas.save(RUN/"ontology-exact-label-readback.json",dict(edges=refs))
    for stem in ("element",SLUG):
        vault=RUN/(stem+".q42")
        if not vault.exists():
            atlas.native(["compile","--source",RUN/"element.n3","--out",vault,"--format","n3"],RUN/(stem+"-compile.log"))
    complete={}
    for stem in ("element",SLUG):
        vault=RUN/(stem+".q42")
        expected={p:{(s,o) for s,q,o in facts if p==q} for _,p,_ in facts if p!=DCT+"license"}
        for p,target in expected.items():
            actual={(r["?s"],r["?o"]) for r in run_sparql(vault,f"SELECT ?s ?o WHERE {{ ?s <{p}> ?o }}",2048)["bindings"]}
            if target!=actual:
                raise ValueError(f"Native graph mismatch for {p}: {len(actual)} / {len(target)}")
        for key,node in LUMEN.items():
            if key=="intact":
                node=ROOT_IRI+"apposed-retinal-matrix"
            elif key=="tympani":
                node=ROOT_IRI+"scala-tympani-perilymph"
            elif key=="periaxonal":
                node=ROOT_IRI+"periaxonal-internodal-extracellular-cleft"
            for role,name in enumerate(("registeredNativeLeafSha256","registeredSignedFieldSha256")):
                results=run_sparql(vault,f"SELECT ?v WHERE {{ <{node}> <{NS}{name}> ?v }}",8)["bindings"]
                if {r["?v"] for r in results}!={atlas.sha(paths(key)[role])}:
                    raise ValueError(f"Native exact local source binding not retained: {key}/{name}: {results}")
        complete[stem]=dict(vault=atlas.pin(vault),nativeIriEdgesVerified=sum(map(len,expected.values())),
                              exactBothNativeSourceDigestsPerRegion=2*len(LUMEN))
    raw=filesystem_path(paths("primary")[0])
    final=add_index_dictionary(raw.read_bytes(),ROOT_IRI+"neurosensory-native-anatomy",facts)
    destination=filesystem_path(FINAL)
    if not destination.exists():
        destination.write_bytes(final)
    if destination.read_bytes()!=final:
        raise ValueError("Native semantic seal changed")
    bulk,_=native_components(raw)
    primary,graphs=native_components(destination)
    if bulk!=primary or facts not in graphs or atlas.sha_mesh(raw)!=atlas.sha_mesh(destination):
        raise ValueError("Native CBLD rewrite changed physical sources")
    atlas.save(RUN/"semantic-native-parity.json",dict(vaults=complete,finalLeaf=atlas.pin(destination),
        exactCavityIris=CAVITIES,nativeEdges=len(facts),unchangedNativeComponents=primary))
    return FINAL

if __name__=="__main__":
    print(install())
