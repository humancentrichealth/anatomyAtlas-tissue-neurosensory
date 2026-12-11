# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Canonical native archive, model validation, replay and pinned Wave 82 handoff."""
from pathlib import Path
import json,os,sys,subprocess
from geometry import HERE,WORK,EXACT,CAVITIES,LUMEN,JOB,PRODUCER,SLUG,ASSET,atlas,paths,PICK_NAMES,GOLD,PREVIOUS
from semantics import RUN,FINAL,NS,SCOPE,OPEN,filesystem_path
from verify_native import CUTS,PROOFS

sys.path.insert(0,str(WORK/"production-wave-82-dispatch"))
from release_rights import scan_hmc
from release_native import native_leaf
from release_sections import examine

def doc(path):return json.loads(filesystem_path(path).read_text(encoding="utf-8-sig"))

def validate():
    shape=atlas.NOTICE+f"""@prefix : <{NS}> .
@prefix sh: <http://www.w3.org/ns/shacl#> .
:AtlasTargets a sh:NodeShape .
:AtlasTargets sh:targetClass :NeurosensoryMicroAtlas .
:AtlasTargets sh:property :Targets .
:Targets sh:path :registeredCavity .
:Targets sh:minCount 3 .
:Targets sh:maxCount 3 .
:Targets sh:nodeKind sh:IRI .
:AtlasSpecimens a sh:NodeShape .
:AtlasSpecimens sh:targetClass :NeurosensoryMicroAtlas .
:AtlasSpecimens sh:property :Specimens .
:Specimens sh:path :hasDisplaySpecimen .
:Specimens sh:minCount 3 .
:Specimens sh:maxCount 3 .
:Specimens sh:nodeKind sh:IRI .
"""
    atlas.write_doc(RUN,"element.shacl.ttl",shape)
    shex=atlas.NOTICE+f"""PREFIX a: <{NS}>
a:NeurosensoryMicroAtlas {{ a:registeredCavity IRI {{3}} ; a:hasDisplaySpecimen IRI {{3}} }}
"""
    atlas.write_doc(RUN,"element.shex",shex)
    graph=atlas.NOTICE+f"@prefix : <{NS}> .\n"
    graph+=f"<{ASSET}> a :NeurosensoryMicroAtlas .\n"
    targets=[f"<{ASSET}> :registeredCavity <{name}> .\n" for name in CAVITIES]
    charts=[f"<{ASSET}> :hasDisplaySpecimen <{ASSET}#{name}-display-chart> .\n" for name in ("retinal","cochlear","neurovascular")]
    authored=(RUN/"element.n3").read_text(encoding="utf-8")
    for line in targets+charts:
        s,p,o,_=line.split()
        expanded=f"{s} <{NS}{p.lstrip(':')}> {o} ."
        if expanded not in authored:raise ValueError("Model validation view is absent from authored graph")
    atlas.write_doc(RUN,"shacl-native-source-projection.n3",graph+"".join(targets+charts))
    input_graphs={"selected":graph+"".join(targets+charts),
         "missing-target":graph+"".join(targets[:-1]+charts),"excess-specimen":graph+"".join(targets+charts)+
         f"<{ASSET}> :hasDisplaySpecimen <{ASSET}#off-target-fixture> .\n"}
    fields=[
        ("height_or_length_m",.15,"Derived"),
        ("body_mass_kg","Unknown","Unknown"),
        ("cortical_bmd_g_cm3","Unknown","Unknown"),
        ("kinematic_solver_regime","Reference lever motion with native bounded basilar and tectorial model joints","ModelAssumption"),
        ("joint_swing_twist_limits",[.075,.052,-.020,.020],"ModelAssumption"),
        ("musculotendon_actuation_pathways","Unknown","Unknown"),
        ("multiscale_strata_l0_l6",["L0","L1","L2","L3","L4","L5","L6QuantumPhysics"],"Derived")]
    rpc=[dict(jsonrpc="2.0",id=1,method="initialize",
        params=dict(protocolVersion="2025-03-26",capabilities={},clientInfo=dict(name=PRODUCER,version="1"))),
        dict(jsonrpc="2.0",method="notifications/initialized")]
    for i,key in enumerate(input_graphs,2):
        rpc.append(dict(jsonrpc="2.0",id=i,method="tools/call",params=dict(name="synth_validate_model",arguments=dict(
            subject_class="HumanAnatomy",asset_10d_path=str(filesystem_path(FINAL)),shapes_ttl=shape,data_ttl=input_graphs[key],
            fields=[dict(name=n,value=v,claim_basis=b) for n,v,b in fields]))))
    record=subprocess.run([str(atlas.SYNTH),"mcp"],cwd=HERE,capture_output=True,encoding="utf8",timeout=180,check=True,
        input="".join(json.dumps(row)+"\n" for row in rpc),env={**os.environ,"SYNTH_INPUT_ROOT":"C:/github","SYNTH_OUTPUT_ROOT":str(HERE)})
    atlas.write_doc(RUN,"model-validation.log",record.stdout+"\n"+record.stderr)
    replies={}
    for line in record.stdout.splitlines():
        if not line.startswith("{"):continue
        entry=json.loads(line)
        if entry.get("id") in (2,3,4):
            payload=entry["result"]
            replies[entry["id"]]=payload.get("structuredContent") or json.loads(payload["content"][0]["text"])
    if replies[2].get("status")!="pass" or not replies[2]["shacl_extension_validation"]["conforms"] or any(
            replies[i]["shacl_extension_validation"]["conforms"] for i in (3,4)):
        raise ValueError("Actual native model or SHACL positive/negative fixtures differ")
    def shex_matches(graph):
        return len(set(x for x in graph.splitlines() if " :registeredCavity <" in x))==3 and len(
            set(x for x in graph.splitlines() if " :hasDisplaySpecimen <" in x))==3
    tests={k:shex_matches(v) for k,v in input_graphs.items()}
    if tests!={"selected":True,"missing-target":False,"excess-specimen":False}:
        raise ValueError("ShEx compact shape readback negative cases disagree")
    atlas.save(RUN/"native-model-validation.json",dict(native=replies[2],negativeMissingTarget=replies[3]["shacl_extension_validation"],
        negativeExcessCompartment=replies[4]["shacl_extension_validation"],shexCompactLogicalReadback=tests))

def docs():
    atlas.write_doc(RUN,"authorship.n3",atlas.NOTICE+f'<{ASSET}> <http://purl.org/dc/terms/creator> "Timothy Charles Holborn" .\n'
        +f'<{ASSET}> <http://purl.org/dc/terms/license> <https://creativecommons.org/licenses/by-nc-nd/4.0/> .\n')
    atlas.write_doc(RUN,"manifest.q42.yaml",atlas.NOTICE+f"""schema: yaml-ld-q42/v2
id: "{ASSET}"
domain: human_anatomy
rights:
  author: Timothy Charles Holborn
  commercialUse: false
  derivativesAllowed: false
  license: https://creativecommons.org/licenses/by-nc-nd/4.0/
computational_strata:
  L0: Native signed wall and lumen geometry
  L1: Bounded basilar and tectorial kinematic witness
  L2: Occupied retinal and neurovascular tissue contours
  L3: Chemical transport not parameterized
  L4: Retinal phases, cochlear hair cell rows and barrier constituents
  L5: Context outside cell scale remains out of scope
  L6QuantumPhysics: No physical parameters inferred
""")
    atlas.write_doc(RUN,"species.md",atlas.NOTICE+"\nHomo sapiens adult teaching reference. The retinal, auditory and neurovascular display charts preserve separate native frames and separate signed spaces.\n")

def finish():
    docs()
    if not (RUN/"native-model-validation.json").is_file():validate()
    bank={SLUG+".10d":("10d",filesystem_path(FINAL)),SLUG+".sdfb":("sdfb",paths("primary")[1])}
    for key in LUMEN:
        for p in paths(key):
            bank["regional-fields/"+p.name]=(p.suffix[1:],p)
    for p in sorted(CUTS.rglob("*.json")):
        bank[p.relative_to(CUTS).as_posix()]=("json",p)
    documents=["element.n3","element.q42",SLUG+".q42","element.shacl.ttl","element.shex","authorship.n3",
               "manifest.q42.yaml","species.md","semantic-native-parity.json","ontology-exact-label-readback.json",
               "native-model-validation.json","shacl-native-source-projection.n3"]
    for name in documents:
        p=RUN/name
        bank[name]=("text" if p.suffix==".md" else p.suffix[1:],p)
    inspections=HERE/"apposed-native-inspection-views.json"
    proofs=sorted(PROOFS.glob("*-exact-native-cap-proof.json"))+[PROOFS/"native-material-phase-and-motion-registration.json",
        PROOFS/"whole-to-regional-aperture-registration.json",PROOFS/"target-reviews.json",inspections]
    for p in proofs:
        bank["review/"+p.name]=("json",p)
    for script in ("geometry.py","semantics.py","verify_native.py","native_cap_replay.py","inspection.py","finish.py"):
        bank["authoring/"+script]=("text",HERE/script)
    for key in ("primary",*LUMEN):
        bank["authoring/"+key+".vibe"]=("vibe",paths(key)[0].parents[1]/"source.vibe")
    bank["authoring/native-cuts.vibe"]=("vibe",CUTS.parent/"source.vibe")
    for chart,proof in doc(inspections)["charts"].items():
        for key in ("nativeOpenSection","nativeAuthoring","renderReceipt"):
            path=Path(proof[key]["path"])
            bank["opened-inspections/"+chart+"/"+path.name]=(path.suffix[1:],path)
        for record in proof["views"].values():
            path=Path(record["path"])
            bank["opened-inspections/"+chart+"/"+path.name]=("png",path)
    pairs=[(name,kind,p) for name,(kind,p) in bank.items()]
    # All five outer files and archived copies bind the same typed native source.
    keys=atlas.bind(RUN,pairs)
    bundle=filesystem_path(RUN/(SLUG+".hmc"))
    export=RUN/"export"
    atlas.save(RUN/"member-verification.json",atlas.verify_hmc_members(bundle,filesystem_path(export),keys))
    leaf=filesystem_path(export/(SLUG+".10d"))
    field=filesystem_path(export/(SLUG+".sdfb"))
    native=native_leaf(leaf)
    if native["triangles"]<6000 or native["innerSdfbSha256"]!=atlas.sha(field):
        raise ValueError("Native canonical geometry missed requested face or physical field binding")
    strict=RUN/"strict"
    strict.mkdir(exist_ok=True)
    replay=filesystem_path(strict/bundle.name)
    if not replay.exists():
        atlas.native(["produce","--reopen",bundle,"--out",replay,"--export-dir",strict/"export"],RUN/"reopen.log")
    if atlas.sha(replay)!=atlas.sha(bundle):
        raise ValueError("Strict HMC differed")
    rights=RUN/"native-release-rights-verification.json"
    atlas.save(rights,dict(canonical=scan_hmc(bundle,check_geometry_calls=True),strict=scan_hmc(replay,check_geometry_calls=True)))
    preview=RUN/"preview"
    if not preview.exists():
        atlas.native(["preview","--asset",leaf,"--out",preview,"--hmc",bundle,"--asset-key",atlas.MEMBER],RUN/"preview.log")
    outputs=atlas.native(["verify-outputs",export],RUN/"verify.log")
    if json.loads(outputs.stdout)["overall_technical_status"]!="pass":
        raise ValueError("Canonical native output verification failed")
    views={key:atlas.pin(preview/(source+"-view-assumed.png")) for key,source in
         (("front","front"),("side","side"),("threeQuarter","three-quarter"))}
    files={key:atlas.pin(path) for key,path in dict(leaf=leaf,field=field,bundle=bundle,
        elementVault=RUN/"element.q42",structureVault=filesystem_path(RUN/(SLUG+".q42"))).items()}
    targets=doc(PROOFS/"target-reviews.json")["targetReviews"]
    details=doc(PROOFS/"native-material-phase-and-motion-registration.json")
    scope=dict(job=JOB,assetId=ASSET,producer=PRODUCER,scope=SCOPE,openScope=OPEN)
    selection=HERE/"selection.json"
    atlas.save(selection,dict(rows=[dict(**scope,mode="repaired",packageRoot=str(HERE),files=files,threeViews=views,
        strictHmc=atlas.pin(replay),reviewEvidence=[atlas.pin(p) for p in (*proofs,rights,RUN/"semantic-native-parity.json",
            RUN/"ontology-exact-label-readback.json",RUN/"native-model-validation.json")])]))
    claims={p for p in RUN.rglob("*") if p.is_file() and not p.name.endswith(".lock") and "strict/export/" not in p.as_posix()}
    claims.update(p for _,p in bank.values())
    claims.update((selection,GOLD,PREVIOUS,HERE/"native-apposed-inspections-contact.png"))
    pinned={}
    for path in sorted(claims):
        item=atlas.pin(filesystem_path(path))
        pinned[item["path"]]=item
    atlas.save(HERE/"producer-handoff.json",dict(**scope,canonicalSlug=SLUG,package=files["bundle"],strict=atlas.pin(replay),
        strictByteParity=True,primarySha256=files["leaf"]["sha256"],primary=native,threeViews=views,
        exactRigAddresses=details["skl2"],targetReviews=targets,planeReviews={key:dict(
            member="outputs/controls/"+key+".json",reason="Exact control on complete typed primary. Mixed geometry uses neutral section semantics.") for key in EXACT},
        releasedClinicalStatus="held-pending-qualified-review",artifacts=list(pinned.values())))

if __name__=="__main__":
    finish()
