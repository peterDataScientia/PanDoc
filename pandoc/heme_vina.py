"""Rigid heme-b retention for standard Vina scoring (not AD4/RESP)."""
import math
import json
from pathlib import Path
from . import core, heme_prep

# HEM (heme b): porphyrin aromatic carbons, nonaccepting Fe-bound nitrogens,
# deprotonated propionate oxygens, and nonaromatic substituents.
RING = set("CHA CHB CHC CHD".split()) | {f"C{i}{r}" for i in range(1,5) for r in "ABCD"}
SIDE = set("CMA CAA CBA CGA CMB CAB CBB CMC CAC CBC CMD CAD CBD CGD".split())
TYPES = {**dict.fromkeys(RING, "A"), **dict.fromkeys(SIDE, "C"),
         **dict.fromkeys(("NA","NB","NC","ND"), "N"),
         **dict.fromkeys(("O1A","O2A","O1D","O2D"), "OA"), "FE":"Fe"}

def sites(pdb, selector="auto"):
    atoms = core.atoms(pdb)
    if any(a["res"] not in core.STANDARD and a["res"] != "HEM" for a in atoms):
        raise ValueError("Rigid HEM route supports protein plus HEM only")
    groups = {}
    for a in atoms:
        if a["res"] == "HEM" and a["element"] not in ("H","D"):
            groups.setdefault(core.key(a), []).append(a)
    if not groups:
        raise ValueError("No HEM found")
    result = []
    for ident, aa in groups.items():
        names = {a["name"]:a for a in aa}
        if len(aa) != len(TYPES) or set(names) != set(TYPES):
            raise ValueError(f"{ident}: incomplete or duplicate HEM heavy atoms")
        for name, a in names.items():
            if a["element"] != ("FE" if name=="FE" else name[0]):
                raise ValueError(f"{ident}: wrong element for {name}")
        if any(a["icode"] for a in aa):
            raise ValueError("HEM insertion codes unsupported by rigid output validation")
        fe = names["FE"]["xyz"]
        if any(not 1.7 <= math.dist(fe,names[n]["xyz"]) <= 2.4 for n in ("NA","NB","NC","ND")):
            raise ValueError(f"{ident}: invalid porphyrin Fe-N distances")
        candidates = []
        for a in atoms:
            if (a["res"], a["name"]) not in {("HIS","ND1"),("HIS","NE2"),("CYS","SG")}:
                continue
            d = math.dist(fe,a["xyz"])
            if 1.7 <= d <= 2.8:
                candidates.append((a,d))
        if len(candidates)!=1:
            raise ValueError(f"{ident}: expected one proximal HIS/CYS donor, found {len(candidates)}; unsupported axial chemistry")
        a,d = candidates[0]
        if a["icode"]:
            raise ValueError("Proximal donor insertion codes unsupported")
        residue = heme_prep._atom_id(a)
        if selector != "auto" and selector != residue:
            raise ValueError(f"{ident}: geometry identifies {residue}, not {selector}")
        result.append(dict(heme=ident, residue=residue, donor=a["name"],
                           template={"NE2":"HID","ND1":"HIE","SG":"CYX-"}[a["name"]],
                           distance_A=round(d,3)))
    return result

def prepare(pdb, directory, templates, reviewed_sites):
    directory = Path(directory)
    if sites(pdb) != reviewed_sites:
        raise ValueError("Heme geometry differs from reviewed sites")
    protein = heme_prep._protein_without_component(pdb,"HEM")
    for s in reviewed_sites:
        templates = heme_prep._set_assignment(templates,s["residue"],s["template"])
    path = core.prepare_receptor(protein,directory/"protein_meeko",template_assignments=templates)
    prepared = (directory/"protein_meeko"/"receptor_prepared.pdb").read_text()
    pa = core.atoms(prepared)
    for s in reviewed_sites:
        aa = [a for a in pa if heme_prep._atom_id(a)==s["residue"]]
        donor = next(a for a in aa if a["name"]==s["donor"])
        if any(math.dist(donor["xyz"],a["xyz"])<1.55 for a in aa if a["element"] in ("H","D")):
            raise ValueError("Proximal donor incorrectly protonated")
        if s["donor"] != "SG":
            other = next(a for a in aa if a["name"]==("ND1" if s["donor"]=="NE2" else "NE2"))
            if not any(math.dist(other["xyz"],a["xyz"])<1.3 for a in aa if a["element"] in ("H","D")):
                raise ValueError("Expected neutral histidine tautomer missing hydrogen")
    lines = [l for l in path.read_text().splitlines() if l.strip() not in ("END","TER")]
    serial = max(int(l[6:11]) for l in lines if l.startswith(("ATOM","HETATM")))
    for a in core.atoms(pdb):
        if a["res"]!="HEM" or a["element"] in ("H","D"):
            continue
        serial += 1
        if serial > 99999:
            raise ValueError("PDBQT serial overflow")
        lines.append(f"{a['line'][:6]}{serial:5d}{a['line'][11:66]:55s}    {0.0:6.3f} {TYPES[a['name']]:>2s}")
    out = directory/"receptor.pdbqt"
    out.write_text("\n".join(lines)+"\n")
    rows = heme_prep._pdbqt_atom_records(out)
    heme_prep.validate_pdbqt_heavy_atoms(prepared, out)
    for a in core.atoms(pdb):
        if a["res"]!="HEM" or a["element"] in ("H","D"):
            continue
        match = [r for r in rows if (r["res"],r["chain"],r["number"],r["name"])==("HEM",a["chain"],a["number"],a["name"])]
        if len(match)!=1 or math.dist(match[0]["xyz"],a["xyz"])>0.002 or match[0]["atype"]!=TYPES[a["name"]]:
            raise ValueError("HEM PDBQT retention check failed")
    # Windows and newer Python releases use the packaged Vina executable.
    # The structural/type audit above is always mandatory.
    try:
        from vina import Vina
    except ImportError:
        parser_check = "deferred to native Vina docking executable"
    else:
        Vina(sf_name="vina",verbosity=0).set_receptor(str(out))
        parser_check = "passed Python Vina receptor parser"
    (directory/"heme_audit.json").write_text(json.dumps(dict(sites=reviewed_sites,
        model="rigid heme b, deprotonated propionates, standard Vina only",
        vina_parser_check=parser_check,
        charges="HEM charge placeholders zero; not applicable to AD4 or electrostatic scoring",
        limitation="No explicit Fe coordination potential or redox-state model; redocking required",
        heme_heavy_atoms=len(reviewed_sites)*len(TYPES)),indent=2))
    return out
