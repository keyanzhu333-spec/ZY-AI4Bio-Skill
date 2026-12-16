import csv
import io
import json
import math
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

def collect(cfg, out, get, put, table):
    root, targets = out / "01_compounds", out / "02_drug_targets"
    pc = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid"
    ch = "https://www.ebi.ac.uk/chembl/api/data"
    compounds, activities, raw, adme = [], [], [], {}
    props = ["MW", "TPSA", "BBB permeant", "GI absorption", "Lipinski #violations", "PAINS #alerts"]
    fields = ["compound", "role", "cid", "name", "pubchem_smiles", "pubchem_inchikey",
              "parent_smiles", "inchikey", "sdf_inchikey", "connectivity_match",
              "stereo_difference", "valid_3d", "sdf", "adme_status"] + props
    af = ["compound", "accession", "activity_id", "eligible", "reason", "molecule_chembl_id",
          "target_chembl_id", "target_name", "assay_chembl_id", "assay_type", "experiment",
          "standard_type", "standard_relation", "standard_value", "standard_units",
          "data_validity_comment", "activity_comment", "potential_duplicate", "document_chembl_id"]
    def read(path):
        return json.loads(Path(path).read_text(encoding="utf-8-sig"))
    def pages(endpoint, key, tag, **params):
        offset, seen = 0, set()
        while True:
            if offset in seen:
                raise ValueError("Repeated ChEMBL offset: " + tag)
            seen.add(offset)
            data = read(get(f"{tag}_{offset}.json", f"{ch}/{endpoint}.json",
                            limit=1000, offset=offset, **params))
            yield from data[key]
            meta = data.get("page_meta") or {}
            if not meta.get("next"):
                break
            offset = int(parse_qs(urlsplit(meta["next"]).query)["offset"][0])
    if any(c.get("cid") or c.get("smiles") for c in cfg["compounds"]):
        from rdkit import Chem
        from rdkit.Chem.MolStandardize import rdMolStandardize
        def parent(mol):
            if mol is None:
                raise ValueError("Invalid molecular structure")
            return rdMolStandardize.FragmentParent(Chem.RemoveHs(mol))
        if cfg.get("swissadme"):
            with Path(cfg["swissadme"]).open(encoding="utf-8-sig", newline="") as f:
                reader = csv.DictReader(f)
                if not set(["Canonical SMILES"] + props).issubset(reader.fieldnames or []):
                    raise ValueError("Missing SwissADME columns")
                for row in reader:
                    smi = (row.get("Canonical SMILES") or "").strip()
                    mol = Chem.MolFromSmiles(smi) if smi else None
                    if mol is not None:
                        key = Chem.MolToInchiKey(parent(mol))
                        if key:
                            adme.setdefault(key, []).append({k: row[k] for k in props})
    for i, c in enumerate(cfg["compounds"]):
        cid, ident = c.get("cid"), c["id"]
        r = dict(compound=ident, role=c["role"], cid=cid or "", name=c["name"], adme_status="no_cid")
        compounds.append(r)
        if not cid:
            if c.get('smiles'):
                mol=parent(Chem.MolFromSmiles(c['smiles']))
                key=Chem.MolToInchiKey(mol)
                if not key:raise ValueError('无法标准化结构 '+ident)
                hits=adme.get(key,[])
                r.update(parent_smiles=Chem.MolToSmiles(mol,True),inchikey=key,
                         adme_status='matched' if len(hits)==1 else 'ambiguous' if hits else 'unmatched' if cfg.get('swissadme') else 'not_provided')
                if len(hits)==1:r.update(hits[0])
            continue
        cid = int(cid)
        if cid <= 0:
            raise ValueError("Invalid PubChem CID")
        base = f"{pc}/{cid}"
        p = read(get(f"pubchem_{cid}.json", f"{base}/property/SMILES,InChIKey/JSON"))["PropertyTable"]["Properties"][0]
        if int(p["CID"]) != cid:
            raise ValueError("PubChem CID mismatch")
        smi = p.get("SMILES") or p["IsomericSMILES"]
        mol = parent(Chem.MolFromSmiles(smi))
        key = Chem.MolToInchiKey(mol)
        if not key:
            raise ValueError(f"Missing parent InChIKey for {cid}")
        r.update(pubchem_smiles=smi, pubchem_inchikey=p["InChIKey"], inchikey=key,
                 parent_smiles=Chem.MolToSmiles(mol, isomericSmiles=True), valid_3d=0)
        hits = adme.get(key, [])
        r["adme_status"] = ("matched" if len(hits) == 1 else "ambiguous" if hits else
                            "unmatched" if cfg.get("swissadme") else "not_provided")
        if len(hits) == 1:
            r.update(hits[0])
        try:
            sdf = get(f"pubchem_{cid}_3d.sdf", f"{base}/SDF", record_type="3d")
            m3 = parent(next(iter(Chem.ForwardSDMolSupplier(io.BytesIO(sdf.read_bytes()), removeHs=False))))
            conf = m3.GetConformer()
            coords = conf.GetPositions()
            valid = conf.Is3D() and all(math.isfinite(float(x)) for xyz in coords for x in xyz)
            valid = valid and all((conf.GetAtomPosition(b.GetBeginAtomIdx()) -
                                   conf.GetAtomPosition(b.GetEndAtomIdx())).Length() > 0.1 for b in m3.GetBonds())
            Chem.AssignStereochemistryFrom3D(m3, replaceExistingTags=True)
            k3 = Chem.MolToInchiKey(m3)
            same = bool(k3) and k3.split("-")[0] == key.split("-")[0]
            stereo = Chem.MolToSmiles(m3, True) != Chem.MolToSmiles(mol, True)
            r.update(sdf_inchikey=k3, connectivity_match=int(same),
                     stereo_difference=int(stereo) if same else "", valid_3d=int(valid and same))
            if valid and same:
                r["sdf"] = f"parent_{i}_{cid}.sdf"
                put(root / r["sdf"], Chem.MolToMolBlock(m3) + "$$$$\n")
        except Exception as exc:
            put(root / f"pubchem_{i}_{cid}_3d_error.txt", f"{type(exc).__name__}: {exc}\n")
        if not cfg.get("chembl") or c["role"] != "study":
            continue
        for m in pages("molecule", "molecules", f"molecule_{i}_{key}", molecule_structures__standard_inchi_key=key):
            mid = m["molecule_chembl_id"]
            rows = list(pages("activity", "activities", f"activity_{i}_{mid}", molecule_chembl_id=mid))
            raw.extend(dict(a, compound=ident) for a in rows)
            ids = sorted({a["target_chembl_id"] for a in rows if a.get("target_chembl_id")})
            lookup = {}
            for j in range(0, len(ids), 30):
                for t in pages("target", "targets", f"target_{i}_{mid}_{j}", target_chembl_id__in=",".join(ids[j:j+30])):
                    if t.get("tax_id") == 9606 and t.get("organism") == "Homo sapiens" and t.get("target_type") == "SINGLE PROTEIN":
                        lookup[t["target_chembl_id"]] = t
            for a in rows:
                t = lookup.get(a.get("target_chembl_id"))
                if not t:
                    continue
                parts, assay = t.get("target_components") or [], a.get("assay_type")
                acc = (parts[0].get("accession") or "") if len(parts) == 1 else ""
                try:
                    value = float(a.get("standard_value"))
                except (ValueError, TypeError):
                    value = float("nan")
                comment = str(a.get("activity_comment") or "").lower()
                checks = {"component": bool(acc), "assay": assay in ("B", "F"), "relation": a.get("standard_relation") == "=",
                          "units": a.get("standard_units") == "nM", "range": 0 < value <= 10000,
                          "type": a.get("standard_type") in ("Ki", "Kd", "IC50", "EC50"),
                          "validity": not a.get("data_validity_comment"), "duplicate": a.get("potential_duplicate") in (0, "0", None, False),
                          "activity": not any(x in comment for x in ("inactive", "not active", "no activity", "inconclusive", "invalid", "no inhibition", "duplicate"))}
                reason = "|".join(k for k, ok in checks.items() if not ok)
                row = {k: a.get(k, "") for k in af}
                row.update(compound=ident, accession=acc, eligible=int(not reason), reason=reason,
                           target_name=t.get("pref_name"), experiment={"B": "Binding", "F": "Functional"}.get(assay, "Other"))
                activities.append(row)
    table(root / "compounds.csv", compounds, fields)
    if cfg.get("chembl"):
        put(targets / "ChEMBL_raw.json", json.dumps(raw, ensure_ascii=False, indent=2))
        table(targets / "ChEMBL_single.csv", activities, af)
    return activities
