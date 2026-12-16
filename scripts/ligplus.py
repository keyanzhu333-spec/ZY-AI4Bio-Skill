"""Local LigPlot+ adapter for a single, chemically defined small-molecule pose."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import tempfile
import sys


def tools(home=None):
    """Locate an existing installation. Never download or redistribute LigPlot+."""
    configured = home or os.environ.get('LIGPLUS_HOME')
    roots = [Path(configured).expanduser()] if configured else [
        Path.home() / 'LigPlus', Path('/opt/LigPlus'), Path.home() / '.local/share/LigPlus']
    if not configured and os.name == 'nt':
        roots += [Path(os.environ.get('ProgramFiles', 'C:/Program Files')) / 'LigPlus']
    if not configured:
        conf = Path.home()/'.config/zy-ai4bio/ligplus.json'
        if conf.is_file():
            roots.insert(0,Path(json.loads(conf.read_text(encoding='utf-8-sig'))['home']).expanduser())
    suffix = '.exe' if os.name == 'nt' else ''
    subdirs = {'Windows': ['exe_win', 'exe_win32'], 'Darwin': ['exe_mac64', 'exe_mac']}
    for root in roots:
        for sub in subdirs.get(platform.system(), ['exe_linux64', 'exe_linux']):
            exes = {n: root / 'lib' / sub / (n + suffix) for n in ('hbadd','hbplus','ligplot')}
            exes['params'] = root / 'lib/params/ligplot.prm'
            if all(p.is_file() for p in exes.values()):
                return {n:p.resolve() for n,p in exes.items()}
    raise FileNotFoundError('Local LigPlot+ not found. Set LIGPLUS_HOME to the LigPlus directory.')


def ghostscript():
    custom = os.environ.get('LIGPLUS_GS')
    if custom:
        return shutil.which(custom)
    names = ('gswin64c.exe','gswin32c.exe','gs.exe') if os.name=='nt' else ('gs',)
    for name in names:
        exe = shutil.which(name)
        if exe:
            return exe
    if os.name=='nt':
        roots = [Path.home()/'.local/share/zy-ai4bio/ghostscript']
        roots += sorted((Path(os.environ.get('ProgramFiles','C:/Program Files'))/'gs').glob('gs*'),reverse=True)
        for root in roots:
            p = root/'bin/gswin64c.exe'
            if p.is_file():
                return str(p)
    return None


def ligand_mol(path, pose):
    from rdkit import Chem
    if pose < 1:
        raise ValueError('Pose numbering starts at 1')
    suffix = path.suffix.lower()
    if suffix=='.pdbqt':
        # Meeko keeps the original chemical graph and a SMILES-to-PDBQT mapping.
        blocks = re.split(r'(?m)^MODEL\s+\d+\s*$', path.read_text(encoding='ascii'))
        if len(blocks)>1:
            blocks = blocks[1:]
        if pose > len(blocks):
            raise ValueError('Missing requested PDBQT pose')
        block = blocks[pose-1]
        smi = re.search(r'(?m)^REMARK SMILES (?!IDX )(\S+)',block)
        if not smi:
            raise ValueError('Missing Meeko SMILES. Supply a docked SDF with bond orders.')
        mol = Chem.MolFromSmiles(smi[1])
        ids = [int(x) for s in re.findall(r'(?m)^REMARK SMILES IDX (.+)$',block) for x in s.split()]
        coords = {int(s[6:11]):xyz(s) for s in block.splitlines() if s.startswith(('ATOM  ','HETATM'))}
        mapping = dict(zip(ids[::2],ids[1::2]))
        if mol is None or len(ids)!=2*len(mapping) or set(mapping)!=set(range(1,mol.GetNumAtoms()+1)) or len(set(mapping.values()))!=len(mapping):
            raise ValueError('Incomplete Meeko atom mapping')
        conf = Chem.Conformer(mol.GetNumAtoms())
        for index,serial in mapping.items():
            conf.SetAtomPosition(index-1,coords[serial])
        mol.AddConformer(conf)
    elif suffix in ('.sdf','.sd'):
        with path.open('rb') as fp:
            mol = next((m for i,m in enumerate(Chem.ForwardSDMolSupplier(fp),1) if i==pose),None)
    elif suffix=='.mol2' and pose==1:
        mol = Chem.MolFromMol2Block(path.read_text(encoding='utf-8'))
    elif suffix=='.mol' and pose==1:
        mol = Chem.MolFromMolBlock(path.read_text(encoding='utf-8'))
    else:
        raise ValueError('Use a docked SDF, MOL, MOL2 or Meeko PDBQT file')
    if mol is None or not mol.GetNumConformers() or not mol.GetConformer().Is3D():
        raise ValueError('Invalid or missing 3D pose')
    mol=Chem.RemoveHs(mol)
    if len(Chem.GetMolFrags(mol))!=1 or mol.GetNumAtoms()<2 or mol.GetNumAtoms()>999:
        raise ValueError('Expected one small-molecule component')
    return mol


def xyz(line):
    return tuple(float(line[i:i+8]) for i in (30,38,46))


def make_input(folder, receptor, ligand, pose):
    from rdkit import Chem
    import numpy as np
    mol = ligand_mol(ligand,pose)
    lines = receptor.read_text(encoding='utf8',errors='replace').splitlines()
    if sum(x.startswith('MODEL ') for x in lines)>1:
        raise ValueError('Select one receptor model')
    protein = [x[:66] if receptor.suffix.lower()=='.pdbqt' else x[:80] for x in lines if x.startswith('ATOM  ') and x[16:17] in (' ','A')
               and x[76:78].strip() not in ('H','D') and not x[12:16].strip().lstrip('0123456789').startswith('H')]
    if not protein:
        raise ValueError('Receptor needs ATOM records in PDB format')
    if any(x[21:26]=='L 501' for x in protein):
        raise ValueError('Reserved ligand chain/residue L 501 collides with receptor')
    pos = mol.GetConformer().GetPositions()
    points = np.array([xyz(x) for x in protein])
    if not np.isfinite(points).all() or not np.isfinite(pos).all():
        raise ValueError('Non-finite coordinates')
    closest = min(float(np.linalg.norm(points-v,axis=1).min()) for v in pos)
    if closest<0.7 or closest>4.0:
        raise ValueError(f'Check receptor/pose frame, nearest distance {closest:.3f} A')
    start = len(protein)+1
    if start+len(pos)>99999:
        raise ValueError('PDB serial overflow')
    pdb = [f'ATOM  {i:5d}'+s[11:16]+' '+s[17:] for i,s in enumerate(protein,1)]
    pdb.append('TER')
    names=[]
    counts={}
    for i,atom in enumerate(mol.GetAtoms()):
        el=atom.GetSymbol().upper()
        counts[el]=counts.get(el,0)+1
        name=el+str(counts[el])
        if len(name)>4:
            raise ValueError('Atom name overflow')
        names.append(name)
        field=(' '+name if len(el)==1 and len(name)<4 else name).ljust(4)
        x,y,z=pos[i]
        q=atom.GetFormalCharge()
        charge=f'{abs(q)}{"+" if q>0 else "-"}' if q else '  '
        pdb.append(f'HETATM{start+i:5d} {field} LIG L 501    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2}{charge}')
    for atom in mol.GetAtoms():
        neighbors=[start+a.GetIdx() for a in atom.GetNeighbors()]
        for j in range(0,len(neighbors),4):
            pdb.append(f'CONECT{start+atom.GetIdx():5d}'+''.join(f'{n:5d}' for n in neighbors[j:j+4]))
    # The legacy binaries can read past the last serial in a short CONECT record.
    (folder/'complex.pdb').write_text('\n'.join(x.ljust(80) for x in pdb+['END'])+'\n',encoding='ascii')
    # Create the ligand dictionary from the pose, never fetch a generic LIG/UNL entry.
    full=Chem.AddHs(mol,addCoords=True)
    Chem.Kekulize(full,clearAromaticFlags=False)
    cif=['data_LIG','#','_chem_comp.id LIG','_chem_comp.name "Docked ligand"',
         '_chem_comp.type NON-POLYMER','_chem_comp.pdbx_type HETAIN',
         f'_chem_comp.pdbx_formal_charge {Chem.GetFormalCharge(full)}','#','loop_']
    atom_fields='comp_id atom_id alt_atom_id type_symbol charge pdbx_align pdbx_aromatic_flag pdbx_leaving_atom_flag pdbx_stereo_config model_Cartn_x model_Cartn_y model_Cartn_z pdbx_model_Cartn_x_ideal pdbx_model_Cartn_y_ideal pdbx_model_Cartn_z_ideal pdbx_component_atom_id pdbx_component_comp_id pdbx_ordinal'
    cif.extend('_chem_comp_atom.'+k for k in atom_fields.split())
    for i,a in enumerate(full.GetAtoms()):
        if i>=len(names):
            names.append('H'+str(i-len(pos)+1))
        name=names[i]
        xyzs=' '.join(f'{v:.3f}' for v in full.GetConformer().GetAtomPosition(i))
        aromatic='Y' if a.GetIsAromatic() else 'N'
        cif.append(f'LIG  {name:<4}  {name:<4}  {a.GetSymbol().upper():<2}  {a.GetFormalCharge()}  1  {aromatic}  N  N  {xyzs}  {xyzs}  {name}  LIG  {i+1}')
    cif+=['#','loop_']
    cif.extend('_chem_comp_bond.'+k for k in 'comp_id atom_id_1 atom_id_2 value_order pdbx_aromatic_flag pdbx_stereo_config pdbx_ordinal'.split())
    expected={}
    for i,b in enumerate(full.GetBonds(),1):
        a,d=b.GetBeginAtomIdx(),b.GetEndAtomIdx()
        order={1:'SING',2:'DOUB',3:'TRIP'}[int(b.GetBondTypeAsDouble())]
        flag='Y' if b.GetIsAromatic() else 'N'
        cif.append(f'LIG  {names[a]:<4} {names[d]:<4}  {order}  {flag}  N  {i}')
        if max(a,d)<len(pos):
            expected[tuple(sorted((start+a,start+d)))]=order
    (folder/'ligand.cif').write_text('\n'.join(cif+['#'])+'\n',encoding='ascii')
    return expected,dict(smiles=Chem.MolToSmiles(mol),inchikey=Chem.MolToInchiKey(mol),
                         heavy_atoms=len(pos),bonds=len(expected),nearest_A=round(closest,3),
                         ligand_atom_names=names[:len(pos)],receptor_atoms=len(protein))


def validate_bonds(text, expected, code):
    """Read LigPlot's final drawing graph, not just the input dictionary."""
    found = {}
    for line in text.splitlines():
        if line.count(' '+code+' ')!=2 or ']c' not in line:
            continue
        match = re.search(r'Atoms\s+(\d+).*?->\s*(\d+).*?\]c\w*\s+[\d.]+\s+(\S)',line)
        if not match:
            raise ValueError('Unknown LigPlot covalent bond format')
        a,b,symbol=match.groups()
        pair=tuple(sorted((int(a),int(b))))
        if pair in found:
            raise ValueError('Duplicated ligand bond')
        found[pair]={'-':'SING','d':'DOUB','t':'TRIP'}.get(symbol,symbol)
    if found!=expected:
        raise ValueError('LigPlot ligand connectivity/bond orders differ from pose; refusing invalid diagram')


def contacts(folder, code):
    rows=[]
    for filename,kind in [('ligplot.hhb','hydrogen_bond'),('ligplot.nnb','nonbonded_contact')]:
        for line in (folder/filename).read_text(encoding='ascii',errors='replace').splitlines()[3:]:
            # A missing protein chain is represented by whitespace, not a column.
            if not line.strip():
                continue
            fields=[]
            for block in (line[:21],line[21:39]):
                fields.append((block[0:3].strip(),block[4:5].strip(),block[5:11].strip(),block[12:16].strip()))
            for i,at in enumerate(fields):
                if at[:3]==(code,'L','501'):
                    other=fields[1-i]
                    rows.append(dict(type=kind,chain=other[1],residue=other[0]+other[2],
                                     protein_atom=other[3],ligand_atom=at[3],
                                     distance_A=float(line[39:].strip()),
                                     donor=('ligand' if i==0 else 'protein') if kind=='hydrogen_bond' else ''))
    return rows


def invoke(folder, command):
    args=list(map(str,command))
    with (folder/'calculation.log').open('ab') as log:
        log.write(('\n$ '+subprocess.list2cmdline([Path(args[0]).name,*args[1:]])+'\n').encode())
        log.flush()
        subprocess.run(args, cwd=folder, stdin=subprocess.DEVNULL, stdout=log,
                       stderr=subprocess.STDOUT, check=True, timeout=120)


def convert(folder, gs):
    # Keep the native PS. Render only the PS produced here, with Ghostscript's file restrictions on.
    base=[gs,'-q','-dSAFER','-dBATCH','-dNOPAUSE']
    invoke(folder,base+['-sDEVICE=pdfwrite','-sOutputFile=ligplot.pdf','ligplot.ps'])
    try:
        import fitz
    except ImportError:
        invoke(folder,base+['-sDEVICE=png16m','-dTextAlphaBits=4','-dGraphicsAlphaBits=4',
                            '-r300','-sOutputFile=ligplot.png','ligplot.ps'])
    else:
        import numpy as np
        with fitz.open(folder/'ligplot.pdf') as doc:
            if len(doc)!=1 or not doc[0].get_drawings():
                raise ValueError('Unexpected LigPlot PDF')
            page=doc[0]
            # Ignore the white page-size rectangles in LigPlot's PostScript.
            gray=page.get_pixmap(colorspace=fitz.csGRAY,alpha=False)
            y,x=np.where(np.frombuffer(gray.samples,dtype=np.uint8).reshape(gray.height,gray.width)<245)
            if not len(x):
                raise ValueError('Blank LigPlot output')
            box=fitz.Rect(int(x.min())-18,int(y.min())-18,int(x.max())+19,int(y.max())+19)&page.rect
            page.set_cropbox(box)
            page.get_pixmap(dpi=300).save(str(folder/'ligplot.png'))
            (folder/'ligplot.svg').write_text(page.get_svg_image(text_as_path=True),encoding='utf8')
            doc.save(folder/'cropped.pdf',garbage=4,deflate=True)
        (folder/'cropped.pdf').replace(folder/'ligplot.pdf')


def add_options(parser):
    parser.add_argument('--ligplus',choices=['auto','required','off'],default='auto',
                        help='Local LigPlot+ 2D postprocessing; required treats failures as errors')
    parser.add_argument('--ligplus-home',type=Path,help='LigPlus installation containing lib/')
    parser.add_argument('--ligand-code',default='LIG',help='Three-character display residue name')


def render(args,receptor,ligand,out_dir,pose=1):
    if args.ligplus=='off':
        return {'status':'disabled'}
    out=Path(out_dir)
    out.mkdir(exist_ok=True,parents=True)
    prefix=f'ligplus_pose{pose}'
    folder=out/prefix
    if folder.exists():
        folder=Path(tempfile.mkdtemp(prefix=prefix+'_',dir=out))
    else:
        folder.mkdir()
    result={'status':'failed','pose':pose,'directory':folder.name,'protein_selection':'ATOM records, altloc blank or A, heavy atoms only'}
    try:
        bins=tools(args.ligplus_home)
        gs=ghostscript()
        if not receptor or Path(receptor).suffix.lower() not in ('.pdb','.ent','.pdbqt'):
            raise ValueError('LigPlot+ needs a receptor PDB in the same frame as the docked pose')
        receptor,ligand=Path(receptor),Path(ligand)
        code=args.ligand_code.upper()
        if not re.fullmatch('[A-Z][A-Z0-9]{2}',code):
            raise ValueError('Invalid ligand code; use three ASCII letters/digits starting with a letter')
        result.update(ligand_code=code,ligand_chain='L',ligand_number=501,
                      receptor_sha256=hashlib.sha256(receptor.read_bytes()).hexdigest(),
                      ligand_sha256=hashlib.sha256(ligand.read_bytes()).hexdigest(),
                      hbplus={'DA_max_A':3.35,'HA_max_A':2.70,'nonbonded_max_A':3.9})
        # Short, fixed local filenames keep the legacy programs independent of Unicode paths.
        with tempfile.TemporaryDirectory(prefix='zy-ligplus-') as tmp:
            work=Path(tmp)
            try:
                expected,metadata=make_input(work,receptor,ligand,pose)
                result.update(metadata)
                if code!='LIG':
                    pdb=work/'complex.pdb'
                    pdb.write_text(''.join(x[:17]+code+x[20:] if x.startswith('HETATM') else x
                                           for x in pdb.read_text().splitlines(True)),encoding='ascii')
                    cif=work/'ligand.cif'
                    cif.write_text(cif.read_text().replace('LIG',code),encoding='ascii')
                prm=bins['params'].read_bytes().splitlines()
                hide=(b'Print: Filename as title',b'Print: Atom names',b'Print: Key to symbols')
                (work/'ligplot.prm').write_bytes(b'\n'.join(
                    b'N'+x[1:] if any(key in x for key in hide) else x for x in prm)+b'\n')
                invoke(work,[bins['hbadd'],'complex.pdb','ligand.cif'])
                invoke(work,[bins['hbplus'],'-L','-d','3.35','-h','2.70','-f','hbplus.rc','complex.pdb'])
                invoke(work,[bins['hbplus'],'-L','-N','-d','3.90','-h','2.90','-f','hbplus.rc','complex.pdb'])
                invoke(work,[bins['ligplot'],'complex.pdb','501','501','L'])
                validate_bonds((work/'ligplot.bonds').read_text(encoding='ascii',errors='replace'),expected,code)
                result['bonds_verified']=True
                rows=contacts(work,code)
                if not rows:
                    raise ValueError('No ligand contacts were identified; inspect the pose and log')
                with (work/'contacts.csv').open('w',newline='',encoding='utf-8-sig') as f:
                    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
                result.update(hydrogen_bonds=sum(r['type']=='hydrogen_bond' for r in rows),
                              contact_residues=sorted(set(r['residue']+':'+r['chain'] for r in rows)))
                if not (work/'ligplot.ps').is_file():
                    raise ValueError('LigPlot did not produce PostScript')
                if gs:
                    convert(work,gs)
                    result['status']='complete'
                else:
                    result.update(status='ps_only',reason='Set LIGPLUS_GS to a Ghostscript console executable for PDF and PNG')
            finally:
                for name in ('complex.pdb','ligand.cif','calculation.log','hbadd.bonds','hbplus.rc','ligplot.sum',
                             'ligplot.bonds','ligplot.hhb','ligplot.nnb','ligplot.pdb','ligplot.drw','ligplot.frm',
                             'ligplot.rcm','contacts.csv','ligplot.ps','ligplot.pdf','ligplot.png','ligplot.svg'):
                    src=work/name
                    if src.is_file() and (not name.endswith(('.ps','.pdf','.svg','.png')) or result.get('bonds_verified')):
                        shutil.copyfile(src,folder/name)
    except Exception as exc:
        result['reason']=str(exc)
        if isinstance(exc,FileNotFoundError) and 'Local LigPlot+' in str(exc):
            result['status']='unavailable'
    result['files']=sorted(p.name for p in folder.iterdir() if p.is_file())
    (folder/'manifest.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
    print('[LigPlot+]',result['status'],folder,result.get('reason',''),file=sys.stderr)
    if args.ligplus=='required' and result['status']!='complete':
        raise RuntimeError(result['reason'])
    return result


def add_report(report, result):
    if result['status']=='disabled':
        return
    folder=result['directory']
    with Path(report).open('a',encoding='utf8') as f:
        f.write(f"\n\n## LigPlot+ 2D · pose {result['pose']}\n\n")
        if result['status']=='complete':
            f.write(f"![LigPlot+ contacts]({folder}/ligplot.png)\n\n[PDF]({folder}/ligplot.pdf) · [Contacts]({folder}/contacts.csv)\n")
        elif result['status']=='ps_only':
            f.write(f"[PostScript]({folder}/ligplot.ps)\n")
        else:
            f.write("No verified LigPlot+ image was generated.\n")
        f.write(f"\n[Run status and assumptions]({folder}/manifest.json)\n")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--check',action='store_true',help='Check the local LigPlot+ toolchain')
    p.add_argument('--receptor',type=Path,help='Prepared protein PDB or PDBQT')
    p.add_argument('--ligand',type=Path,help='Docked SDF, MOL2, MOL or Meeko PDBQT')
    p.add_argument('--out-dir',type=Path)
    p.add_argument('--pose-state',type=int,default=1)
    add_options(p)
    p.set_defaults(ligplus='required')
    a=p.parse_args()
    if a.check:
        import importlib.util
        try:
            paths=tools(a.ligplus_home)
        except (OSError,KeyError,ValueError) as exc:
            p.error(str(exc))
        status={k:os.access(v,os.R_OK if k=='params' else os.X_OK) for k,v in paths.items()}
        status.update(ghostscript=bool(ghostscript()),rdkit=importlib.util.find_spec('rdkit') is not None,
                      pymupdf=importlib.util.find_spec('fitz') is not None)
        print(json.dumps(status,indent=2))
        return int(not all(v for k,v in status.items() if k!='pymupdf'))
    if not (a.receptor and a.ligand and a.out_dir):
        p.error('--receptor, --ligand and --out-dir are required to render a pose')
    print(json.dumps(render(a,a.receptor,a.ligand,a.out_dir,a.pose_state),indent=2))


if __name__=='__main__':
    raise SystemExit(main())
