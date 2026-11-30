"""Exploratory DeepDTA target inference on sequences from single-chain ATOM records.

This does not recover author sequences; multichain, noncanonical, and other
unusable inputs are reported as exclusions rather than silently changed.
"""
import argparse
import csv
import hashlib
import importlib.util
import json
import platform
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from scipy.stats import pearsonr, spearmanr
import torch

AA = dict(zip('ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR'.split(), 'ACDEFGHIKLMNPQRSTVWY'))
FACTOR = 1.364247013844294

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def structure_sequence(path):
    chains, residues = set(), {}
    for line in path.read_text().splitlines():
        if not line.startswith('ATOM  '):
            continue
        chain, key, name = line[21], (line[21], line[22:26], line[26]), line[17:20]
        chains.add(chain)
        if key in residues and residues[key] != name:
            raise ValueError('conflicting residue names')
        residues[key] = name
    if len(chains) != 1:
        raise ValueError(f'expected one ATOM chain, found {sorted(chains)}')
    if not residues:
        raise ValueError('no ATOM residues')
    unknown = sorted(set(residues.values()) - AA.keys())
    if unknown:
        raise ValueError(f'noncanonical ATOM residues: {unknown}')
    return next(iter(chains)), ''.join(AA[x] for x in residues.values())

def metrics(y, p):
    rmse = float(np.sqrt(np.mean((y-p)**2)))
    return {'n':len(y), 'rmse_p_affinity':rmse, 'rmse_energy_equivalent_298K':rmse*FACTOR,
            'pearson':float(pearsonr(y,p).statistic), 'spearman':float(spearmanr(y,p).statistic)}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source',type=Path,required=True)
    ap.add_argument('--targets',type=Path,required=True)
    ap.add_argument('--rf',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args()
    src=args.source/'model_retraining/deepdta'
    spec=importlib.util.spec_from_file_location('deepdta_upstream',src/'model.py')
    mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    pdict=json.loads((src/'protein_dict.json').read_text()); ldict=json.loads((src/'ligand_dict.json').read_text())
    torch.set_num_threads(2)
    model=mod.DeepDTA(len(pdict)+1,len(ldict)+1,32,8,8)
    model.load_state_dict(torch.load(src/'deepdta_retrain.pt',map_location='cpu',weights_only=True)); model.eval()
    args.output.mkdir(parents=True,exist_ok=False)
    results={}; input_hashes={}
    for name, idcol, label in [('mpro','pdbid','pKa_reliable'),('EGFR','pdbids','value')]:
        meta=args.targets/name/'info.csv'; rfpath=args.rf/name/'predictions.csv'
        input_hashes[str(meta.relative_to(args.targets))]=sha(meta); input_hashes[f'rf-{name}']=sha(rfpath)
        df=pd.read_csv(meta); rf=pd.read_csv(rfpath).set_index('id',verify_integrity=True)
        if df[idcol].duplicated().any(): raise ValueError('duplicate target IDs')
        rows=[]; excluded=[]
        for _,r in df.iterrows():
            id_=str(r[idcol]).upper()
            p=args.targets/name/(id_+'/protein.pdb' if name=='mpro' else 'protein/'+id_+'.pdb')
            try:
                input_hashes[f'{name}/{id_}/protein']=sha(p)
                chain,seq=structure_sequence(p)
                if name=='mpro' and str(r['chain']) != chain: raise ValueError('metadata chain differs from sole ATOM chain')
                mol=Chem.MolFromSmiles(r['smiles']);
                if mol is None: raise ValueError('invalid SMILES')
                smi=Chem.MolToSmiles(mol,isomericSmiles=True)
                if len(seq)>2000 or len(smi)>200: raise ValueError('input exceeds 2000 sequence or 200 SMILES limit')
                if set(seq)-pdict.keys() or set(smi)-ldict.keys(): raise ValueError('unknown vocabulary token')
                if id_ not in rf.index or not np.isclose(float(r[label]),float(rf.loc[id_,label])): raise ValueError('RF ID or label mismatch')
                if not np.isfinite(float(r[label])): raise ValueError('nonfinite label')
                with torch.inference_mode():
                    pr=torch.tensor([[pdict[c] for c in seq]+[pdict['dummy']]*(2000-len(seq))])
                    lg=torch.tensor([[ldict[c] for c in smi]+[ldict['dummy']]*(200-len(smi))])
                    prediction=float(model(pr,lg).reshape(-1)[0])
                rows.append({'id':id_,'chain':chain,'sequence':seq,'sequence_length':len(seq),'canonical_smiles':smi,'label':float(r[label]),'prediction':prediction,**{f'rf_seed_{i}':float(rf.loc[id_,f'prediction_seed_{i}']) for i in range(3)},**({'pKa_full':float(r['pKa_full'])} if name=='mpro' else {})})
            except (ValueError,KeyError,FileNotFoundError) as e: excluded.append({'id':id_,'reason':str(e)})
        if len(rows)<3: raise ValueError('insufficient eligible records')
        out=pd.DataFrame(rows); out.to_csv(args.output/f'{name}-predictions.csv',index=False)
        y=out['label'].to_numpy(); pred=out['prediction'].to_numpy()
        result={'input_count':len(df),'excluded':excluded,'deepdta':metrics(y,pred), 'rf_matched':{str(i):metrics(y,out[f'rf_seed_{i}'].to_numpy()) for i in range(3)}}
        if name=='mpro': result['deepdta_pKa_full_sensitivity']=metrics(out['pKa_full'].to_numpy(),pred)
        results[name]=result
    (args.output/'results.json').write_text(json.dumps(results,indent=2,sort_keys=True)+'\n')
    manifest={'source_commit':'cc363f80a6a696d562f290a87aa20173e60f6c52','source_sha256':{p.name:sha(p) for p in [src/'model.py',src/'deepdta_retrain.pt',src/'protein_dict.json',src/'ligand_dict.json']},'input_sha256':input_hashes,'script_sha256':sha(Path(__file__)),'torch':torch.__version__,'rdkit':rdBase.rdkitVersion,'platform':platform.platform(),'policy':'single-chain ATOM residues in file order; exclude ambiguous or noncanonical structures; canonical isomeric SMILES; sequence <=2000 and SMILES <=200; output scale assumed p-affinity, unverified','output_sha256':{p.name:sha(p) for p in sorted(args.output.iterdir())}}
    (args.output/'manifest.json').write_text(json.dumps(manifest,indent=2,sort_keys=True,default=str)+'\n')
    print(json.dumps(results,indent=2))
if __name__=='__main__': main()
