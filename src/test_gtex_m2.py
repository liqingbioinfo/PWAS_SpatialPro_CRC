"""Temporary GTEx N107 regression test. No cluster jobs, no changes to cohort data."""
from pathlib import Path
import yaml
src = Path(__file__).resolve().parent
m = src / "M2_BulkTranscriptomics/02_quantitative_trait_loci"
p = (src / "config/pwas_prep_gtex.yaml").read_text()
q = (src / "config/qtl_gtex_protein.yaml").read_text()
s = (src / "config/pwas_gtex_protein.yaml").read_text()

import tempfile, sys, runpy
import pandas as pd,numpy as np
from contextlib import redirect_stdout
from io import StringIO
data=src.parent/'data/02_GTEx_colon_protein/processed/protein'
with tempfile.TemporaryDirectory() as tmp:
    t=Path(tmp)
    sys.path.insert(0,str(m))
    from qtl_common import paths
    design=pd.read_csv(next(data.glob('*PEER_covariates.txt')),sep='\t',index_col=0).T
    design.iloc[:,:7].to_csv(t/'cov.csv',index_label='SUBJID')
    original=pd.read_csv(data/'02_GTEx_colon_protein_N107.csv',index_col=0)
    orig=original.loc[original.count(axis=1)>=54]
    for label,content in [('pwas',p),('pqtl',q)]:
        cfg=yaml.safe_load(content)
        cfg['QTL']['genotype_perchr']=str(t/'chr{chrom}')
        cfg['OUTPUT']['dir']=str(t/label)
        cfg['COVARIATES']['file']=str(t/'cov.csv')
        cfg['PHENOTYPE']['input_file']=str(data/'02_GTEx_colon_protein_N107.csv')
        if label=='pqtl':cfg['FEATURE_POSITIONS']['positions_file']=str(next(data.glob('pQTL*.tsv')))
        f=t/'cfg.yaml'
        f.write_text(yaml.safe_dump(cfg))
        P=paths(cfg)
        def run(n,*args):
            file=next(m.glob(str(n)+'_*.py'))
            sys.argv=[str(file),'--config',str(f),*args]
            buf=StringIO()
            with redirect_stdout(buf):
                runpy.run_path(str(file), run_name='__main__')
            print(label,n,buf.getvalue().splitlines()[-2][:100])
        run(1)
        a=pd.read_csv(P['full'],index_col=0)
        b=pd.read_csv(P['complete'],index_col=0)
        assert a.shape==(6505,107) and a.index.equals(orig.index) and a.columns.equals(orig.columns)
        assert b.shape==((4129 if label=='pwas' else 6505),107)
        np.testing.assert_allclose(a.where(orig.notna()),orig)
        if label=='pwas': assert a.isna().equals(orig.isna())
        else: assert not a.isna().any().any()
        print('original gaps',orig.isna().sum().sum())
        run(2,'--dry-run')
        run(2,'--method','pca','--factors','3')
        run(3)
        r=pd.read_csv(P['residuals'],index_col=0)
        assert r.isna().equals(a.isna())
        if label=='pqtl':
            run(4)
            run(5)
            bed=pd.read_csv(P['bed'],sep='\t',index_col=3)
            np.testing.assert_allclose(bed.iloc[:,3:],a.loc[bed.index],rtol=1e-6,atol=1e-10)
            print('BED rows',len(bed))
            print(pd.read_csv(P['bed_map'],sep='\t').groupby(['placed_by','chr']).size().head(5))
            assert len(bed)==6296
            assert yaml.safe_load(s)['PWAS']['model']['min_common_samples'] == 0
            assert yaml.safe_load(s)['PWAS']['residuals_file']==Path(paths(yaml.safe_load(p))['residuals']).as_posix()
            assert yaml.safe_load(q)['QTL']['joint_adjustment'] is True
            assert yaml.safe_load(p)['PHENOTYPE']['pre_peer_imputation']=='none'
            # Only test argument and input-path handling. Do not load genotypes.
            for chrom in cfg['CHROMS']:
                for ext in ['pgen','psam','pvar']:
                    (t/f'chr{chrom}.{ext}').touch()
            run(6,'--dry-run')
print('PASS')
