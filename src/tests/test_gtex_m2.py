"""GTEx N107 regression test. No cluster jobs, no changes to cohort data."""
from pathlib import Path
import yaml
src = Path(__file__).resolve().parents[1]
m = src / "M2_BulkTranscriptomics/02_quantitative_trait_loci"
config = src / "config/config_crc_protein_gtex.yaml"
cohort = yaml.safe_load(config.read_text(encoding="utf-8"))
import tempfile, sys, runpy
import pandas as pd,numpy as np
from contextlib import redirect_stdout
from io import StringIO
data=src.parent/'data/02_GTEx_colon_protein/processed/protein'
with tempfile.TemporaryDirectory() as tmp:
    t=Path(tmp)
    sys.path.insert(0,str(m))
    from qtl_common import paths, load_config
    assert cohort["PREPROCESS"]["covariates_file"] == cohort["COHORT_BUILD"]["covariates_file"]
    p = load_config(config, 'PWAS_PREP')
    q = load_config(config)
    assert q['PHENOTYPE']['pre_peer_imputation'] == 'knn'
    assert p['OUTPUT']['dir'] != q['OUTPUT']['dir']
    assert cohort['PWAS']['output_dir'] == Path(cohort['ROOT'], 'M2_GTEx', 'run_records', 'slurm_15496189', 'pwas_models_covar').as_posix()
    assoc = cohort['PWAS']['association']
    assert Path(assoc['output_dir']) == Path(cohort['PWAS']['output_dir']) / 'SPrediXcan_PWAS_association'
    for release in ('EUR', 'Multi'):
        assert Path(assoc['result_files'][release]) == Path(assoc['output_dir']) / f"GTEx_N107_observed_CRC180K.{release}.PWAS.csv"
    design=pd.read_csv(next(data.glob('*PEER_covariates.txt')),sep='\t',index_col=0).T
    design.iloc[:,:7].to_csv(t/'cov.csv',index_label='SUBJID')
    original=pd.read_csv(data/'02_GTEx_colon_protein_N107.csv',index_col=0)
    orig=original.loc[original.count(axis=1)>=54]
    for label,section in [('pwas','PWAS_PREP'),('pqtl','PQTL')]:
        cfg=load_config(config,section)
        cfg['MAPPING']['genotype_perchr']=str(t/'chr{chrom}')
        cfg['OUTPUT']['dir']=str(t/label)
        cfg['COVARIATES']['file']=str(t/'cov.csv')
        cfg['PHENOTYPE']['input_file']=str(data/'02_GTEx_colon_protein_N107.csv')
        if label=='pqtl':cfg['FEATURE_POSITIONS']['positions_file']=str(next(data.glob('pQTL*.tsv')))
        f=t/'cfg.yaml'
        f.write_text(yaml.safe_dump({**cohort,section:cfg}),encoding="utf-8")
        P=paths(cfg)
        def run(n,*args):
            file=next(m.glob(str(n)+'_*.py'))
            sys.argv=[str(file),'--config',str(f),*args]
            if n <= 3: sys.argv.extend(["--section", section])
            buf=StringIO()
            with redirect_stdout(buf):
                runpy.run_path(str(file), run_name='__main__')
            if n == 6:
                assert 'none (residual phenotype)' in buf.getvalue()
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
        if label == 'pwas':
            pd.testing.assert_frame_equal(b, orig.dropna(), check_names=False)
            terms = pd.read_csv(P['design'], sep='\t', index_col=0)
            assert terms.shape == (10, 107)  # 7 known + 3 test PCs
            assert terms.columns.equals(a.columns)
            continue
        run(3)
        r=pd.read_csv(P['residuals'],index_col=0)
        assert r.isna().equals(a.isna())
        if label=='pqtl':
            run(4)
            run(5)
            assert Path(P['bed']).name == 'GTEx_N107_knn10.residuals.bed.gz'
            bed=pd.read_csv(P['bed'],sep='\t',index_col=3)
            filtered = pd.read_csv(P['filtered'], index_col=0)
            pd.testing.assert_frame_equal(filtered, r.dropna())
            assert not np.allclose(filtered, a)
            assert bed.columns[3:].equals(filtered.columns)
            np.testing.assert_allclose(bed.iloc[:,3:], filtered.loc[bed.index], rtol=1e-6, atol=1e-10)
            print('BED rows',len(bed))
            print(pd.read_csv(P['bed_map'],sep='\t').groupby(['placed_by','chr']).size().head(5))
            assert len(bed)==6296
            assert cohort['PWAS']['model']['min_common_samples'] == 0
            assert cohort['PWAS']['trainer'] == '2_xwas_models_covar.R'
            assert cohort['PWAS']['phenotype_file'] == Path(paths(p)['full']).as_posix()
            assert cohort['PWAS']['design_file'] == Path(paths(p)['design']).as_posix()
            assert 'residuals_file' not in cohort['PWAS']
            assert q['MAPPING']['joint_adjustment'] is False
            assert p['PHENOTYPE']['pre_peer_imputation']=='none'
            # Only test argument and input-path handling. Do not load genotypes.
            for chrom in cfg['CHROMS']:
                for ext in ['pgen','psam','pvar']:
                    (t/f'chr{chrom}.{ext}').touch()
            run(6,'--dry-run')
print('PASS')
