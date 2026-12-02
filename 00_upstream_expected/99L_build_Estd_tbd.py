#!/usr/bin/env python3
# Part of the public analysis code for district markers of respiratory tuberculosis deaths in the Republic of Korea, 2011-2024 (MIT licence). See README.md.
import os,json,sqlite3,importlib.util,unicodedata,subprocess
from pathlib import Path
import pandas as pd
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
OUT=ROOT/'04_분석/TBD/gate/E';OUT.mkdir(parents=True,exist_ok=True)
spec=importlib.util.spec_from_file_location('cw',HERE/'40_region_crosswalk.py');cw=importlib.util.module_from_spec(spec);spec.loader.exec_module(cw)
con=sqlite3.connect(f"file:{os.environ['DB']}?mode=ro",uri=True)
base=pd.read_sql('select year,key,sigungu_cd from region_year',con)
NFC=lambda x:unicodedata.normalize('NFC',str(x).strip())
keys=set(base.key.map(NFC));BANDS=[f'{x}-{x+4}' for x in range(0,85,5)]+['85+']
FIVE=[x+'세' for x in BANDS[:-1]];OLD=['85-89세','90-94세','95-99세','100세 이상']
headers={k for k in cw.SIDO_STD if len(k)>=3 and(k.endswith('시')or k.endswith('도'))}
rows=[]; audits=[]
for y in range(2011,2025):
    p=Path(os.environ['ST_FBDZIP'])/f'{y}.csv'
    d=pd.read_csv(p,encoding='cp949',dtype=str)
    for col in ['행정구역별','연령별']:d[col]=d[col].map(NFC)
    for s in ['남자','여자']:d[s]=pd.to_numeric(d[s].str.replace(',',''),errors='coerce')
    sd=None; city=None
    for _,g in d.groupby((d['행정구역별']!=d['행정구역별'].shift()).cumsum(),sort=False):
        name=g['행정구역별'].iat[0]
        if name=='전국':continue
        if name in headers:
            sd=name;city=None
            if name!='세종특별자치시':continue
            g=g.drop_duplicates('연령별')
        sg=name.split('-')[-1]
        if sg.endswith('시'):city=sg
        elif sg.endswith('구') and city is not None and cw.sido_std(sd) not in ['서울시','부산시','대구시','인천시','광주시','대전시','울산시']:continue
        else:city=None
        key='충청북도|청주시' if (cw.sido_std(sd),sg)==('충청북도','청원군') else cw.make_key(sd,sg)
        if key not in keys and key.endswith('군') and key[:-1]+'시' in keys:key=key[:-1]+'시'
        for s in ['남자','여자']:
            a=g.set_index('연령별')[s]
            if pd.isna(a.get('계',np.nan)):continue
            f=a.reindex(FIVE);o=a.reindex(OLD)
            assert f.notna().all(),(y,name,s,'missing age')
            assert abs(a['계']-f.sum()-o.fillna(0).sum())<0.5,(y,name,s,'age sum')
            rows.append({'year':y,'key':NFC(key),'sex':s,**{b:f[b+'세'] for b in BANDS[:-1]},'85+':o.fillna(0).sum()})
    nat=d[(d['행정구역별']=='전국')&(d['연령별']=='계')]
    audits.append({'year':y,'source_national':float(nat[['남자','여자']].sum().sum())})
P=pd.DataFrame(rows).groupby(['year','key','sex'],as_index=False)[BANDS].sum()
P=P[P.key.isin(keys)]
assert all(set(g.key)==keys for _,g in P.groupby('year'))
assert not P.duplicated(['year','key','sex']).any()
A=pd.DataFrame(audits).set_index('year');A['mapped_population']=P.groupby('year')[BANDS].sum().sum(axis=1);A['difference']=A.mapped_population-A.source_national
assert (A.difference==0).all(),A
assert not base.duplicated(['year','key']).any()
P=P.merge(base[['year','key','sigungu_cd']],on=['year','key'],validate='many_to_one')
assert P.sigungu_cd.notna().all()
P.to_csv(OUT/'TBD_population_sex_age_2011_2024_candidate.csv',index=False)
A.to_csv(OUT/'TBD_population_national_audit.csv')
unknown=[];nationals=[]
for y in range(2011,2026):
    path=Path(os.environ['ST_TBD_NATIONAL'])/f'{y}.json'
    a=pd.DataFrame(json.loads(path.read_text()))
    d=a[(a.C1_NM=='호흡기 결핵 (A15-A16)')&(a.ITM_ID=='T1')].copy();d['value']=pd.to_numeric(d.DT,errors='coerce')
    nationals.append(d)
    u=d[(d.C3_NM.str.contains('미상'))&(d.C2_NM=='계')]
    unknown.append({'year':y,'unknown_age_deaths':None if u.empty else float(u.value.sum())})
pd.concat(nationals).to_csv(OUT/'TBD_national_age_sex_source.csv',index=False)
report={'timestamp':subprocess.check_output(['date','+%F %T %Z'],text=True).strip(),'population_audit':A.reset_index().to_dict('records'),'unknown_age':unknown,'F0_pass':False,'E_created':False,'remaining':['2025 sex-age population code mapping','age unknown handling','constant boundary gate'],'cred':{'analysis_results_available':False}}
(OUT/'numbers_E_input_audit.json').write_text(json.dumps(report,ensure_ascii=False,indent=2))
print('POPULATION_INPUT_AUDIT_WRITTEN; E NOT_CREATED; F0 NOT_READY')
print(A.to_string())
D=pd.concat(nationals)
D['year']=D.PRD_DE.astype(int)
def ageband(x):
    a=x.replace(' ','')
    if a in ['0세','1-4세']:return '0-4'
    if a in ['85-89세','90세이상']:return '85+'
    if a.endswith('세') and a[:-1] in BANDS:return a[:-1]
    return None
D['band']=D.C3_NM.map(ageband)
D=D[D.year.between(2011,2024)&D.C2_NM.isin(['남자','여자'])]
known=D[D.band.notna()].groupby(['year','C2_NM','band']).value.sum().unstack()[BANDS]
total=D[D.C3_NM=='계'].set_index(['year','C2_NM']).value
unknown_s=D[D.C3_NM=='연령미상'].set_index(['year','C2_NM']).value
assert (known.sum(axis=1)+unknown_s.reindex(known.index)-total.reindex(known.index)).abs().max()==0
natpop=P.groupby(['year','sex'])[BANDS].sum()
known.index.names=['year','sex']
rate_known=known/natpop
total.index.names=['year','sex']
allocation_factor=total.reindex(known.index).to_numpy()/known.sum(axis=1).to_numpy()
rate_allocated=rate_known.mul(allocation_factor,axis=0)
counts=pd.read_csv(ROOT/'04_분석/TBD/gate/TBD_source_crosswalk_candidate.csv',dtype={'sigungu_cd':str})
counts=counts[counts.year.between(2011,2024)].copy()
e=[]
for (year,code),g in P.groupby(['year','sigungu_cd']):
    e_known=0.;e_allocated=0.;population=0.
    for _,r in g.iterrows():
        pv=r[BANDS].to_numpy(dtype=float)
        e_known+=float(pv@rate_known.loc[(year,r['sex'])].to_numpy())
        e_allocated+=float(pv@rate_allocated.loc[(year,r['sex'])].to_numpy())
        population+=float(pv.sum())
    e.append({'year':year,'sigungu_cd':code,'E_known_age':e_known,'E_std':e_allocated,'population':population})
E=counts.merge(pd.DataFrame(e),on=['year','sigungu_cd'],validate='one_to_one')
E['E_crude']=E.population*E.year.map(E.groupby('year').cases.sum()/E.groupby('year').population.sum())
assert (E[['E_std','E_known_age','E_crude','population']]>0).all().all()
assert np.isfinite(E[['E_std','E_known_age','E_crude']]).all().all()
assert (E.groupby('year').E_std.sum()-E.groupby('year').cases.sum()).abs().max()<1e-8
E['log_E']=np.log(E.E_std)
E.to_csv(OUT/'TBD_Estd_candidate_2011_2024.csv',index=False)
report['E_candidate_created']=True
report['E_candidate_years']=[int(E.year.min()),int(E.year.max())]
report['main_analysis_window_proposal']='2013-2024; excludes pre-Sejong proxy and partial establishment year; boundary audit remains'
C=E[E.year.between(2013,2024)].copy()
assert not C.mapping.str.contains('proxy').any()
assert C.groupby('year').sigungu_cd.nunique().eq(229).all()
C.to_csv(OUT/'TBD_Estd_candidate_2013_2024.csv',index=False)
report['boundary_compatible_candidate_years']=[2013,2024]
report['remaining']=['source-cell and covariate audit','verify boundary compatibility beyond code aliases','freeze prespecified analysis and sensitivities']
report['unknown_age_method']='National sex-specific proportional allocation; E_known_age retained for sensitivity'
(OUT/'numbers_E_input_audit.json').write_text(json.dumps(report,ensure_ascii=False,indent=2))
print('E_CANDIDATE_WRITTEN; F0 NOT_READY: covariate/source-cell/boundary gates remain')
