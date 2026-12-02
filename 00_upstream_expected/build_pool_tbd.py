#!/usr/bin/env python3
# Part of the public analysis code for district markers of respiratory tuberculosis deaths in the Republic of Korea, 2011-2024 (MIT licence). See README.md.
import os, json, sqlite3, hashlib, subprocess
from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parents[4]
DB=Path(os.environ['DB'])
RAW=Path(os.environ['ST_TBD_SOURCE'])
OUT=Path(__file__).resolve().parent/'gate'; OUT.mkdir(parents=True, exist_ok=True)
con=sqlite3.connect(f'file:{DB}?mode=ro',uri=True)
assert con.execute('pragma quick_check').fetchone()[0]=='ok'
base=pd.read_sql('select year,sigungu_cd,key from region_year',con)
d=pd.read_csv(RAW,dtype=str)
assert set(d.C1_NM)=={'호흡기 결핵 (A15-A16)'}
d=d[(d.ITM_ID=='T1')&(d.C3=='0')].copy()
d['year']=d.PRD_DE.astype(int);d['value']=pd.to_numeric(d.DT,errors='coerce')
assert not d.duplicated(['year','C2']).any()
valid=d[d.value.notna()].set_index(['year','C2'])
rows=[];missing=[]
for r in base.itertuples():
    code=r.sigungu_cd;codes=[code];reason='stable code'
    if code=='33010':
        codes=['33010','33310'] if r.year<2014 else ['33040'];reason='Cheongju and Cheongwon aggregation'
    elif code=='23030' and r.year>=2018:codes=['23090'];reason='Michuhol code change'
    elif code=='31280' and r.year<2013:codes=['31320'];reason='Yeoju promotion'
    elif code=='34080' and r.year<2012:codes=['34390'];reason='Dangjin promotion'
    elif code=='29010' and r.year<2012:codes=['34320'];reason='Yeongi proxy; boundary sensitivity required'
    elif code=='37310' and r.year>=2023:codes=['22520'];reason='Gunwi transfer'
    elif r.year>=2023 and (r.year,code) not in valid.index and r.key.endswith('군'):
        codes=[str(int(code)+200)];reason='county code change; source name validated'
    try:
        z=[valid.loc[(r.year,k)] for k in codes]
        if reason.startswith('county'):assert all(v.C2_NM==r.key.split('|')[-1] for v in z)
        value=sum(v.value for v in z)
        assert value>=0 and float(value).is_integer()
        rows.append(dict(year=r.year,sigungu_cd=code,key=r.key,cases=value,source_codes='+'.join(codes),mapping=reason))
    except KeyError:missing.append(dict(year=r.year,sigungu_cd=code,codes=codes))
assert not missing,missing
result=pd.DataFrame(rows)
national=d[d.C2=='00'].set_index('year').value
sums=result.groupby('year').cases.sum()
check=pd.DataFrame({'mapped_sum':sums,'national':national.reindex(sums.index)})
check['difference']=check.mapped_sum-check.national
assert (check.difference==0).all(),check
assert not result.duplicated(['year','sigungu_cd']).any()
result.to_csv(OUT/'TBD_source_crosswalk_candidate.csv',index=False)
report={'timestamp':subprocess.check_output(['date','+%F %T %Z'],text=True).strip(),
 'source':str(RAW),'source_sha256':hashlib.sha256(RAW.read_bytes()).hexdigest(),
 'rows':len(result),'year_sums':check.reset_index().to_dict('records'),
 'source_code_gate':True,'boundary_geometry_gate':False,'population_E_gate':False,
 'F0_pass':False,'cred':{'analysis_results_available':False},
 'limitations':['Code/annual sum checks do not establish constant spatial boundaries.',
 'Pre-Sejong Yeongi is a proxy requiring boundary exclusion sensitivity.',
 'Population and sex-age E have not been rebuilt.']}
(OUT/'numbers_n1_crosswalk.json').write_text(json.dumps(report,ensure_ascii=False,indent=2))
print('SOURCE_CODE_GATE PASS; F0 NOT_READY (boundary, population and E gates remain)')

variables = ['walking_practice_rate','moderate_pa_rate',
 'public_sports_facilities_per_100k','village_sports_facilities_per_100k',
 'urban_population_share','physicians_per_1000','sex_ratio','fiscal_independence',
 'pop80_share','basic_livelihood_rate','tertiary_educated_share',
 'older_single_household_share','current_smoking_rate','obesity_rate',
 'hit_and_run_rate','traffic_culture_index','fires_per_10000']
cols=','.join('"'+v+'_raw"' for v in variables)
D=pd.read_sql('select tag,year,sigungu_cd,'+cols+' from disease_panel where year between 2011 and 2024',con)
assert not D.duplicated(['tag','year','sigungu_cd']).any()
P=base[base.year.between(2011,2024)].copy(); audit=[]
for v in variables:
    col=v+'_raw'
    counts=D.groupby('tag')[col].count()
    tags=[t for t in counts[counts==len(P)].index if not (v=='public_sports_facilities_per_100k' and t=='BRCA')]
    assert tags,('no complete donor definition',v)
    W=D[D.tag.isin(tags)].pivot(index=['year','sigungu_cd'],columns='tag',values=col)
    spread=float((W.max(axis=1)-W.min(axis=1)).abs().max())
    assert spread<1e-9,(v,spread)
    P=P.merge(W.iloc[:,0].rename(v).reset_index(),on=['year','sigungu_cd'],validate='one_to_one')
    audit.append({'variable':v,'donor_tags':tags,'maximum_cross_tag_difference':spread,
                  'missing_cells':int(P[v].isna().sum()),'source_cell_gate':False})
P.to_csv(OUT/'TBD_covariate_raw_candidate.csv',index=False)
(OUT/'numbers_covariate_input_audit.json').write_text(json.dumps({
 'timestamp':subprocess.check_output(['date','+%F %T %Z'],text=True).strip(),
 'rows':len(P),'variables':audit,'F0_pass':False,
 'cred':{'analysis_results_available':False},
 'remaining':['village facility original-sheet corrections','source-cell provenance and interpolation audit',
              'boundary-compatible analysis window','prespecified sets and sensitivity design']},ensure_ascii=False,indent=2))
con.close()
print('COVARIATE_DEFINITION_CONSISTENCY PASS; SOURCE_CELL_GATE NOT_READY')
