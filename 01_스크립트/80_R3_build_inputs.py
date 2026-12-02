#!/usr/bin/env python3
# Part of the public analysis code for district markers of respiratory tuberculosis deaths in the Republic of Korea, 2011-2024 (MIT licence). See README.md.
import os, re, json, unicodedata as u
import numpy as np, pandas as pd
SK = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); R3 = os.path.dirname(os.path.dirname(SK)); L = f"{SK}/04_분석/TBD"; PAN = f"{SK}/02_패널"; INP = os.environ.get("R3_INPUT", f"{R3}/01_입력")
N = lambda s: re.sub(r"\s", "", u.normalize("NFC", str(s)))
TH = 10.0; YEARS = list(range(2011, 2025)); WIN = {"W1_2011-15": [2011, 2015], "W2_2016-19": [2016, 2019], "W3_2020-24": [2020, 2024]}
EXC = {("29010", 2011), ("29010", 2012), ("33010", 2011), ("33010", 2012), ("33010", 2013), ("33010", 2014)}
V = {
 "urban_population_share": ("urban_population_share", "forced", "Urban-zone population share (%)"),
 "physicians_per_1000": ("physicians_per_1000", "forced", "Physicians per 1000"),
 "sex_ratio": ("sex_ratio", "forced", "Sex ratio (men per 100 women)"),
 "fiscal_autonomy": ("fiscal_autonomy", "forced", "Fiscal autonomy (재정자주도, %)"),
 "pop80_share": ("pop80_share", "forced", "Population aged 80+ share (%)"),
 "older_single_household_share": ("living_alone_elderly", "candidate", "Older single-person households (%)"),
 "ext__medical_aid1_per100k": ("medical_aid1_per100k", "candidate", "Medical aid type 1 patients per 100k"),
 "ext__diabetes_suspected_share": ("diabetes_suspected_share", "candidate", "Suspected diabetes at screening (%)"),
 "current_smoking_rate": ("smoking_rate", "candidate", "Current smoking rate (SR %)"),
 "high_risk_drinking_rate": ("high_risk_drinking", "candidate", "High-risk drinking rate (SR %)"),
 "ext__prior_tb_share": ("prior_tb_share", "candidate", "Past TB at screening (%)"),
 "ext__general_hosp_per100k": ("general_hosp_per100k", "candidate", "General hospitals per 100k"),
 "ext__ltc_hosp_per100k_65": ("ltc_hosp_per100k_65", "candidate", "Long-term care hospitals per 100k aged 65+"),
 "obesity_rate": ("obesity_rate", "sensitivity", "Obesity rate (self-reported SR %)"),
 "general_recipient_rate": ("general_recipient_rate", "sensitivity", "General livelihood-security recipients (%)"),
 "total_recipient_rate_2013_2024": ("total_recipient_rate_2013_2024", "sensitivity", "All livelihood-security recipients, 2013-2024 (%)"),
 "university_graduate_share": ("university_graduate_share", "sensitivity", "University graduates (%)"),
 "university_level_share_incl_enrolled": ("university_level_share_incl_enrolled", "sensitivity", "University level incl. enrolled (%)"),
 "university_graduate_share_each": ("university_graduate_share_each", "sensitivity", "Graduates of each level only (%)"),
 "university_graduate_share_fixed2015": ("university_graduate_share_fixed2015", "sensitivity", "University graduates fixed at 2015 (%)"),
 "ext__public_health_use_rate": ("public_health_use_rate", "sensitivity", "Public health facility use (SR %)"),
 "ext__tb_suspected_screening": ("tb_suspected_screening", "sensitivity", "Suspected TB at screening (%)"),
 "hit_and_run_rate": ("hit_and_run_rate", "negative", "Hit-and-run crash share (%)"),
 "traffic_culture_index": ("traffic_culture_index", "negative", "Traffic culture index"),
 "fires_per_10000": ("fires_per_10000", "negative", "Fires per 10,000"),
}
FORCED = [k for k, v in V.items() if v[1] == "forced"]; CAND = [k for k, v in V.items() if v[1] == "candidate"]; NEG = [k for k, v in V.items() if v[1] == "negative"]
SETS = {"S1_narrative_full": CAND,
        "S2_core": ["older_single_household_share", "ext__medical_aid1_per100k", "current_smoking_rate", "ext__general_hosp_per100k"],
        "S3_care_gap_deprivation": ["older_single_household_share", "ext__medical_aid1_per100k", "ext__ltc_hosp_per100k_65"],
        "S4_host_susceptibility": ["ext__diabetes_suspected_share", "current_smoking_rate", "high_risk_drinking_rate", "ext__prior_tb_share"],
        "S5_access": ["ext__general_hosp_per100k", "ext__ltc_hosp_per100k_65"],
        "S6_deprivation_risk": ["ext__medical_aid1_per100k", "ext__diabetes_suspected_share", "current_smoking_rate", "high_risk_drinking_rate"],
        "S1b_obesity_sensitivity": CAND + ["obesity_rate"]}
VERS = {
 "std3": (FORCED, "E_std", [], "주모형 판"),
 "s577": (FORCED, "E_std", [], "민감도: 그래프만 queen 577변"),
 "s2": ([f for f in FORCED if f != "pop80_share"], "E_std", [], "민감도: 80세 이상 비율 없음"),
 "sc": (FORCED, "E_crude", [], "민감도: 비표준화 E"),
 "sage": (FORCED, "E_age", [], "민감도: 연령만 표준화한 E"),
 "sexE": (FORCED, "E_sex", [], "민감도: 성별만 표준화한 E"),
 "x2021": (FORCED, "E_std", [2020, 2021], "민감도: 2020–2021 제외"),
 "sbl": (FORCED + ["general_recipient_rate"], "E_std", [], "민감도: 일반수급자율 추가(기존: 수급률)"),
 "sedu": (FORCED + ["university_graduate_share"], "E_std", [], "민감도: 교육(졸업자 기준) 추가"),
}
BLOCKED = {"snotif": "공용 v2에 결핵 신고 SIR이 없음", "H1_nco_PERIO": "비교 결과(치주질환)의 건수와 기대수를 확인하지 않음"}

C = pd.read_csv(f"{INP}/공용공변량_v2.csv", dtype={"sigungu_cd": str}, encoding="utf-8-sig")
E = pd.read_csv(f"{PAN}/TBD_Estd3.csv", dtype={"sigungu_cd": str}, encoding="utf-8-sig"); E["sigungu_cd"] = E.sigungu_cd.str.replace(r"\.0$", "", regex=True)
IX = ["sigungu_cd", "year"]
for d in (C, E): assert len(d) == 3206 and not d.duplicated(IX).any() and d.sigungu_cd.nunique() == 229 and sorted(d.year.unique()) == YEARS
assert {(a, int(b)) for a, b in C.loc[C.excluded == 1, IX].itertuples(index=False)} == EXC, "제외 6칸이 확정 규칙과 다름"
D = E[IX + ["fbd_region", "offset", "cases", "E_std", "E_age", "E_sex", "E_crude"]].merge(C[IX + ["population", "excluded", "key"] + sorted({v[0] for v in V.values()})], on=IX, how="outer", indicator=True, validate="one_to_one")
assert (D._merge == "both").all() and len(D) == 3206; D = D.drop(columns="_merge"); D["fbd_region"] = D.fbd_region.map(N)
nm = D.loc[D.key.map(lambda s: N(s).replace("|", "")) != D.fbd_region, ["sigungu_cd", "fbd_region", "key"]].drop_duplicates(); print("이름이 달라 코드로 연결한 지역:", nm.values.tolist())
assert (D.offset - D.population).abs().max() < 0.5, "offset과 v2 인구가 다름"
for c in ("E_std", "E_age", "E_sex", "E_crude"): assert (D[c] > 0).all() and np.allclose(D.groupby("year")[c].sum(), D.groupby("year").cases.sum()), c
import geopandas as gpd
G = gpd.read_file(f"{SK}/00_shp/final.shp"); G["region"] = G.region.map(N); G["sigungu_cd"] = G.sigungu_cd.astype(str).str.replace(r"\.0$", "", regex=True)
assert len(G) == 229 and set(G.region) == set(D.fbd_region); order = {r: i + 1 for i, r in enumerate(G.region)}
gc = G.set_index("region").sigungu_cd; dc = D.drop_duplicates("fbd_region").set_index("fbd_region").sigungu_cd; print("지도 코드와 자료 코드가 다른 지역:", [(r, gc[r], dc[r]) for r in gc.index if gc[r] != dc[r]][:10])
D["area"] = D.fbd_region.map(order); D["time"] = D.year - 2010; D["sido_std"] = D.key.map(lambda s: N(s).split("|")[0]); D["sigungu"] = D.key.map(lambda s: N(s).split("|")[1])
D["window"] = D.year.map(lambda y: next(k for k, (a, b) in WIN.items() if a <= y <= b)); D["post"] = (D.year >= 2020).astype(int)
D = D.sort_values(["key", "year"]).reset_index(drop=True)

K = D.excluded == 0; assert int(K.sum()) == 3200; sc = []
for k, (col, role, lab) in V.items():
    x = D[col].astype(float); D[k + "_raw"] = x; s = x[K].dropna(); m, sd = float(s.mean()), float(s.std(ddof=0)); assert sd > 0, k
    D[k] = (x - m) / sd
    sc.append(dict(variable=k, v2_column=col, role=role, label_en=lab, n_scale=len(s), mean=m, sd=sd, min=float(s.min()), max=float(s.max()), n_NA_3200=int(x[K].isna().sum()), n_NA_3206=int(x.isna().sum())))
SC = pd.DataFrame(sc); SC.to_csv(f"{PAN}/TBD_R3_표준화기준_3200행.csv", index=False, encoding="utf-8-sig")
BASE = ["year", "time", "area", "key", "sigungu_cd", "sido_std", "sigungu", "fbd_region", "population", "offset", "cases", "excluded", "window", "post"]
COLS = [c for k in V for c in (k + "_raw", k)]
D[BASE + ["E_std", "E_age", "E_sex", "E_crude"] + COLS].to_csv(f"{PAN}/TBD_R3_전체3206행.csv", index=False, encoding="utf-8-sig")

def vif(X, cols):
    np.seterr(all="ignore")
    assert np.isfinite(X[cols].to_numpy(float)).all()
    M = X[cols].to_numpy(float); out = {}
    for j, c in enumerate(cols):
        A = np.column_stack([np.ones(len(M)), np.delete(M, j, 1)]); y = M[:, j]; b, *_ = np.linalg.lstsq(A, y, rcond=None)
        out[c] = 1 / max(1 - (1 - ((y - A @ b) ** 2).sum() / ((y - y.mean()) ** 2).sum()), 1e-12)
    assert np.isfinite(list(out.values())).all(); return pd.Series(out)
rowsV, rowsN = [], []
for ver, (forced, ecol, exy, note) in VERS.items():
    P = D[K & ~D.year.isin(exy)].copy(); P["E"] = P[ecol]; P["SIR"] = P.cases / P.E
    keep = forced + CAND; dropped = []; step = 0
    while True:
        step += 1; X = P.dropna(subset=keep); vt = vif(X, keep); inv = pd.Series(np.diag(np.linalg.inv(np.corrcoef(X[keep].to_numpy().T))), index=keep)
        assert np.allclose(vt, inv, rtol=1e-6), "VIF 검산이 다름"
        for c in keep: rowsV.append(dict(version=ver, step=step, n_rows=len(X), variable=c, role=V[c][1], forced=c in forced, vif=round(float(vt[c]), 4)))
        cd = vt[(vt > TH) & ~vt.index.isin(forced)]
        if cd.empty: break
        dv = cd.idxmax(); dropped.append((dv, round(float(cd.max()), 4), len(X))); keep.remove(dv)
    sets = {k: [v for v in vs if v not in [d[0] for d in dropped]] for k, vs in SETS.items()}
    over = {c: round(float(vt[c]), 3) for c in forced if vt[c] > TH}
    cfg = dict(tag="TBD", forced=forced, candidates=CAND, negative_controls=NEG, sets=SETS, sets_after_vif=sets, sensitivity_sets=["S1b_obesity_sensitivity"],
               sensitivity_only_vars=[k for k, v in V.items() if v[1] == "sensitivity" and k not in forced], version=ver, note=note, main_family_fixed="nbinomial",
               rules=dict(main_set="S1_narrative_full", vif_threshold=TH, vif_action="drop", waic_tol=4, cpo_fail_frac=0.05, multiverse_n=200, windows=WIN, covid_post_from=2020, years=[2011, 2024]),
               offset_E_column=ecol, offset_E_file="TBD_Estd3.csv", E_rescaled_to_rows=False, imputation="none", fixed_on="2026-11-30 R3 입력 준비. 정정 전 결과를 본 뒤 만들었으며 사전 지정이 아님")
    json.dump(cfg, open(f"{L}/config_TBD_{ver}.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    W = {k: [max(a, min(P.year)), b] for k, (a, b) in WIN.items()}
    if exy: W = {f"{k.split('_')[0]}_{min(y)}-{str(max(y))[2:]}" if [min(y), max(y)] != WIN[k] else k: [int(min(y)), int(max(y))] for k in WIN for y in [[v for v in sorted(P.year.unique()) if WIN[k][0] <= v <= WIN[k][1]]]}; P["window"] = P.year.map(lambda y: next(k for k, (a, b) in W.items() if a <= y <= b))
    info = dict(tag="TBD", version=ver, n_rows=int(len(P)), n_sgg=int(P.sigungu_cd.nunique()), n_years=int(P.year.nunique()), years_observed=[int(y) for y in sorted(P.year.unique())], exclude_years=exy, n_excluded_cells=6,
                total_cases=float(P.cases.sum()), total_E=float(P.E.sum()), total_offset=float(P.offset.sum()), vif_dropped=dropped, vif_forced_over=over, sets=sets, windows=W, covid_post_from=2020, offset_sensitivity=None,
                offset_E_column=ecol, n_imputed_total=0)
    json.dump(info, open(f"{L}/panel_INFO_TBD_{ver}.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    SC.assign(source_column=SC.v2_column, label_ko=SC.label_en, vif_final=SC.variable.map(vt), vif_dropped=SC.variable.isin([d[0] for d in dropped])).to_csv(f"{L}/panel_META_TBD_{ver}.csv", index=False, encoding="utf-8-sig")
    P[BASE + ["E", "E_crude", "SIR"] + COLS].to_csv(f"{L}/panel_TBD_{ver}.csv", index=False, encoding="utf-8-sig")
    main = [v for v in sets["S1_narrative_full"]] + forced
    for nm_, vs in [("주모형(S1)", main)] + [(f"S1+{n}", main + [n]) for n in NEG] + [(s, sets[s] + forced) for s in sets if s != "S1_narrative_full"]:
        rowsN.append(dict(version=ver, model=nm_, n_hyp=len([v for v in vs if v in CAND]), n_panel=len(P), n_fit=int(len(P.dropna(subset=vs))), NA_vars=";".join(f"{c}={int(P[c].isna().sum())}" for c in vs if P[c].isna().any())))
    print(f"[80R3] {ver}: 행 {len(P)} 지역 {P.sigungu_cd.nunique()} 연도 {P.year.nunique()} 사망 {P.cases.sum():.0f} E {P.E.sum():.3f} | VIF로 뺀 변수 {dropped} | 마지막 VIF 최대 {vt.idxmax()}={vt.max():.2f} | 강제통제>10 {over}")
VT = pd.DataFrame(rowsV); VT.to_csv(f"{L}/TBD_R3_VIF_단계별.csv", index=False, encoding="utf-8-sig")
pd.DataFrame(rowsN).to_csv(f"{L}/TBD_R3_모형별_행수_NA.csv", index=False, encoding="utf-8-sig")
json.dump(BLOCKED, open(f"{L}/TBD_R3_막은분석.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(VT[VT.version.eq("std3")].pivot(index="variable", columns="step", values="vif").round(2).to_string())
