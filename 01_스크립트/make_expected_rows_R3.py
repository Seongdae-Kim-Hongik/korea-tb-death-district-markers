#!/usr/bin/env python3
# Part of the public analysis code for district markers of respiratory tuberculosis deaths in the Republic of Korea, 2011-2024 (MIT licence). See README.md.
import os, re, hashlib, unicodedata as u
import numpy as np, pandas as pd, geopandas as gpd
SK = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); R3 = os.path.dirname(os.path.dirname(SK)); N = lambda s: re.sub(r"\s", "", u.normalize("NFC", str(s)))
V = pd.read_csv(os.path.join(os.environ.get("R3_INPUT", f"{R3}/01_입력"), "공용공변량_v2.csv"), dtype={"sigungu_cd": str}, encoding="utf-8-sig")
E = pd.read_csv(f"{SK}/02_패널/TBD_Estd3.csv", dtype={"sigungu_cd": str}, encoding="utf-8-sig", usecols=["sigungu_cd", "year"]); E["sigungu_cd"] = E.sigungu_cd.str.replace(r"\.0$", "", regex=True)
G = gpd.read_file(f"{SK}/00_shp/final.shp"); cd = G.sigungu_cd.astype(str).str.replace(r"\.0$", "", regex=True).tolist(); assert len(cd) == len(set(cd)) == 229
assert set(zip(E.sigungu_cd, E.year)) == set(zip(V.sigungu_cd, V.year)) and len(V) == 3206
V["area"] = V.sigungu_cd.map({c: i + 1 for i, c in enumerate(cd)}); assert V.area.notna().all(); V["area"] = V.area.astype(int)
B = (V.sigungu_cd.eq("29010") & V.year.isin([2011, 2012])) | (V.sigungu_cd.eq("33010") & V.year.isin([2011, 2012, 2013, 2014])); assert B.sum() == 6
ok = ~B; y = V.year; sd = V.sigungu_cd.str[:2]; nn = lambda c: V[c].notna(); base_keys = set(zip(V.sigungu_cd[ok], y[ok]))
lag = lambda k: pd.Series([(c, t - k) in base_keys for c, t in zip(V.sigungu_cd, y)], index=V.index)
code = lambda nm: V.loc[V.key.map(N).str.endswith("|" + nm), "sigungu_cd"].unique()
rows = []; masks = {}
def add(label, m, na=None):
    m = (ok & m).to_numpy(); d = V[m]; k = np.sort(d.area.to_numpy() * 10000 + d.year.to_numpy()); sha = hashlib.sha256(",".join(map(str, k)).encode()).hexdigest()
    assert label not in masks, label; masks[label] = frozenset(k.tolist())
    rows.append(dict(label=label, n_rows=len(d), n_case_na=0 if na is None else int((na & ok).sum()), sum_year=int(d.year.sum()), sum_area=int(d.area.sum()), key_sha=sha))
T = pd.Series(True, index=V.index)
VER = {v: T for v in ("std3", "s577", "sc", "sage", "sexE", "sbl", "sedu")}; VER["s2"] = nn("living_alone_elderly"); VER["x2021"] = ~y.isin([2020, 2021])
for v, m in VER.items():
    for s in ["S1_poisson", "S1_nbinomial"] + ["S2_" + k for k in ("S1_narrative_full", "S2_core", "S3_care_gap_deprivation", "S4_host_susceptibility", "S5_access", "S6_deprivation_risk", "S1b_obesity_sensitivity")] + ["S3_main"]: add(f"81|{v}|{s}", m)
    for c in ("hit_and_run_rate", "traffic_culture_index", "fires_per_10000"): add(f"81|{v}|NC_{c}", m & nn(c))
W = {"W1_2011-15": (2011, 2015), "W2_2016-19": (2016, 2019), "W3_2020-24": (2020, 2024)}
for w, (a, b) in W.items(): add(f"81|std3|S4_{w}", y.between(a, b)); add(f"85|std3|S4b_{w}", y.between(a, b))
for s in ("S4_interaction", "S5_covid", "S7", "S9_typeI"): add(f"81|std3|{s}", T)
for s in ("S1b_refit1", "S1b_refit2") + tuple("S1c_" + f for f in ("poisson", "nbinomial", "zeroinflatednbinomial1", "binomial", "betabinomial", "binomial_olre")): add(f"81R|std3|{s}", T)
for s in ("X0_main_fullprec", "X1_icar", "X2_nospatial", "X3_twoway"): add(f"88X|std3|{s}", T)
add("88X|std3|X5_boundary_excl", ~V.sigungu_cd.isin([c for n in ("군위군", "세종시", "청주시", "부천시") for c in code(n)]))
z = V.sigungu_cd[ok & V.urban_population_share.eq(0)].unique(); add("88X|std3|X9_urban0_excl", ~V.sigungu_cd.isin(z))
for s in ("C1_poisson_lognormal", "C2_rw2_year", "C3_ar1_year", "C4_sido_year_iid", "B3_smooth_forced", "D1_spatial_plus"): add(f"88g|std3|{s}", T)
for k in (1, 2): add(f"88g|std3|E{k}_lag{k}", lag(k)); add(f"88g|std3|E0_nolag_rows_lag{k}", lag(k))
for s in sorted(sd.unique()): add(f"88g|std3|F1_drop_sido_{s}", sd != s)
for t in range(2011, 2025): add(f"88g|std3|F2_drop_year_{t}", y != t)
add("88g|std3|H4_odd_years", y % 2 == 1); add("88g|std3|H4_even_years", y % 2 == 0); add("88g|std3|oos2024", T, na=y.eq(2024))
add("88h|std3|main", T); add("88F|std3|first_main", T)
for s in ("main_queen", "knn3", "knn4", "knn5", "icar_besag", "iid_only", "no_spatial", "pc_phi_flat", "pc_relaxA", "pc_relaxB", "KH_typeII", "KH_typeIII", "KH_typeIV") + tuple("review_" + r for r in ("principal", "forced_only", "no_spatial", "iid_district", "icar_district", "typeI_interaction")): add(f"88k|std3|{s}", T)
gj = code("공주시"); assert len(gj) == 1; X = "88T|std3|"
add(X + "T3_excl_gongju2011", ~(V.sigungu_cd.isin(gj) & y.eq(2011))); add(X + "T4_S1b_excl2019", y != 2019); add(X + "T5_public_health_11yr", nn("public_health_use_rate"))
add(X + "T7_sedu_2015_2020", y.between(2015, 2020))
for s in ("fixed2015", "incl_enrolled", "each"): add(X + "T7_sedu_" + s, T)
add(X + "T7_sedu_excl_sejong1314", ~(V.sigungu_cd.eq("29010") & y.isin([2013, 2014]))); add(X + "T8_s2_2015_2024", (y >= 2015) & nn("living_alone_elderly"))
add(X + "T13_total_recipient_2013_2024", nn("total_recipient_rate_2013_2024")); add(X + "T13_general_recipient_2016_2024", y >= 2016)
add(X + "H1_excl_ltch", T); add(X + "H2_2011_2020", y <= 2020); assert rows[-1]["n_rows"] == 229 * 10 - 6
H7 = ["ext__medical_aid1_per100k", "ext__diabetes_suspected_share", "current_smoking_rate", "high_risk_drinking_rate", "ext__prior_tb_share", "ext__general_hosp_per100k", "ext__ltc_hosp_per100k_65"]
F5 = ["urban_population_share", "physicians_per_1000", "sex_ratio", "fiscal_autonomy", "pop80_share"]; M12 = H7 + F5; S2V = ["older_single_household_share"] + H7 + F5[:4]
SV = {"sbl": M12 + ["general_recipient_rate"], "sedu": M12 + ["university_graduate_share"], "s2": S2V}; SE = "university_graduate_share"; vs = {}
for r in rows:
    s, v, m = r["label"].split("|")
    if s == "81" and m == "S3_main": vs[r["label"]] = SV.get(v, M12)
    elif s == "81" and m in ("S1_poisson", "S1_nbinomial"): vs[r["label"]] = S2V[8:] if v == "s2" else F5 + SV.get(v, M12)[12:]
    elif s == "81" and m.startswith("NC_"): vs[r["label"]] = SV.get(v, M12) + [m[3:]]
    elif s == "81" and (m.startswith("S4_W") or m == "S9_typeI"): vs[r["label"]] = M12
    elif s in ("81R", "85", "88F", "88h"): vs[r["label"]] = M12
    elif s == "88X" and m != "X3_twoway": vs[r["label"]] = M12
    elif s == "88g" and m != "B3_smooth_forced": vs[r["label"]] = M12
    elif s == "88k": vs[r["label"]] = F5 if m == "review_forced_only" else M12
TV = {"T3_excl_gongju2011": M12, "T4_S1b_excl2019": M12 + ["obesity_rate"], "T5_public_health_11yr": M12 + ["ext__public_health_use_rate"], "T7_sedu_2015_2020": M12 + [SE], "T7_sedu_fixed2015": M12 + [SE + "_fixed2015"],
      "T7_sedu_incl_enrolled": M12 + ["university_level_share_incl_enrolled"], "T7_sedu_each": M12 + [SE + "_each"], "T7_sedu_excl_sejong1314": M12 + [SE], "T8_s2_2015_2024": S2V, "T13_total_recipient_2013_2024": M12 + ["total_recipient_rate_2013_2024"],
      "T13_general_recipient_2016_2024": M12 + ["general_recipient_rate"], "H1_excl_ltch": H7[:6] + F5, "H2_2011_2020": M12}
for k, v in TV.items(): vs[X + k] = v
assert {r["label"] for r in rows if r["label"].startswith(X)} == {X + k for k in TV}; assert len(M12) == 12 and "ext__ltc_hosp_per100k_65" not in vs[X + "H1_excl_ltch"] and len(vs[X + "H1_excl_ltch"]) == 11
pd.DataFrame([dict(label=k, vars=";".join(v)) for k, v in vs.items()]).to_csv(f"{SK}/04_분석/TBD/expected_vars_R3.csv", index=False, encoding="utf-8", lineterminator="\n"); print("변수 목록을 검사하는 이름", len(vs))
R = pd.DataFrame(rows); assert R.label.is_unique and not R.label.str.startswith("VER_").any(); R.to_csv(f"{SK}/04_분석/TBD/expected_rows_R3.csv", index=False, encoding="utf-8", lineterminator="\n")
sig = R.assign(m=R.label.map(masks)).groupby(["n_rows", "n_case_na", "sum_year", "sum_area"]).m.nunique(); print("이름", len(R), "| 행 구성(행 집합) 종류", len(set(masks.values())), "| 합계 4개는 같지만 행 집합이 다른 묶음", int((sig > 1).sum()))
print("스크립트별 이름 수", R.label.str.split("|").str[0].value_counts(sort=False).to_dict()); print(R.groupby("n_rows").size().to_dict())
