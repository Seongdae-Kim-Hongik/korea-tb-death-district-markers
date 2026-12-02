#!/usr/bin/env python3
# Part of the public analysis code for district markers of respiratory tuberculosis deaths in the Republic of Korea, 2011-2024 (MIT licence). See README.md.
import os, json, sqlite3, unicodedata, shutil
import numpy as np, pandas as pd
NFC = lambda s: unicodedata.normalize("NFC", str(s).strip())
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); PAN = os.path.join(ROOT, "02_패널")
HW = os.environ["ST_PROJECT"]; DB = os.environ["ST_REF_DATASET"]; L = os.path.join(ROOT, "04_분석", "TBD"); GE = os.path.join(L, "gate", "E")
KD = os.path.join(HW, "01_데이터", "KOSIS_인구2025"); os.makedirs(KD, exist_ok=True)
for f in ["DT_1B04005N_202412.csv", "DT_1B04005N_202512.csv"]:
    src = os.path.join(os.environ["ST_KOSIS_POP2025"], f)
    if not os.path.exists(os.path.join(KD, f)): shutil.copyfile(src, os.path.join(KD, f))
BANDS = [f"{x}-{x+4}" for x in range(0, 85, 5)] + ["85+"]
con = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
base = pd.read_sql("select year, key, fbd_region, sigungu_cd from region_year", con); con.close()
for c in ["key", "fbd_region"]: base[c] = base[c].map(NFC)
base["sigungu_cd"] = base.sigungu_cd.astype(str).str.replace(r"\.0$", "", regex=True)
assert base.groupby("year").sigungu_cd.nunique().eq(229).all() and set(base.year) == set(range(2011, 2026))
P = pd.read_csv(os.path.join(GE, "TBD_population_sex_age_2011_2024_candidate.csv"), dtype={"sigungu_cd": str}); P["sex"] = P.sex.map({"남자": "M", "여자": "F"})
assert P.groupby("year").sigungu_cd.nunique().eq(229).all()
def kosis(ym):
    K = pd.read_csv(os.path.join(KD, f"DT_1B04005N_{ym}.csv"), dtype=str, encoding="utf-8-sig"); K = K[(K.C1.str.len() == 5) & (K.C2 != "0")].copy()
    lo = K.C2_NM.str.extract(r"^(\d+)")[0].astype(int); K["band"] = [BANDS[min(v // 5, 17)] for v in lo]; K["sex"] = K.ITM_ID.map({"T3": "M", "T4": "F"})
    K = K[K.sex.notna()]; K["v"] = pd.to_numeric(K.DT); return K.groupby(["C1", "C1_NM", "sex", "band"], as_index=False).v.sum()
K24, K25 = kosis("202412"), kosis("202512")
cols = [(s, b) for s in ["F", "M"] for b in BANDS]
a24 = P[P.year == 2024].melt(id_vars=["sigungu_cd", "sex"], value_vars=BANDS, var_name="band").pivot_table(index="sigungu_cd", columns=["sex", "band"], values="value")[cols]
k24 = K24.pivot_table(index=["C1", "C1_NM"], columns=["sex", "band"], values="v")[cols]
sig = {}
for ix, r in zip(k24.index, k24.values.astype(np.int64)): sig.setdefault(tuple(r), []).append(ix)
CW = []
for sc, r in zip(a24.index, a24.values.astype(np.int64)):
    hit = sig.get(tuple(r)); assert hit is not None and len(hit) == 1, (sc, hit); CW.append((sc, hit[0][0], hit[0][1]))
CW = pd.DataFrame(CW, columns=["sigungu_cd", "kosis_C1", "kosis_C1_NM"]); assert CW.kosis_C1.nunique() == 229
CW.to_csv(os.path.join(GE, "E_kosis대응_2025_TBD.csv"), index=False, encoding="utf-8-sig")
P25 = K25.merge(CW, left_on=["C1", "C1_NM"], right_on=["kosis_C1", "kosis_C1_NM"]).pivot_table(index=["sigungu_cd", "sex"], columns="band", values="v")[BANDS].reset_index(); P25["year"] = 2025
assert len(P25) == 229 * 2
k25nat = K25[~K25.C1.isin(CW.kosis_C1)].shape[0]
P = pd.concat([P[["year", "sigungu_cd", "sex"] + BANDS], P25[["year", "sigungu_cd", "sex"] + BANDS]], ignore_index=True)
assert P.groupby("year").sigungu_cd.nunique().eq(229).all() and not P.duplicated(["year", "sigungu_cd", "sex"]).any()
def band(x):
    a = x.replace(" ", "")
    if a in ["0세", "1-4세"]: return "0-4"
    if a in ["85-89세", "90세이상"]: return "85+"
    if a.endswith("세") and a[:-1] in BANDS: return a[:-1]
    return None
N = []
for y in range(2011, 2026):
    a = pd.DataFrame(json.load(open(os.path.join(os.environ["ST_TBD_NATIONAL"], f"{y}.json"))))
    d = a[(a.C1_NM == "호흡기 결핵 (A15-A16)") & (a.ITM_ID == "T1") & a.C2_NM.isin(["남자", "여자"])].copy(); d["year"] = y
    d["value"] = pd.to_numeric(d.DT, errors="coerce"); d["sex"] = d.C2_NM.map({"남자": "M", "여자": "F"}); N.append(d)
N = pd.concat(N); N["band"] = N.C3_NM.map(band)
known = N[N.band.notna()].groupby(["year", "sex", "band"]).value.sum().unstack()[BANDS]
total = N[N.C3_NM == "계"].set_index(["year", "sex"]).value
unk = N[N.C3_NM == "연령미상"].set_index(["year", "sex"]).value.reindex(known.index).fillna(0)
assert (known.sum(1) + unk - total.reindex(known.index)).abs().max() == 0
cases = pd.read_csv(os.path.join(L, "gate", "TBD_source_crosswalk_candidate.csv"), dtype={"sigungu_cd": str})
assert (cases.groupby("year").cases.sum() - total.groupby(level=0).sum()).abs().max() == 0, "시군구 분자 합 ≠ 전국 성별 합"
natpop = P.groupby(["year", "sex"])[BANDS].sum()
r_known = known / natpop; r_std = r_known.mul(total.reindex(known.index) / known.sum(1), axis=0)
_RT = known.rename_axis(columns="band").stack().rename("k").reset_index().merge(natpop.rename_axis(columns="band").stack().rename("n").reset_index(), on=["year", "sex", "band"]); _RT.to_csv(os.path.join(GE, "E_전국율_TBD.csv"), index=False, encoding="utf-8-sig")
kA = known.groupby(level=0).sum(); nA = natpop.groupby(level=0).sum(); r_age = (kA / nA).mul(total.groupby(level=0).sum() / kA.sum(1), axis=0)
crude = total.groupby(level=0).sum() / nA.sum(1)
rows = []
for (y, sc), g in P.groupby(["year", "sigungu_cd"]):
    pv = {s: g[g.sex == s][BANDS].to_numpy(float)[0] for s in ["M", "F"]}
    rows.append(dict(year=y, sigungu_cd=sc, offset=float(pv["M"].sum() + pv["F"].sum()),
        E_std=sum(float(pv[s] @ r_std.loc[(y, s)].to_numpy()) for s in pv), E_known=sum(float(pv[s] @ r_known.loc[(y, s)].to_numpy()) for s in pv),
        E_age=float((pv["M"] + pv["F"]) @ r_age.loc[y].to_numpy()), E_crude=float((pv["M"].sum() + pv["F"].sum()) * crude.loc[y]),
        E_fix2015=sum(float(pv[s] @ r_std.loc[(2015, s)].to_numpy()) for s in pv),
        pop65_share=float(sum(pv[s][13:].sum() for s in pv) / (pv["M"].sum() + pv["F"].sum()))))
E = pd.DataFrame(rows).merge(cases[["year", "sigungu_cd", "cases"]], on=["year", "sigungu_cd"], validate="one_to_one").merge(base, on=["year", "sigungu_cd"], validate="one_to_one")
assert len(E) == 229 * 15 and (E[["E_std", "E_known", "E_age", "E_crude", "E_fix2015", "offset"]] > 0).all().all() and (E.cases % 1 == 0).all()
S = E.groupby("year")[["cases", "E_std", "E_known", "E_age", "E_crude", "E_fix2015", "offset"]].sum()
assert (S.E_std - S.cases).abs().max() < 1e-6 and (S.E_age - S.cases).abs().max() < 1e-6 and (S.E_crude - S.cases).abs().max() < 1e-6
S.to_csv(os.path.join(GE, "E_연도합_TBD.csv"), encoding="utf-8-sig")
E = E[["year", "fbd_region", "key", "sigungu_cd", "offset", "cases", "E_std", "E_known", "E_age", "E_crude", "E_fix2015", "pop65_share"]].sort_values(["year", "fbd_region"])
E.to_csv(os.path.join(PAN, "TBD_Estd3.csv"), index=False, encoding="utf-8-sig")
E["SIR"] = E.cases / E.E_std
print(S.round(1).to_string()); print("SIR 범위", E.SIR.min().round(3), E.SIR.max().round(3), "· 0건 칸", int((E.cases == 0).sum()), "/", len(E), "· 2025 KOSIS 미사용 행", k25nat)
