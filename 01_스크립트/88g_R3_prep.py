#!/usr/bin/env python3
# Part of the public analysis code for district markers of respiratory tuberculosis deaths in the Republic of Korea, 2011-2024 (MIT licence). See README.md.
import os, json
import numpy as np, pandas as pd
SK = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); L = f"{SK}/04_분석/TBD"; OUT = f"{L}/입력_민감도"; os.makedirs(OUT, exist_ok=True)
P = pd.read_csv(f"{L}/panel_TBD_std3.csv", encoding="utf-8-sig", dtype={"sigungu_cd": str}); cfg = json.load(open(f"{L}/config_TBD_std3.json", encoding="utf-8"))
HYP = cfg["sets_after_vif"]["S1_narrative_full"]; FORCED = cfg["forced"]; MAIN = HYP + FORCED; assert len(P) == 3200 and len(HYP) == 7 and P[MAIN].notna().all().all()
key = P[["year", "fbd_region"]]
S = key.assign(sido=P.sigungu_cd.str[:2]); S["sido_year"] = S.sido + "_" + S.year.astype(str); S.to_csv(f"{OUT}/S41_panel_sido.csv", index=False)
LAG = {}
for k in (1, 2):
    X = P[["year", "fbd_region"] + HYP].copy(); X["year"] += k; Q = key.merge(X, on=["year", "fbd_region"], how="left", validate="one_to_one"); Q.to_csv(f"{OUT}/S41_panel_lag{k}.csv", index=False)
    LAG[k] = Q[HYP].notna().all(axis=1).to_numpy()
t = [list(map(int, r.split())) for r in open(f"{L}/graph_593.graph") if r.strip()]; n = t[0][0]; A = np.zeros((n, n))
for r in t[1:]: assert len(r) == r[1] + 2; A[r[0] - 1, [j - 1 for j in r[2:]]] = 1
assert n == 229 and (A == A.T).all() and int(A.sum()) // 2 == 593
w, U = np.linalg.eigh(np.diag(A.sum(1)) - A); c0 = int((w < 1e-8).sum()); K = round(.1 * n); Bk = U[:, c0:c0 + K]; Ba = np.column_stack([np.ones(len(P)), Bk[P.area.to_numpy() - 1]])
np.seterr(all="ignore"); X = key.copy()
for v in MAIN:
    b, *_ = np.linalg.lstsq(Ba, P[v].to_numpy(), rcond=None); r = P[v].to_numpy() - Ba @ b; assert np.isfinite(r).all(); X[v] = (r - r.mean()) / r.std()
X.to_csv(f"{OUT}/S41_panel_splus.csv", index=False)
ext = {}
for v in HYP:
    q = P.groupby("year")[f"{v}_raw"]; a, b = q.transform(lambda s: s.quantile(.25)), q.transform(lambda s: s.quantile(.75)); i = b - a
    ext[v] = int((((P[f"{v}_raw"] < a - 5 * i) | (P[f"{v}_raw"] > b + 5 * i)) & (i > 0)).sum())
print("그래프 성분", c0, "Spatial+ 고유벡터", K, "| 사분위범위 5배를 벗어난 칸:", ext)

rows = []; seen = {}
def add(group, name, mask, vars_="주모형 12개", spec="주모형과 같음", tcode="기존 코드: 원래 번호", status="입력 준비됨", src="기존"):
    m = np.ones(len(P), bool) if mask is None else np.asarray(mask); d = P[m]; sig = (spec, vars_, tuple(d.index)) if spec == "주모형과 같음" else None
    same = seen.get(sig, "") if sig else ""
    if sig and not same: seen[sig] = name
    rows.append(dict(묶음=group, 분석=name, 출처=src, 변수=vars_, 사양=spec, 행수=len(d), 지역=d.area.nunique(), 남는_시간번호=",".join(map(str, sorted(d.time.unique()))), 현재_코드의_번호=tcode, 사양과_행이_같은_앞의_분석=same, 상태=status))
T, yr = None, P.year; RN = "기존 코드: 남은 연도를 1부터 다시 매김(결정 필요)"
add("주모형", "S3 주모형", T)
for s in sorted(S.sido.unique()): add("시도 제외(17)", f"F1_drop_sido_{s}", S.sido != s)
for y in range(2011, 2025): add("연도 제외(14)", f"F2_drop_year_{y}", yr != y, tcode="기존 코드: 1–13으로 다시 매김(결정 필요)")
for ty in ("II", "III", "IV"): add("시공간 상호작용(3)", f"KH_type{ty}", T, spec=f"KH {ty}", status="막힘: kh_check_panel은 3,206행이 아니면 멈춤(결정 필요)")
for nm, sp, st in (("X1_icar", "ICAR", ""), ("icar_besag", "ICAR", "X1과 같음, 세지 않음"), ("X2_nospatial", "공간항 없음", ""), ("no_spatial", "공간항 없음", "X2와 같음, 세지 않음"), ("iid_only", "공간 iid", ""), ("main_queen", "주모형과 같음", "실제로는 593변 주모형이므로 세지 않음"),
                   ("knn3", "KNN3", ""), ("knn4", "KNN4", ""), ("knn5", "KNN5", ""), ("pc_phi_flat", "phi 사전분포", ""), ("pc_relaxA", "PC 완화 A", ""), ("pc_relaxB", "PC 완화 B", ""), ("sens_s577", "queen 577변", "")):
    add("공간 구조·그래프·사전분포", nm, T, spec=sp, status=st or "입력 준비됨")
add("공간 구조·그래프·사전분포", "D1_spatial_plus", T, vars_="Spatial+ 잔차 12개", spec="Spatial+")
for nm, sp in (("C1_poisson_lognormal", "Poisson+관측 iid"), ("C2_rw2_year", "RW2"), ("C3_ar1_year", "AR1"), ("C4_sido_year_iid", "시도×연도 iid"), ("B3_smooth_forced", "성비 RW2 평활(성비 선형항은 뺌)")): add("시간 효과·우도·평활(5)", nm, T, spec=sp)
add("시차·기간", "E1_lag1", LAG[1], vars_="가설 7개는 1년 전 값, 통제 5개는 같은 해", spec="시차 1년", tcode=RN)
add("시차·기간", "E2_lag2", LAG[2], vars_="가설 7개는 2년 전 값, 통제 5개는 같은 해", spec="시차 2년", tcode=RN)
add("시차·기간", "E0_nolag_from2012(기존 정의)", yr >= 2012, tcode=RN, status="F2_drop_year_2011과 같음. lag1과 행이 다름(결정 필요)")
add("시차·기간", "E0_nolag_from2013(기존 정의)", yr >= 2013, tcode=RN, status="lag2와 행이 다름(결정 필요)")
add("시차·기간", "E0_lag1과 같은 행(추천)", LAG[1], src="추천", status="결정 필요")
add("시차·기간", "E0_lag2와 같은 행(추천)", LAG[2], src="추천", status="결정 필요")
for nm, r in (("odd", 1), ("even", 0)): add("시차·기간", f"H4_{nm}_years", yr % 2 == r, tcode="기존 코드: 1–7로 다시 매김(결정 필요)")
add("시차·기간", "sens_x2021", ~yr.isin([2020, 2021]), tcode="2011년=1 기준(10·11번이 빠짐), values 없음(결정 필요)")
for nm in ("sens_sage", "sens_sexE", "sens_sc"): add("기대수(3)", nm, T, spec=nm + ": E만 다름", status="입력 준비됨(E 재계산 일치)")
add("공변량 변경", "sens_s2", P.older_single_household_share.notna(), vars_="80세 이상 빼고 독거노인 포함(가설 8+통제 4)", spec="s2")
add("공변량 변경", "sens_sbl", T, vars_="주모형+일반수급자율", spec="sbl")
add("공변량 변경", "sens_sedu", T, vars_="주모형+졸업자 교육", spec="sedu")
add("공변량 변경", "sens_snotif", yr >= 2013, vars_="주모형+신고 SIR", spec="snotif", tcode="기존 코드: 2013년=1로 다시 매김", status="막힘: 공용 v2에 신고 SIR 없음")
add("공변량 변경", "F3_extreme_R7", T, spec="극단값 보간", status="끔: 지역 안 선형보간으로 바꾼 값을 씀(결정 필요)")
add("공변량 변경", "G1_kchs_ma3", T, status="끔: 입력이 주모형과 같아 세지 않음")
bx = P.fbd_region.str.contains("군위|세종|청주|부천"); z0 = P.loc[P.urban_population_share_raw == 0, "fbd_region"].unique()
add("지역 제외", "X5_boundary_excl", ~bx, tcode="원래 번호(사망만 NA, 해당 행은 남음)", status="결과만 NA로 바꿈(결정 필요)")
add("지역 제외", "X9_urban0_excl", ~P.fbd_region.isin(z0), tcode="원래 번호(사망만 NA, 해당 행은 남음)", status="결과만 NA로 바꿈(결정 필요)")
for c in ("hit_and_run_rate", "traffic_culture_index", "fires_per_10000"): add("음성대조", f"S3 음성대조 {c}", P[c].notna(), vars_=f"주모형+{c}", spec=f"NC {c}")
for k, (a, b) in cfg["rules"]["windows"].items(): add("구간", f"S4 {k}", yr.between(a, b), tcode="기존 코드: 구간마다 1부터 다시 매김(결정 필요)")
add("구간", "S4 구간×변수", T, spec="구간 상호작용"); add("구간", "S5 2020년 전후", T, spec="시기 상호작용"); add("보조", "S9 Type I", T, spec="Type I"); add("보조", "S7 다중우주(가설 7개의 부분집합 127개)", T, vars_="가설 부분집합+통제 5개", spec="다중우주")
add("보조", "X3 이원 중심화", T, vars_="가설 7개를 지역 간·지역 내로 나눔", spec="X3", status="지역마다 연도 수가 달라 기존 식을 검토해야 함(결정 필요)")
add("보조", "S41 2024년 조건부 점검", T, spec="2024년 사망만 NA", tcode="원래 번호(사망만 NA)", status="결과만 NA로 바꿈(결정 필요)")
add("보조", "bw_twoway·간결 모형·권역 기울기", T, spec="다중우주 강건 변수 사용", status="끔: 결과에 따라 변수가 바뀜")
add("보조", "H1_nco_PERIO", T, spec="비교 결과", status="막힘: 건수와 기대수를 확인하지 않음")
TB = "처리표"; jj = P.key.isin(["제주도|제주시", "제주도|서귀포시"]); assert jj.sum() == 28
gj = (P.sigungu_cd == P.loc[P.key.str.contains("공주시"), "sigungu_cd"].iloc[0]) & (yr == 2011); assert gj.sum() == 1
obs = P["ext__public_health_use_rate"].notna(); sj = (P.sigungu_cd == "29010") & yr.isin([2013, 2014])
add("처리표 2번", "재정자주도: 제주시·서귀포시 제외", ~jj, src=TB)
add("처리표 3번", "공주 2011년도 제외", ~gj, src=TB)
add("처리표 4번", "S1b(비만 추가)", T, vars_="주모형+비만", spec="S1b", src="기존 세트")
add("처리표 4번", "S1b에서 2019년 제외", yr != 2019, vars_="주모형+비만", spec="S1b", src=TB, tcode="새 분석(번호 결정 필요)")
add("처리표 5번", "보건기관 이용률 추가(조사한 11개 연도)", obs, vars_="주모형+보건기관", spec="보건기관", src=TB, tcode="새 분석(번호 결정 필요)", status="이 분석에서 적합한 적 없음(포함 여부 결정 필요)")
for nm, c, m in (("sedu, 2015–2020년만", "university_graduate_share", yr.between(2015, 2020)), ("sedu, 2015년 값 고정", "university_graduate_share_fixed2015", None), ("sedu, 「계」 기준", "university_level_share_incl_enrolled", None),
                 ("sedu, 각 과정 졸업자", "university_graduate_share_each", None), ("sedu, 세종 2013·2014년 제외", "university_graduate_share", ~sj)):
    add("처리표 7번·15번", nm, m, vars_=f"주모형+{c}", spec="교육 민감도", src=TB, tcode="새 분석(번호 결정 필요)" if "2020" in nm else "원래 번호")
add("처리표 8번", "s2, 2015–2024년만", yr >= 2015, vars_="80세 이상 빼고 독거노인 포함(가설 8+통제 4)", spec="s2", src=TB, tcode="새 분석(번호 결정 필요)", status="독거노인은 s2에만 들어감")
add("처리표 12번", "교통문화지수 빈 칸 제외", P.traffic_culture_index.notna(), vars_="주모형+traffic_culture_index", spec="NC traffic_culture_index", src=TB, status="위 음성대조와 같음, 세지 않음")
add("처리표 13번", "전체 수급률(2013–2024년)", P.total_recipient_rate_2013_2024.notna(), vars_="주모형+total_recipient_rate", spec="전체 수급률", src=TB, tcode="새 분석(번호 결정 필요)")
add("처리표 13번", "2015년 7월 제도 변화", T, vars_="정의되지 않음", spec="정의되지 않음", src=TB, status="막힘: 처리표에 분석 방법이 없음(결정 필요)")
R = pd.DataFrame(rows); R.to_csv(f"{L}/TBD_R3_민감도목록_행수.csv", index=False, encoding="utf-8-sig")
print(R[["분석", "행수", "지역", "사양과_행이_같은_앞의_분석", "상태"]].to_string()); print("도시지역 인구가 0인 지역:", list(z0), "| X5에서 NA가 되는 행", int(bx.sum()), "| 교육 보간·이월은 칸상태 파일 참고")
