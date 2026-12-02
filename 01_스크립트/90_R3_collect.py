#!/usr/bin/env python3
# Part of the public analysis code for district markers of respiratory tuberculosis deaths in the Republic of Korea, 2011-2024 (MIT licence). See README.md.
import os, sys, json, math, hashlib
import numpy as np, pandas as pd
SK = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); L = f"{SK}/04_분석/TBD"; R = f"{L}/results_std3"
SIDO = ["11", "21", "22", "23", "24", "25", "26", "29", "31", "32", "33", "34", "35", "36", "37", "38", "39"]
GROUPS = {
 "시도 제외": [(f"F1_drop_sido_{s}", f"results_std3/S41_part_F1_drop_sido_{s}.csv") for s in SIDO],
 "연도 제외": [(f"F2_drop_year_{y}", f"results_std3/S41_part_F2_drop_year_{y}.csv") for y in range(2011, 2025)],
 "시공간 상호작용": [(f"KH_type{t}", f"results_std3/S43_part_KH_type{t}.csv") for t in ("II", "III", "IV")],
 "공간 구조·그래프·사전분포": [("X1_icar", "results_std3/S60_extra_X1_icar.csv"), ("X2_nospatial", "results_std3/S60_extra_X2_nospatial.csv"), ("D1_spatial_plus", "results_std3/S41_part_D1_spatial_plus.csv"), ("sens_s577", "results_s577/S3_main_IRR.csv")]
   + [(k, f"results_std3/S43_part_{k}.csv") for k in ("iid_only", "knn3", "knn4", "knn5", "pc_phi_flat", "pc_relaxA", "pc_relaxB")],
 "시간 효과·우도·성비 평활": [(k, f"results_std3/S41_part_{k}.csv") for k in ("C1_poisson_lognormal", "C2_rw2_year", "C3_ar1_year", "C4_sido_year_iid", "B3_smooth_forced")],
 "시차·기간": [(k, f"results_std3/S41_part_{k}.csv") for k in ("E1_lag1", "E2_lag2", "H4_odd_years", "H4_even_years")] + [("sens_x2021", "results_x2021/S3_main_IRR.csv")],
 "기대수": [(f"sens_{v}", f"results_{v}/S3_main_IRR.csv") for v in ("sage", "sexE", "sc")],
 "공변량 변경": [(f"sens_{v}", f"results_{v}/S3_main_IRR.csv") for v in ("s2", "sbl", "sedu")],
 "지역 제외": [(k, f"results_std3/S60_extra_{k}.csv") for k in ("X5_boundary_excl", "X9_urban0_excl")],
}
ALT = pd.DataFrame([(g, a, f) for g, v in GROUPS.items() for a, f in v], columns=["묶음", "분석", "파일"]); assert len(ALT) == 63 and ALT["분석"].is_unique and ALT["파일"].is_unique
LIST = f"{L}/고정_대안목록_63개.csv"
if "--write-list" in sys.argv:
    assert not os.path.exists(LIST), "목록이 이미 있음(덮어쓰지 않음)"; ALT.to_csv(LIST, index=False, encoding="utf-8-sig"); print(ALT["묶음"].value_counts(sort=False).to_dict(), len(ALT)); sys.exit()
assert pd.read_csv(LIST, encoding="utf-8-sig").equals(ALT), "적합 전에 정한 목록과 다름"
TABLE = ["T3_excl_gongju2011", "T4_S1b_excl2019", "T5_public_health_11yr", "T7_sedu_2015_2020", "T7_sedu_fixed2015", "T7_sedu_incl_enrolled", "T7_sedu_each", "T7_sedu_excl_sejong1314", "T8_s2_2015_2024", "T13_total_recipient_2013_2024", "T13_general_recipient_2016_2024"]
HOSP = ["H1_excl_ltch", "H2_2011_2020"]
SEP = [f"results_std3/S62_table_{t}.csv" for t in TABLE + HOSP] + [f"results_std3/S41_part_E0_nolag_rows_lag{k}.csv" for k in (1, 2)]
OTHER = ["results_std3/" + f for f in ("S1_likelihood.csv", "S1c_likelihood5.csv", "S1c_likelihood5_coef.csv", "S3_main_IRR.csv", "S3_main_fit.csv", "S3_negcontrol.csv", "S4_window_IRR.csv", "S4_interaction.csv", "S5_covid.csv", "S7_multiverse_results.csv", "S7_multiverse_summary.csv",
         "S9_typeI_IRR.csv", "S60_extra_X0_main_fullprec.csv", "S60_extra_X3_twoway.csv", "S60_P1_moran_constant.csv", "S41_oos2024.csv", "S42_ppc.csv", "S42_variance_partition.csv")] + ["HM_setcompare_TBD_std3.csv", "HM_setcompare_IRR_TBD_std3.csv"]
miss = [f for f in list(ALT["파일"]) + SEP + OTHER if not os.path.exists(f"{L}/{f}")]
if miss: sys.exit("결과가 없는 파일이 있어 멈춤(" + str(len(miss)) + "개): " + ", ".join(miss))
cfg = json.load(open(f"{L}/config_TBD_std3.json", encoding="utf-8")); HYP = cfg["sets_after_vif"]["S1_narrative_full"]; MAIN = HYP + cfg["forced"]; assert len(HYP) == 7
SD = f"{L}/실행상태"; RESUME = os.path.exists(f"{SD}/재개시작.txt"); SHA = lambda b: hashlib.sha256(b).hexdigest()
FAIL1 = "81R|std3|S1c_betabinomial"; REFIT = ["81R|std3|S1c_" + x for x in ("poisson", "nbinomial", "zeroinflatednbinomial1", "binomial", "binomial_olre")]; NPRE = 259
if os.path.exists(f"{SD}/적합중.txt") or (not RESUME and os.path.exists(f"{SD}/실패기록.csv")): sys.exit("실패 기록이나 끝나지 않은 적합 표시가 있어 멈춤")
if RESUME:
    if os.path.exists(f"{SD}/재개종료.txt"): sys.exit("재개: 이미 끝났거나 멈춘 재개라 멈춤")
    if not os.path.exists(f"{SD}/실패기록.csv") or SHA(open(f"{SD}/실패기록.csv", "rb").read()) != "692b1100776a782a89ab304e8aff50ddefb2f778d4c054e4804c36190619b0bf": sys.exit("재개: 실패 기록이 없거나 기록된 1건과 다름")
    if SHA(open(f"{SD}/적합상태.csv", "rb").read()[:33390]) != "38ce75b90deb5fc96cca58ba9431f84d538c6d253968d6b3dde3be18d8df3726": sys.exit("재개: 멈출 때까지의 적합상태 기록이 달라짐")
ST = pd.read_csv(f"{L}/실행상태/적합상태.csv"); EX = pd.read_csv(f"{L}/expected_rows_R3.csv").set_index("label"); cnt = ST.label.value_counts(); want = pd.Series(1, index=EX.index); want["81|std3|S7"] = 127
if RESUME: want[REFIT] = 2
bad = [k for k in sorted(set(want.index) | set(cnt.index)) if want.get(k, 0) != cnt.get(k, 0)]
if bad: sys.exit(f"적합 기록의 이름이나 횟수가 예상과 다름({len(bad)}개): " + ", ".join(bad[:10]))
B = ST[~(ST.result_is_inla.astype(str).str.upper().eq("TRUE") & ST.ok.astype(str).str.upper().eq("TRUE") & ST.mode_status.eq(0) & ST.threads_option.eq("1:1") & ST.threads_used.eq("1:1") & ST.fixed_missing.eq(0) & ST.fixed_nonfinite.eq(0) & ST.n_rows.eq(ST.label.map(EX.n_rows)))]
if RESUME:
    PRE, NEW = ST.iloc[:NPRE], ST.iloc[NPRE:]; x = ST[ST.label.eq(FAIL1)]; OLD = PRE.label.value_counts()
    if not (len(x) == 1 and x.index[0] < NPRE and x.family.iloc[0] == "betabinomial" and str(x.result_is_inla.iloc[0]).upper() == "FALSE" and str(x.error.iloc[0]).upper() == "TRUE" and x.n_rows.iloc[0] == 3200): sys.exit("재개: 실패한 베타이항 기록이 기록된 1건과 다름")
    rest = set(EX.index) - set(PRE.label)
    if not (NEW.label.tolist()[:5] == REFIT and all(OLD.get(k, 0) == 1 for k in REFIT) and set(NEW.label.iloc[5:]) == rest and len(NEW) == 5 + len(rest)): sys.exit("재개: 다시 적합한 5건이나 새로 적합한 모형이 예상과 다름")
    B = B.drop(x.index)
if len(B): sys.exit(f"성공하지 않은 적합이 있어 멈춤({len(B)}건): " + ", ".join(B.label.unique()[:10]))
def rd(f, need):
    d = pd.read_csv(f"{L}/{f}"); assert d["cov"].is_unique and set(need) <= set(d["cov"]), (f, "변수가 빠짐"); d = d.set_index("cov").loc[need]
    d["cred"] = d["cred"].astype(str).str.upper().map({"TRUE": True, "FALSE": False}); assert d.cred.notna().all() and np.isfinite(d[["IRR", "lo", "hi"]].to_numpy(float)).all() and (d.lo > 0).all(), (f, "값이 유한하지 않음"); return d
M = rd("results_std3/S3_main_IRR.csv", MAIN); S7 = pd.read_csv(f"{R}/S7_multiverse_summary.csv").set_index("cov"); RS = pd.read_csv(f"{R}/S7_multiverse_results.csv")
assert RS.spec.nunique() == 127 and set(S7.index) == set(HYP) and (S7.n_specs == 64).all() and not RS.duplicated(["spec", "cov"]).any(), "다중우주가 127개(변수마다 64개)가 아님"
for f in SEP: assert np.isfinite(pd.read_csv(f"{L}/{f}")[["IRR", "lo", "hi"]].to_numpy(float)).all(), f
for t, need, nr in (("H1_excl_ltch", [v for v in MAIN if v != "ext__ltc_hosp_per100k_65"], 3200), ("H2_2011_2020", MAIN, 2284)):
    h = pd.read_csv(f"{L}/results_std3/S62_table_{t}.csv"); assert h["cov"].tolist() == need and (h.n_obs == nr).all() and not h.counted_as_alternative.astype(str).str.upper().eq("TRUE").any(), (t, "변수나 행 수가 다름")
nc = pd.read_csv(f"{R}/S3_negcontrol.csv"); assert dict(zip(nc["cov"], nc.n_obs)) == {"hit_and_run_rate": 3200, "traffic_culture_index": 3157, "fires_per_10000": 3200}, "음성대조의 변수나 행 수가 다름"
lik = pd.read_csv(f"{R}/S1c_likelihood5.csv"); FAM = ["poisson", "nbinomial", "zeroinflatednbinomial1", "binomial", "betabinomial", "binomial_olre"]; bb = lik.family.eq("betabinomial") & RESUME
assert lik.family.tolist() == FAM and np.isfinite(lik.loc[~bb, ["WAIC", "DIC"]].to_numpy(float)).all() and lik.loc[~bb, "status"].eq("적합 성공").all(), "우도 비교 6개가 모두 있지 않음"
assert lik.loc[bb, ["WAIC", "DIC"]].isna().all(axis=None) and lik.loc[bb, "status"].eq("INLA 프로그램 오류로 적합 실패").all(), "베타이항 실패 표시가 다름"
lc = pd.read_csv(f"{R}/S1c_likelihood5_coef.csv"); assert lc.groupby("model")["cov"].apply(lambda s: sorted(s) == sorted(MAIN)).all() and set(lc.model) == set(lik.family[~bb]) and len(lc) == len(MAIN) * int((~bb).sum()) and np.isfinite(lc[["est", "lo", "hi"]].to_numpy(float)).all(), "우도 비교 계수의 모형이나 변수가 다름"
X = {r["분석"]: rd(r["파일"], HYP) for _, r in ALT.iterrows()}; out = []
for v in HYP:
    s = np.sign(math.log(M.IRR[v])); k = sum(bool(d.cred[v]) and np.sign(math.log(d.IRR[v])) == s for d in X.values()); frac = k / len(ALT)
    b = RS[RS["cov"] == v]; cr = b.cred.astype(str).str.upper().eq("TRUE").mean(); sg = (np.sign(np.log(b.IRR)) == s).mean(); mvok = cr >= .75 and sg >= .95
    out.append(dict(cov=v, IRR=M.IRR[v], lo=M.lo[v], hi=M.hi[v], cred_main=bool(M.cred[v]), mv_cred_frac=cr, mv_sign_agree=sg, n_alt=len(ALT), n_alt_cred_same=k, alt_frac=frac, verdict="무연관" if not M.cred[v] else "강건" if mvok and frac >= .80 else "부분"))
if RESUME:
    ok = ST.result_is_inla.astype(str).str.upper().eq("TRUE")
    CR = [("예상 이름", len(want), ""), ("전체 적합 시도(safe의 자동 재시도는 세지 않음)", len(ST), "첫 적합 1건 포함"), ("멈출 때까지의 시도", len(PRE), "실패 1건 포함"), ("재개에서 새로 부른 적합", len(NEW), "다시 적합한 모형과 처음 적합한 모형"),
          ("다시 적합(멈춘 실행에서 성공했지만 저장되지 않은 비교 모형)", int(NEW.label.isin(REFIT).sum()), "; ".join(NEW.label[NEW.label.isin(REFIT)])), ("재개에서 처음 적합한 모형", int((~NEW.label.isin(PRE.label)).sum()), ""),
          ("실패(INLA 프로그램 오류, 다시 적합하지 않음)", int((~ok).sum()), "; ".join(ST.label[~ok])), ("성공", int(ok.sum()), ""), ("재개의 베타이항 호출", int(NEW.label.eq(FAIL1).sum()), "")]
    pd.DataFrame(CR, columns=["항목", "수", "내용"]).to_csv(f"{L}/S90_R3_완료기록.csv", index=False, encoding="utf-8-sig")
T = pd.DataFrame(out); T.to_csv(f"{L}/S90_R3_강건성.csv", index=False, encoding="utf-8-sig")
pd.concat([pd.read_csv(f"{L}/{f}") for f in SEP]).to_csv(f"{L}/S90_R3_따로보고하는분석.csv", index=False, encoding="utf-8-sig")
pd.concat([d.reset_index()[["cov", "IRR", "lo", "hi", "cred"]].assign(분석=a) for a, d in X.items()]).to_csv(f"{L}/S90_R3_대안63개_추정치.csv", index=False, encoding="utf-8-sig"); print(T.to_string())
