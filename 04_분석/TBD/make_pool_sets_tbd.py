#!/usr/bin/env python3
# Part of the public analysis code for district-level respiratory tuberculosis mortality in Korea, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
import os, json, hashlib
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); PAN = os.path.join(ROOT, "02_패널")
POOL = "EXT_canonical_pool_TBD.csv"
P = pd.read_csv(os.path.join(PAN, POOL), encoding="utf-8-sig"); assert len(P) == 229 * 14 and P.notna().all().all()
FORCED = ["urban_population_share", "physicians_per_1000", "sex_ratio", "fiscal_independence", "pop80_share"]
NEG = ["hit_and_run_rate", "traffic_culture_index", "fires_per_10000"]
SENS = ["basic_livelihood_rate", "tertiary_educated_share", "public_health_use_rate", "tb_suspected_screening", "tb_notif_sir"]
HYP = ["living_alone_elderly", "medical_aid1_per100k", "diabetes_suspected_share", "smoking_rate", "high_risk_drinking", "prior_tb_share", "general_hosp_per100k", "ltc_hosp_per100k_65"]
X = lambda L: ["ext__" + v for v in L]; XK = lambda v: "ext__" + v
EXPECT = {
 "living_alone_elderly": "+ (독거노인 가구 비율: 돌봄 공백 → 증상 인지·진단 지연 → 진단 시 진행·사망 증가)",
 "medical_aid1_per100k": "+ (의료급여 1종 진료실인원 10만 명당: 박탈·영양·동반질환 → 재활성화와 치명 증가)",
 "diabetes_suspected_share": "+ (검진 당뇨 의심 비율: 숙주 감수성·치료 실패 위험)",
 "smoking_rate": "+ (현재 흡연율: 결핵 발병·사망 위험 요인)",
 "high_risk_drinking": "+ (고위험 음주율: 치료 순응 저하·치명 증가)",
 "prior_tb_share": "+ (검진 폐결핵 과거력 비율: 지역 잠복·과거 감염 저장고, 재활성화 위험)",
 "general_hosp_per100k": "- (종합병원 10만 명당: 진단·치료 접근)",
 "ltc_hosp_per100k_65": "± (65세 이상 10만 명당 요양병원: 허약 고령 집단 거주(+) 또는 발견·관리(−) — 결과 전 양측 해석으로 고정)",
}
SETS = {"S1_narrative_full": X(HYP),
        "S2_core": X(["living_alone_elderly", "medical_aid1_per100k", "smoking_rate", "general_hosp_per100k"]),
        "S3_care_gap_deprivation": X(["living_alone_elderly", "medical_aid1_per100k", "ltc_hosp_per100k_65"]),
        "S4_host_susceptibility": X(["diabetes_suspected_share", "smoking_rate", "high_risk_drinking", "prior_tb_share"]),
        "S5_access": X(["general_hosp_per100k", "ltc_hosp_per100k_65"]),
        "S6_deprivation_risk": X(["medical_aid1_per100k", "diabetes_suspected_share", "smoking_rate", "high_risk_drinking"])}
pov = [{"year": 2023, "fbd_region": "경상남도창원시", "population": 1009038, "source": "KOSIS DT_1YL20651E 2023 통합창원시 계(교정 인구 ~/sk_popfix)"}]
allv = ["tbd_cases", "tbd_pop"] + FORCED + NEG + SENS + HYP
LAB_M = "indirectly sex-and-age-standardised expected deaths from respiratory tuberculosis (ICD-10 A15-A16): national sex- and age-specific death rates (2 sexes x 18 age bands, KOSIS DT_1B34E01, same year, unknown age excluded) applied to the district resident population by sex and age, rescaled so that annual expected equals observed totals, 2011-2024"
WIN = {"W1_2011-15": [2011, 2015], "W2_2016-19": [2016, 2019], "W3_2020-24": [2020, 2024]}
def make():
    return {
     "tag": "TBD", "outcome_column": "ext__tbd_cases", "main_set": "S1_narrative_full",
     "outcome_label_en": "Number of deaths with respiratory tuberculosis (ICD-10 A15-A16) as the underlying cause, by district of residence (Statistics Korea cause-of-death statistics, KOSIS DT_1B34E13, annual)",
     "disease_en": "Respiratory tuberculosis mortality", "disease_ko": "호흡기 결핵 사망",
     "pathway": "감염병 경로(결핵 사망 = 발병 × 치명): 돌봄 공백·박탈·숙주 감수성·과거 감염 저장고·진단 접근·집단 거주. 체육·신체활동 변수는 결핵 기전 가설이 없어 넣지 않음.",
     "selection_basis": "데스크 리젝 재투고(34 §1): N0 선별 건너뜀, 종속변수 정의만 36 자료지도에서 가져옴",
     "offset": "ext__tbd_pop", "exclude_years": [],
     "forced": X(FORCED), "negative_controls": X(NEG),
     "offset_E_column": "E_std", "offset_E_file": "TBD_Estd3.csv", "offset_E_label": LAB_M,
     "graph": "593-edge contact graph, ST_GRAPH=04_분석/TBD/graph_593.graph",
     "population_override": pov, "sensitivity_only_extra": X(SENS),
     "version": "std3 infection pathway (respiratory tuberculosis mortality: care gap, deprivation, host susceptibility, past infection reservoir, diagnostic access, congregate settings), 2011-2024",
     "fixed_on": "2026-11-28 (공변량 모형 적합 전 고정; 열람한 것 = E 빌더 출력(전국 합·E 축 비)과 풀 기술통계·게이트 플래그뿐, 계수 미열람)",
     "sets": SETS, "transform": {XK(v): "none" for v in FORCED + NEG + SENS + HYP},
     "expected_direction": {XK(k): v for k, v in EXPECT.items()},
     "evidence": {XK(k): "근거 문헌은 S04 정독 단계에서 확정(적합 전에는 방향과 기전만 고정)" for k in HYP},
     "rules": {"likelihood": "forced-only 모형 WAIC 낮은 쪽(Poisson/NB)", "set_choice": "WAIC 최소, 4 이내면 변수 적은 세트", "credible": "95% CrI 1 제외", "vif_drop": 10, "vif_action": "drop", "multiverse_specs": 200,
               "main_model_note": "주모형 = S1_narrative_full(가설 8 + 강제통제 5). 세트를 다시 바꾸지 않음. VIF>10 후보는 80이 반복 제거.",
               "years": [2011, 2024], "windows": WIN, "covid_post_from": 2020, "windows_note": "시리즈 표준 3창(결과 전 고정)."},
     "note": "TBD = 시군구 거주지 기준 호흡기 결핵(A15–A16) 원사인 사망자. 시군구 합 = 전국 값(연도별 비 1.000, G04). 0칸 114/3206. 2025 원표는 공변량 2025 값 대부분이 없어(2024 이월) 주분석에 넣지 않고 기술 통계로만 씀.",
     "extra_columns": {"ext__" + v: [POOL, v] for v in allv}}
OUT = {}
VERS = {
 "std3": None,
 "s577": ("민감도: 그래프만 queen 577", {}),
 "s2": ("민감도: 80세 이상 비율 강제통제 없음", {"forced": X(FORCED[:4])}),
 "sc": ("민감도: 비표준화(조) E(인구 × 전국 연도 조율)", {"offset_E_column": "E_crude", "offset_E_label": "crude E (population x national annual crude rate)"}),
 "sage": ("민감도: 연령만 표준화 E(18구간, 남녀 합)", {"offset_E_column": "E_age", "offset_E_label": "age-only standardised E (18 bands, sexes combined)"}),
 "sexE": ("민감도: 성별만 표준화 E", {"offset_E_column": "E_sex", "offset_E_label": "sex-only standardised E"}),
 "x2021": ("민감도: 2020–2021 제외(코로나19 시기 진단·사망 신고 교란)", {"exclude_years": [2020, 2021]}),
 "sbl": ("민감도: 기초생활 수급률 강제 추가(박탈 대안 지표, 33 §0.7 B-6)", {"forced": X(FORCED + ["basic_livelihood_rate"])}),
 "sedu": ("민감도: 고등교육 인구 비율 강제 추가", {"forced": X(FORCED + ["tertiary_educated_share"])}),
 "snotif": ("민감도: 결핵 신환자 신고 SIR 강제 추가(발병 보정 → 치명 쪽 연관만 남는지), 2013–2024", {"forced": X(FORCED + ["tb_notif_sir"]), "exclude_years": [2011, 2012]}),
}
for ver, spec in VERS.items():
    j = make()
    if spec:
        j["sens_note"] = spec[0]; j.update(spec[1])
        if "forced" in spec[1]: j["sensitivity_only_extra"] = [v for v in j["sensitivity_only_extra"] if v not in j["forced"]]
    OUT[ver] = j
H = []
for ver, j in OUT.items():
    fp = os.path.join(HERE, f"sets_TBD_{ver}.json"); json.dump(j, open(fp, "w"), ensure_ascii=False, indent=1)
    H.append(f"sets_TBD_{ver}.json sha256={hashlib.sha256(open(fp, 'rb').read()).hexdigest()}")
rows = [dict(variable=XK(v), role="hypothesis", expected_direction=EXPECT[v], in_S1=True) for v in HYP] + [dict(variable=XK(v), role="forced_control", expected_direction="통제(방향 가설 없음)", in_S1=True) for v in FORCED] + \
       [dict(variable=XK(v), role="negative_control", expected_direction="0(연관 없음 기대)", in_S1=False) for v in NEG] + [dict(variable=XK(v), role="sensitivity_only", expected_direction="민감도 전용", in_S1=False) for v in SENS]
hp = os.path.join(HERE, "hypothesis_table_TBD.csv"); pd.DataFrame(rows).to_csv(hp, index=False, encoding="utf-8-sig")
H.append("hypothesis_table_TBD.csv sha256=" + hashlib.sha256(open(hp, "rb").read()).hexdigest())
open(os.path.join(HERE, "sets_TBD_hash_before_fit.txt"), "w").write("# sets_TBD json and hypothesis table SHA-256, before fitting\n" + "\n".join(H) + "\n")
print("\n".join(H))
