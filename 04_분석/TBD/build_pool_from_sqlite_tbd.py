#!/usr/bin/env python3
# Part of the public analysis code for district-level respiratory tuberculosis mortality in Korea, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
import os, hashlib, sqlite3, unicodedata
import numpy as np, pandas as pd
NFC = lambda s: unicodedata.normalize("NFC", str(s))
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); PAN = os.path.join(ROOT, "02_패널"); GT = os.path.join(HERE, "gate")
DB = os.environ["DB"]; SPAN = os.path.join(os.environ["HW_SK"], "02_패널")
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest(); h0 = sha(DB)
con = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
M = {"living_alone_elderly": "older_single_household_share", "medical_aid1_per100k": "medical_aid1_patients_per_100k", "diabetes_suspected_share": "screening_suspected_diabetes_share",
     "smoking_rate": "current_smoking_rate", "high_risk_drinking": "high_risk_drinking_rate", "prior_tb_share": "prior_tb_share",
     "general_hosp_per100k": "general_hospitals_per_100k", "ltc_hosp_per100k_65": "ltc_hospitals_per_100k_65",
     "urban_population_share": "urban_population_share", "physicians_per_1000": "physicians_per_1000", "sex_ratio": "sex_ratio", "fiscal_independence": "fiscal_independence", "pop80_share": "pop80_share",
     "hit_and_run_rate": "hit_and_run_rate", "traffic_culture_index": "traffic_culture_index", "fires_per_10000": "fires_per_10000",
     "basic_livelihood_rate": "basic_livelihood_rate", "tertiary_educated_share": "tertiary_educated_share", "public_health_use_rate": "public_health_centre_use_rate", "tb_suspected_screening": "tb_suspected_screening"}
cols = ",".join(f'"{v}_raw"' for v in M.values())
D = pd.read_sql(f"select tag, year, fbd_region, sigungu_cd, population, {cols} from disease_panel where year between 2011 and 2024", con); D["fbd_region"] = D.fbd_region.map(NFC)
D["sigungu_cd"] = D.sigungu_cd.astype(str).str.replace(r"\.0$", "", regex=True)
P = D[D.tag == "ALZ"][["year", "fbd_region", "sigungu_cd", "population"]].sort_values(["year", "fbd_region"]).reset_index(drop=True); assert len(P) == 3206
log = []
for k, v in M.items():
    c = v + "_raw"; ok = D.groupby("tag")[c].apply(lambda s: s.notna().sum() == 3206); tags = list(ok[ok].index); assert tags, k
    W = D[D.tag.isin(tags)].pivot_table(index=["year", "fbd_region"], columns="tag", values=c); sp = float((W.max(1) - W.min(1)).abs().max()); assert sp < 1e-9, (k, sp)
    P = P.merge(W.iloc[:, 0].rename(k).reset_index(), on=["year", "fbd_region"], how="left", validate="one_to_one"); log.append((k, c, len(tags), tags[0], sp))
E = pd.read_csv(os.path.join(PAN, "TBD_Estd3.csv"), encoding="utf-8-sig"); E["fbd_region"] = E.fbd_region.map(NFC)
P = P.merge(E[["year", "fbd_region", "cases", "offset"]].rename(columns={"cases": "tbd_cases", "offset": "tbd_pop"}), on=["year", "fbd_region"], how="left", validate="one_to_one")
assert P.tbd_cases.notna().all() and (P.tbd_pop > 0).all()
N = pd.read_csv(os.path.join(SPAN, "TBNW_Estd25.csv"), encoding="utf-8-sig"); N["fbd_region"] = N.fbd_region.map(NFC); N = N[N.year.between(2013, 2024)]
N["tb_notif_sir"] = N.cases / N.E_std; P = P.merge(N[["year", "fbd_region", "tb_notif_sir"]], on=["year", "fbd_region"], how="left", validate="one_to_one")
assert P.loc[P.year >= 2013, "tb_notif_sir"].notna().all() and P.loc[P.year < 2013, "tb_notif_sir"].isna().all()
P["tb_notif_sir"] = P.tb_notif_sir.fillna(-1.0)
miss = P.isna().sum(); assert miss.sum() == 0, miss[miss > 0]
P.to_csv(os.path.join(PAN, "EXT_canonical_pool_TBD.csv"), index=False, encoding="utf-8-sig")
con.close(); h1 = sha(DB)
open(os.path.join(GT, "G00_base_hash.txt"), "w").write(f"기준 SQLite 전 sha256={h0}\n후 sha256={h1}\n같음={h0 == h1}\n" + "\n".join(f"{a}<-{b} 태그 {c}개(대표 {d}) 최대차 {e}" for a, b, c, d, e in log) + "\n")
print("풀", P.shape, "해시 같음", h0 == h1); print(P.drop(columns=["year", "fbd_region", "sigungu_cd"]).describe().T[["min", "50%", "max"]].round(3).to_string())
