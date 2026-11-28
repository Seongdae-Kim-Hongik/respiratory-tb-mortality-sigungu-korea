# Part of the public analysis code for district-level respiratory tuberculosis mortality in Korea, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
# labels_tbd.py — covariate display labels (no manuscript text).
def _cov_label(c):
    return {"older_single_household_share": "Older people living alone (%)", "ext__medical_aid1_per100k": "Medical aid type 1 beneficiaries using care per 100,000",
            "ext__diabetes_suspected_share": "Suspected diabetes at screening (%)", "current_smoking_rate": "Current smoking (%)", "high_risk_drinking_rate": "High-risk drinking (%)",
            "ext__prior_tb_share": "Past TB on screening radiograph (%)", "ext__general_hosp_per100k": "General hospitals per 100,000", "ext__ltc_hosp_per100k_65": "Long-term care hospitals per 100,000 aged ≥65",
            "urban_population_share": "Urban population share (%)", "physicians_per_1000": "Physicians per 1,000", "sex_ratio": "Sex ratio (men per 100 women)",
            "fiscal_independence": "Fiscal independence (%)", "pop80_share": "Residents aged ≥80 years (%)"}[c]
